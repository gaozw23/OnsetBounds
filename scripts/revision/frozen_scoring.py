from hashlib import file_digest
import json

import numpy as np
import pandas as pd
import xgboost as xgb

from onsetbounds.metrics import first_alert_hour


MODELS = ("ELASTIC_NET", "XGBOOST", "TREND")
KEYS = ["study_id", "hour_index"]
DEPENDENT = ("baseline_creatinine", "creatinine_ratio_to_C0", "creatinine_distance_below_threshold")
ATOL = 1e-12


def checked_file(path, sha256):
    with path.open("rb") as source:
        if file_digest(source, "sha256").hexdigest() != sha256:
            raise ValueError(f"Frozen asset checksum mismatch: {path.name}")
    return path


class FrozenScoring:
    def __init__(self, database, root):
        self.mimic = database == "mimic"
        if self.mimic:
            features = root / "real_data/mimic_r3_5/config"
            models = root / "real_data/mimic_r4/config/R4_MODEL_LOCK.json"
            policies = root / "real_data/mimic_r5/config/R5_POLICY_LOCK.json"
            pipeline = features / "R3_5_FEATURE_PIPELINE_LOCK.json"
            imputation_key, scaling_key = "imputation_sha256", "scaling_sha256"
            path_key, hash_key = "model_path", "model_sha256"
            target_key = "target_non_event_first_alert_rate"
        else:
            features = root / "real_data/eicu_e2/config"
            models = root / "real_data/eicu_e3/config/EICU_MODEL_LOCK.json"
            policies = root / "real_data/eicu_e3/config/EICU_POLICY_LOCK.json"
            pipeline = features / "EICU_E2_FEATURE_PIPELINE_LOCK.json"
            imputation_key, scaling_key = "imputation_lock_sha256", "scaling_lock_sha256"
            path_key, hash_key = "artifact_path", "artifact_sha256"
            target_key = "target_rate"
        lock = json.loads(models.read_text(encoding="utf-8"))
        pipeline = json.loads(pipeline.read_text(encoding="utf-8"))
        policies = json.loads(policies.read_text(encoding="utf-8"))["policies"]
        representations = pipeline["representations"]
        self.columns = lock["feature_columns"]
        if any(representations[name]["columns"] != self.columns for name in ("ELASTIC_NET", "XGBOOST")):
            raise ValueError("Frozen model and feature order differ")
        imputation = checked_file(features / "TRAIN_IMPUTATION_LOCK.csv", pipeline[imputation_key])
        scaling = checked_file(features / "TRAIN_SCALING_LOCK.csv", pipeline[scaling_key])
        self.medians = pd.read_csv(imputation).set_index("feature_name").train_median
        scale = pd.read_csv(scaling).set_index("feature_name")
        scale = scale.loc[scale.standardized_for_elastic_net.astype(str).str.lower().eq("true")]
        self.scale_columns = [i for i, name in enumerate(self.columns) if name in scale.index]
        scale = scale.loc[[self.columns[i] for i in self.scale_columns]]
        self.mean = scale.weighted_train_mean.to_numpy()
        self.sd = scale.weighted_train_sd.to_numpy()
        self.dependent = [c for c in self.columns if c.removesuffix("_missing") in DEPENDENT]
        self.dtype = np.float64 if self.mimic else np.float32
        self.thresholds, self.logits = {}, {}
        for name in MODELS:
            record = lock["models"][name]
            self.thresholds[name], = [float(p["threshold"]) for p in policies[name] if float(p[target_key]) == 0.10]
            artifact = checked_file(root / record[path_key], record[hash_key])
            if name == "XGBOOST":
                self.booster = xgb.Booster(params={"nthread": 2})
                self.booster.load_model(artifact)
                self.rounds = int(record["round"])
                if self.booster.feature_names != self.columns or not 0 < self.rounds <= self.booster.num_boosted_rounds():
                    raise ValueError("Frozen XGBoost schema or iteration range differs")
            else:
                columns = representations[name]["columns"]
                with np.load(artifact, allow_pickle=False) as values:
                    if values["columns"].astype(str).tolist() != columns:
                        raise ValueError(f"Frozen {name} feature order differs")
                    self.logits[name] = ([self.columns.index(c) for c in columns],
                                         values["coef"].copy(), float(values["intercept"]))

    def score(self, grid):
        if grid.empty:
            return pd.DataFrame(index=grid.index, columns=MODELS, dtype=float)
        raw = grid[self.columns].to_numpy(dtype=self.dtype, copy=True)
        scaled = raw.astype(np.float64)
        scaled[:, self.scale_columns] = (scaled[:, self.scale_columns] - self.mean) / self.sd
        if not np.isfinite(raw).all() or not np.isfinite(scaled).all():
            raise ValueError("Nonfinite frozen model input")
        matrix = xgb.DMatrix(raw.astype(np.float32), feature_names=self.columns, nthread=2)
        scores = {"XGBOOST": self.booster.predict(matrix, iteration_range=(0, self.rounds))}
        for name, (columns, coef, intercept) in self.logits.items():
            inputs = scaled if name == "ELASTIC_NET" else scaled[:, columns]
            logit = intercept + inputs @ coef
            if self.mimic:
                scores[name] = 1.0 / (1.0 + np.exp(-np.clip(logit, -709, 709)))
            else:
                positive = logit >= 0
                exp = np.exp(-np.abs(logit))
                scores[name] = np.where(positive, 1.0 / (1.0 + exp), exp / (1.0 + exp))
        return pd.DataFrame(scores, index=grid.index)[list(MODELS)]

    def baseline_features(self, c0, creatinine_last):
        c0, creatinine_last = c0.astype(float), creatinine_last.astype(float)
        with np.errstate(divide="ignore", invalid="ignore"):
            values = (c0, creatinine_last / c0, 2.0 * c0 - creatinine_last)
        result = {}
        for name, value in zip(DEPENDENT, values):
            missing = ~np.isfinite(value)
            result[name] = value.where(~missing, self.medians[name])
            result[name + "_missing"] = missing.astype(np.int8)
        return pd.DataFrame(result)[self.dependent]


def first_alerts(scores, thresholds):
    alerts = []
    for study_id, rows in scores.sort_index().groupby(level="study_id", sort=False):
        hours = rows.index.get_level_values("hour_index").to_numpy()
        alerts.append([study_id, *(first_alert_hour(rows[m], thresholds[m], hours) for m in MODELS)])
    return pd.DataFrame(alerts, columns=["study_id", *MODELS]).set_index("study_id")


def asof_scores(scoring, grid, saved_scores, baseline, historical_c0):
    baseline = baseline.loc[baseline.study_id.isin(historical_c0.index)].copy()
    baseline["available_h"] = np.fmax(baseline.available_h, baseline.observed_h)
    if (not baseline.observed_h.between(-24, 0).all()
            or not np.isfinite(baseline.available_h).all() or not np.isfinite(baseline.value).all()
            or baseline.value.lt(0).any()):
        raise ValueError("Invalid baseline source rows")
    restored = baseline.groupby(["study_id", "observed_h"]).value.median().groupby(level=0).min()
    if not np.allclose(restored.reindex(historical_c0.index), historical_c0, rtol=0, atol=ATOL):
        raise ValueError("Source rows do not reconstruct the historical C0")
    changes = []
    late = baseline.loc[baseline.available_h.gt(0), "study_id"]
    for study_id, source in baseline.loc[baseline.study_id.isin(late)].groupby("study_id", sort=False):
        hours = grid.loc[study_id].index
        for hour in hours[hours < source.available_h.max()]:
            visible = source.loc[source.available_h.le(hour)]
            c0 = visible.groupby("observed_h").value.median().min()
            if not np.isclose(c0, historical_c0.at[study_id], rtol=0, atol=ATOL):
                changes.append((study_id, hour, c0))
    c0 = pd.DataFrame(changes, columns=[*KEYS, "C0"]).set_index(KEYS).C0
    updated = saved_scores.drop(index=c0.index[c0.isna()]).copy()
    c0 = c0.dropna()
    if c0.empty:
        return updated
    original = grid.loc[c0.index, scoring.columns]
    last = grid.loc[c0.index, "raw_creatinine_last"]
    original_c0 = pd.Series(historical_c0.reindex(c0.index.get_level_values("study_id")).to_numpy(), index=c0.index)
    restored = scoring.baseline_features(original_c0, last)
    if not np.array_equal(original[scoring.dependent], restored):
        raise ValueError("C0 inputs do not reconstruct the historical features")
    modified = original.copy()
    modified[scoring.dependent] = scoring.baseline_features(c0, last)
    changed = np.any(original[scoring.dependent].to_numpy(dtype=scoring.dtype)
                     != modified[scoring.dependent].to_numpy(dtype=scoring.dtype), axis=1)
    if changed.any():
        before, after = scoring.score(original.loc[changed]), scoring.score(modified.loc[changed])
        for name, threshold in scoring.thresholds.items():
            saved = saved_scores.loc[before.index, name]
            if (not np.allclose(before[name], saved, atol=ATOL, rtol=0)
                    or not np.array_equal(before[name].gt(threshold), saved.gt(threshold))):
                raise ValueError(f"Historical {name} score replay differs")
            different = before[name].ne(after[name])
            rows = different.index[different]
            updated.loc[rows, name] = after.loc[rows, name]
    return updated
