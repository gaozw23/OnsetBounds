import argparse
from itertools import combinations
import json
from pathlib import Path

import numpy as np
import pandas as pd

from onsetbounds.bounds import single_policy_bounds
from onsetbounds.paired import marginal_subtraction, paired_valid_bounds
from scripts.revision.frozen_scoring import KEYS, MODELS, FrozenScoring, asof_scores, first_alerts


BOUNDS = ("valid_lower", "valid_upper", "premature_lower", "premature_upper",
          "late_missed_lower", "late_missed_upper")


def risk_set(database, stays, original, development):
    if not stays.stay_id.is_unique or not stays.study_id.is_unique:
        raise ValueError("Stay and study keys must be unique")
    at_landmark = stays.loc[stays.adult & stays.los_h.gt(24)]
    if database == "mimic":
        candidates = at_landmark.loc[at_landmark.split.eq("TEST")]
        risk = candidates.sort_values(["patient_id", "intime", "stay_id"]).drop_duplicates("patient_id")
        if not set(risk.loc[risk.los_h.ge(48), "stay_id"]) <= set(original.stay_id):
            raise ValueError("Relaxed selection introduced a different long stay")
    else:
        encounter = "encounter_id"
        visit = pd.to_numeric(stays.visit, errors="coerce")
        repeated = stays.loc[stays.assign(visit_order=visit).duplicated([encounter, "visit_order"], keep=False), encounter]
        invalid = at_landmark.loc[~at_landmark.visit.astype("string").str.fullmatch(r"[1-9]\d*", na=False), encounter]
        available = at_landmark.loc[~at_landmark[encounter].isin(pd.concat([repeated, invalid]))]
        available = available.assign(visit_order=visit.loc[available.index])
        first = available.sort_values([encounter, "visit_order"]).drop_duplicates(encounter)
        risk = first.loc[~first.patient_id.duplicated(keep=False) & first.split.eq("TEST")
                         & ~first.patient_id.isin(development.patient_id)]
    selected = risk.loc[risk.los_h.lt(48) & risk.historical_eligible & ~risk.patient_id.isin(original.patient_id)]
    if (selected.patient_id.isin(development.patient_id).any()
            or selected.stay_id.isin(pd.concat([original.stay_id, development.stay_id])).any()):
        raise ValueError("Short stays overlap the frozen cohorts")
    return risk, selected, int(at_landmark.split.eq("TEST").sum())


def outcomes(risk, creatinine):
    risk = risk.set_index("study_id", verify_integrity=True).copy()
    risk["H"] = risk.los_h.clip(upper=168) - 24
    values = creatinine.merge(risk[["C0", "H"]], left_on="study_id", right_index=True, validate="many_to_one")
    if (values.duplicated(["study_id", "hour"]).any()
            or not np.isfinite(values[["hour", "value"]]).all().all() or values.value.lt(0).any()):
        raise ValueError("Creatinine series must be valid and collapsed to one value per study hour")
    positive = values.value.ge(2.0 * values.C0)
    post = values.hour.gt(0) & values.hour.le(values.H)
    risk["post_count"] = values.loc[post].groupby("study_id").size().reindex(risk.index, fill_value=0)
    risk["U"] = values.loc[post & positive].groupby("study_id").hour.min()
    negative = values.loc[~positive & values.hour.ge(0)].join(risk["U"], on="study_id")
    risk["L"] = negative.loc[negative.hour.lt(negative.U)].groupby("study_id").hour.max()
    risk["D"] = np.select([risk.U.notna(), risk.post_count.ge(2)], [1, 0], default=np.nan)
    risk["finite_bracket"] = risk.L.notna() & risk.U.notna()
    risk["primary_evaluable"] = risk.finite_bracket & risk.L.ge(6)
    return risk


def modeling_cohort(cohort):
    return cohort.loc[cohort.D.eq(0) | cohort.finite_bracket]


def coverage(database, risk, before_selection, scored):
    scoped = risk.coverage_supported
    event = scoped & risk.D.eq(1)
    non_event = scoped & risk.D.eq(0)
    scored = risk.stay_id.isin(scored.stay_id)
    measured = risk.post_count if database == "eicu" else risk.loc[scoped, "post_count"]
    result = dict(selected_stays=len(risk), label_scope=int(scoped.sum()), scored=int(scored.sum()),
                  unscored=int((~scored).sum()), observed_events=int(event.sum()), observed_non_events=int(non_event.sum()),
                  unknown=int((~(event | non_event)).sum()), no_measurement=int(measured.eq(0).sum()),
                  one_measurement=int(measured.eq(1).sum()), at_least_two_measurements=int(measured.ge(2).sum()))
    if database == "eicu":
        result.update(test_stays_before_selection=before_selection,
                      clinical_eligible=int(risk.clinical_eligible.sum()),
                      finite_brackets=int((event & risk.finite_bracket).sum()),
                      primary_evaluable=int((event & risk.primary_evaluable).sum()))
    return result


def grid_for(cohort, path):
    grid = pd.read_parquet(path).set_index(KEYS, verify_integrity=True).sort_index()
    hour = grid.index.get_level_values("hour_index")
    expected = cohort.H.apply(np.floor) + 1
    expected = expected.where(cohort.D.eq(0), np.minimum(expected, np.ceil(cohort.U)))
    sizes = grid.groupby(level="study_id").size().reindex(cohort.index, fill_value=0)
    row_limit = expected.reindex(grid.index.get_level_values("study_id"))
    if (not grid.index.get_level_values("study_id").isin(cohort.index).all()
            or not sizes.eq(expected).all() or not ((hour >= 0) & (hour < row_limit) & (hour == np.floor(hour))).all()):
        raise ValueError("Decision grid does not match the historical hourly and event cutoffs")
    return grid


def mean(values):
    return float(np.mean(values)) if len(values) else None


def summarize(cohort, alerts):
    if (not alerts.index.is_unique or set(alerts.index) != set(cohort.index)
            or alerts.isna().any().any() or np.isneginf(alerts).any().any()):
        raise ValueError("First alerts must align with all scored stays and use +inf for no alert")
    alerts = alerts.loc[cohort.index, list(MODELS)]
    non = cohort.D.eq(0)
    event = cohort.loc[cohort.primary_evaluable]
    single = {}
    for model in MODELS:
        hours = alerts[model]
        first = hours.loc[np.isfinite(hours)]
        if (not first.between(0, cohort.loc[first.index, "H"]).all()
                or not first.eq(np.floor(first)).all()
                or not (cohort.loc[first.index, "D"].eq(0) | first.lt(cohort.loc[first.index, "U"])).all()):
            raise ValueError("First alert lies outside the original decision grid")
        cells = [single_policy_bounds(lo, hi, alarm) for lo, hi, alarm in zip(event.L, event.U, hours.loc[event.index])]
        single[model] = {field: mean([getattr(cell, field) for cell in cells]) for field in BOUNDS}
        single[model].update(non_event_rate=mean(np.isfinite(hours[non])), burden=mean(np.isfinite(hours)))
    paired = {}
    for a, b in combinations(MODELS, 2):
        bounds = [paired_valid_bounds(lo, hi, aa, bb)
                  for lo, hi, aa, bb in zip(event.L, event.U, alerts.loc[event.index, a], alerts.loc[event.index, b])]
        direct = [mean([getattr(cell, side) for cell in bounds]) for side in ("lower", "upper")]
        marginal = (marginal_subtraction(single[a]["valid_lower"], single[a]["valid_upper"],
                                         single[b]["valid_lower"], single[b]["valid_upper"]) if bounds else [None, None])
        paired[f"{a}-{b}"] = dict(direct=direct, marginal=marginal)
    return dict(single=single, paired=paired, scored=len(cohort), evaluable=len(event), non_events=int(non.sum()))


def flow(cohort):
    return dict(supported=len(cohort), observed_events=int(cohort.D.eq(1).sum()),
                observed_non_events=int(cohort.D.eq(0).sum()), finite_brackets=int(cohort.finite_bracket.sum()),
                primary_evaluable=int(cohort.primary_evaluable.sum()), scored=len(modeling_cohort(cohort)),
                followup_hours=[float(cohort.H.quantile(q)) if len(cohort) else None for q in (0.25, 0.5, 0.75)])


def run(database, inputs, frozen_root, timing):
    read = lambda name: pd.read_parquet(inputs / f"{name}.parquet")
    risk, selected, before = risk_set(database, read("stays"), read("c48_static"), read("development"))
    risk = outcomes(risk, read("creatinine"))
    added_all = risk.loc[selected.study_id]
    if not (added_all.C0.notna() & added_all.post_count.ge(2) & added_all.D.isin([0, 1])).all():
        raise ValueError("Selected short stays must meet the original measurement support rules")
    if frozen_root is None:
        return added_all
    old_all = read("c48_outcomes").set_index("study_id", verify_integrity=True)
    if not old_all.index.intersection(added_all.index).empty:
        raise ValueError("C48 and added short stays must be disjoint")
    old, added = modeling_cohort(old_all), modeling_cohort(added_all)
    cohort = pd.concat([old, added], verify_integrity=True)
    scorer = FrozenScoring(database, frozen_root)
    grid = grid_for(added, inputs / "short_grid.parquet")
    new_scores = scorer.score(grid)
    old_alerts = read("c48_alerts").set_index("study_id", verify_integrity=True)[list(MODELS)]
    new_alerts = first_alerts(new_scores, scorer.thresholds)
    combined = pd.concat([old_alerts, new_alerts], verify_integrity=True)
    summary = {"C48": summarize(old, old_alerts), "C24-S": summarize(cohort, combined),
               "flow": {"C48": flow(old_all), "C24-S": flow(pd.concat([old_all, added_all]))},
               "C24-L": coverage(database, risk, before, cohort)}
    if timing:
        baseline = read("baseline_source")
        old_grid = grid_for(old, inputs / "c48_grid.parquet")
        old_scores = read("c48_scores").set_index(KEYS, verify_integrity=True)[list(MODELS)]
        if (not old_grid.index.equals(old_scores.sort_index().index)
                or not np.array_equal(first_alerts(old_scores, scorer.thresholds).loc[old_alerts.index], old_alerts)):
            raise ValueError("Archived scores do not reproduce the original first alerts")
        old_asof = first_alerts(asof_scores(scorer, old_grid, old_scores, baseline, old.C0), scorer.thresholds)
        new_asof = first_alerts(asof_scores(scorer, grid, new_scores, baseline, added.C0), scorer.thresholds)
        all_asof = pd.concat([old_asof, new_asof], verify_integrity=True)
        summary["timing"] = {}
        for label, group, stored, variant in (("C48", old, old_alerts, old_asof),
                                               ("C24-S", cohort, combined, all_asof)):
            shared = group.loc[variant.index]
            ref = stored.loc[shared.index]
            summary["timing"][label] = dict(
                no_prediction_opportunity=len(group) - len(shared),
                original_common_support=summarize(shared, ref),
                asof_c0=summarize(shared, variant),
                alert_status_changed={m: int((np.isfinite(ref[m]) != np.isfinite(variant[m])).sum()) for m in MODELS},
                first_alert_changed={m: int(ref[m].ne(variant[m]).sum()) for m in MODELS})
    return summary


def main():
    parser = argparse.ArgumentParser(description="Run the JBI short-stay analysis on authorized local inputs.")
    sub = parser.add_subparsers(dest="command", required=True)
    select = sub.add_parser("select", help="Select the additional short stays for frozen feature construction.")
    evaluate = sub.add_parser("evaluate", help="Score short stays and summarize C48, C24-S and C24-L.")
    for command in (select, evaluate):
        command.add_argument("database", choices=("mimic", "eicu"))
        command.add_argument("--inputs", type=Path, required=True)
        command.add_argument("--output", type=Path, required=True)
    evaluate.add_argument("--frozen-root", type=Path, required=True)
    evaluate.add_argument("--timing", action="store_true")
    args = parser.parse_args()
    result = run(args.database, args.inputs, getattr(args, "frozen_root", None), getattr(args, "timing", False))
    if args.command == "select":
        with args.output.open("xb") as output:
            result.reset_index().to_parquet(output, index=False)
    else:
        with args.output.open("x", encoding="utf-8") as output:
            json.dump(result, output, indent=2, allow_nan=False)
            output.write("\n")


if __name__ == "__main__":
    main()
