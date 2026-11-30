# OnsetBounds

OnsetBounds is the research software accompanying *Sharp performance bounds for clinical early-warning systems with interval-uncertain event onset: a partial-identification framework* by Zhuowei Gao and Weipeng Sun, School of Mathematics, Jilin University.

## Overview

Clinical event onset may be observed only within an interval \([L,U]\), rather than at an exact time. OnsetBounds computes sharp single-policy performance bounds and direct paired comparison bounds while preserving this interval uncertainty.

The framework separates identification uncertainty due to interval-uncertain onset from sampling uncertainty in the estimated bounds.

## Installation

```bash
git clone https://github.com/gaozw23/OnsetBounds.git
cd OnsetBounds
python -m venv .venv
python -m pip install --upgrade pip
python -m pip install -e ".[simulation,dev]"
```

## Reproducing the paper

### Synthetic example

```bash
python paper_repro/synthetic/generate_synthetic_example.py --config paper_repro/synthetic/example_config.yaml --output paper_repro/synthetic/example_output
```

The command generates synthetic records only and does not use clinical data.

### Simulation

The public simulation runner and example configuration are under [`scripts/simulation/`](scripts/simulation/). The full manuscript design and aggregate outputs are described in [the reproducibility guide](docs/REPRODUCIBILITY.md).

### Figures and tables

```bash
python paper_repro/build_figures.py --input paper_repro/aggregate/figure_data --output paper_repro/reproduced_figures
```

The figure builder uses the public aggregate sources under [`paper_repro/aggregate/`](paper_repro/aggregate/).

### MIMIC-IV and eICU

Authorized-data interfaces and configuration templates are documented with the [MIMIC-IV](scripts/mimic/README.md) and [eICU](scripts/eicu/README.md) code. Reproduction of the clinical analyses requires local database access.

## Data access

Raw MIMIC-IV and eICU data and patient-level derived records are not distributed. See [docs/DATA_ACCESS.md](docs/DATA_ACCESS.md).

## Code version

Version `1.1.0` (`v1.1.0-jbi-revision`) adds the JBI revision method code below. The frozen submission analyses remain at tag `v1.0.0-submission` and commit `6df6e4b7679a4dcfcd9ddf17b9e5a7f9dab2d097`; their core statistical implementation is unchanged. See [docs/PROVENANCE.md](docs/PROVENANCE.md) for the submission bootstrap provenance.

### JBI revision additions

- [`scripts/revision/bootstrap/`](scripts/revision/bootstrap/): A1 raw-scale bootstrap validation, the three-policy contribution layout, independent-unit oracle moments and uncertainty classification, and the conditional-binomial finite-sample guard for iid patient binary targets. The [fixed synthetic configuration](configs/revision/bootstrap.json) retains the final scenarios, pilot policies, seeds and sampling settings. Geometry and confidence sets call the existing `onsetbounds` functions.
- [`scripts/revision/clinical_sensitivity.py`](scripts/revision/clinical_sensitivity.py): C1 shared-onset width decomposition, alert concordance and right-endpoint references; C2 early/late onset-location restriction and exact ranking change points; D3 closed lead-window sensitivity at 0–6, 6–12, 6–24 and 6–48 hours. The original primary-evaluable population, brackets and first alerts stay fixed.
- [`scripts/revision/S1_published_score_core/`](scripts/revision/S1_published_score_core/): Supplementary Software S1, the existing 11-file public method package for the local exploratory application of the published Ugwuowo et al. (2020) AKI score. It includes the formula, retrospective timeline, unit mappings, frozen policy configuration and previously supplied synthetic test sources. It does not establish original hospital deployment equivalence or revalidate the published model's performance.

Install revision dependencies with `python -m pip install -e ".[revision]"`. For A1, add `scripts/revision/bootstrap` to the Python module search path and import `validation.validate_replication`; it accepts the JSON configuration plus independently constructed `(18, 2)` population endpoint and MCSE arrays. `oracle.empty_state`, `add_units` and `estimates` accumulate independent patient units, or hospital-summed contributions for the hospital target. The published files are portable method components; internal production orchestration, checkpoints and result archives are excluded.

The clinical module accepts aligned, authorized local arrays in hours since each patient's monitoring origin, using `+inf` for no alert. `shared_onset`, `lead_windows` and `onset_location` take the unchanged primary-evaluable event subset with one column per policy; `right_endpoint_reference` takes the full cohort and its original event/evaluability masks. `alert_concordance` accepts a chosen frozen population. These functions return aggregates without loading clinical files. Follow the S1 README for its distinct nanosecond timeline interface and landmark policy semantics.

No patient-level clinical data, derived scores, alert times or trajectories are distributed. Complete reproduction of restricted clinical analyses still requires authorized data access and the corresponding local preparation. The `v1.1.0-jbi-revision` release packaged existing method and test sources without rerunning the original analyses.

### Short-stay and baseline-creatinine sensitivity (`JBI`)

`scripts.revision.short_stay` selects the additional ICU stays for C24-S, scores their prepared features with frozen models, combines their first alerts with archived C48 results, and describes coverage and outcome observability in C24-L. Use Python 3.12 and `python -m pip install -e ".[real-data]" "pyarrow==25.0.1"`. Use the original numeric environment for exact frozen-score replay.

From the repository root, pass one authorized local input directory per database. Use `mimic` or `eicu` in both commands:

```bash
python -m scripts.revision.short_stay select mimic --inputs restricted/prepared --output restricted/short_cohort.parquet
python -m scripts.revision.short_stay evaluate mimic --inputs restricted/prepared --frozen-root restricted/study --output restricted/summary.json --timing
```

Prepare the following Parquet files within the credentialed environment using the study's original ingestion, unit conversion, exclusions, split and feature pipeline. Use consistent local keys and boolean flags. All times expressed in hours use the 24-hour decision origin unless specified otherwise.

| Input | Required fields and preparation |
| --- | --- |
| `stays` | `study_id, patient_id, stay_id, adult, split, los_h, historical_eligible, coverage_supported, C0`. Use realized ICU LOS since ICU admission, including all structurally valid adult and nonadult stay rows before first-stay selection. Use the frozen MIMIC-IV proxy temporal or eICU hospital split. For MIMIC-IV supply `intime` for chronological order. For eICU supply `encounter_id, visit, clinical_eligible`, retaining original visit ordinals as strings and all encounters relevant to selection. The eligibility flag applies historical clinical, baseline, quality, pre-origin positivity and measurement-support criteria. For coverage, use historical baseline support with original exclusions in MIMIC-IV, and baseline support with unit/time quality in eICU. |
| `c48_static`, `development` | `patient_id, stay_id` for the original static 48-hour selections and original development membership, respectively. |
| `creatinine` | `study_id, hour, value` for valid same-time-collapsed creatinine series spanning the relaxed risk set, in mg/dL. Keep the retrospective baseline `C0` in `stays` fixed. |
| `c48_outcomes`, `c48_alerts` | Archived supported outcomes with `study_id, stay_id, C0, D, L, U, H, finite_bracket, primary_evaluable`. Export archived r=0.10 first-alert hours for the scored stays as `study_id, ELASTIC_NET, XGBOOST, TREND`, using `+inf` for no alert. |
| `short_grid` | `study_id, hour_index` plus the ordered canonical imputed model inputs. Build the original hourly grid for selected non-events and events with finite brackets, from hour zero through H and strictly before U for events. Apply the original feature recipe and fitted imputation/encoding constants to these rows. |
| `c48_grid`, `c48_scores`, `baseline_source` | Required for `--timing`. Use the archived C48 canonical grid and model scores keyed by `study_id, hour_index`, with the three model names as score columns. Both grids also require `raw_creatinine_last` before imputation. Supply the valid, deduplicated source rows underlying historical C0 for both arms as `study_id, observed_h, available_h, value`; retain separate observations at the same hour before taking the median. Use source chart/store times for MIMIC-IV and result/revision offsets for eICU. Missing availability uses observation time. |

The frozen root must provide the original study layout with MIMIC-IV R3.5 feature, R4 model and R5 policy locks or eICU E2 feature and E3 model/policy locks, their training medians and scaling CSVs, and the fitted NPZ and UBJ files referenced by the model locks. The runner uses the original r=0.10 thresholds and XGBoost iteration limits. `--timing` filters the original baseline source window at each decision, updates the three C0-dependent inputs and their retained missingness indicators, and omits decisions with no timely C0. It preserves the historical outcome and compares both inputs on common prediction support.

Preparing the inputs requires credentialed MIMIC-IV 3.1 or eICU-CRD 2.0 access and authorized access to the original study feature pipeline, frozen assets, split membership and restricted C48 archives. Contact the corresponding author for access to the necessary study materials. The public code starts at these prepared inputs. Keep inputs and outputs in the authorized environment.

## Tests

The public test suite contains 17 pytest functions covering the implementation checks summarized in Supplementary Table S12. The correspondence is listed in [`docs/TEST_CASE_MAPPING.csv`](docs/TEST_CASE_MAPPING.csv). Cohort containment is verified in the completed simulation outputs rather than by a standalone unit test.

```bash
python -m pytest -q
```

## Citation

Please cite *Sharp performance bounds for clinical early-warning systems with interval-uncertain event onset: a partial-identification framework* by Zhuowei Gao and Weipeng Sun, School of Mathematics, Jilin University. Machine-readable citation metadata are provided in [`CITATION.cff`](CITATION.cff).

## License

This project is released under the MIT License. See [`LICENSE`](LICENSE).

External Python packages retain their respective upstream licenses; no third-party source code is vendored in this repository.
