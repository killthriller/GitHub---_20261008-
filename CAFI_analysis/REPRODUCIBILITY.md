# CAFI analysis — reproducibility and provenance

This package contains the actual active analysis implementations underlying the revised manuscript, adapted for review on another computer. It includes the original-item cleaning rules, baseline summaries, longitudinal model, three-visit exploratory mixtures, mortality prediction, SHAP, four-cohort binary mortality models, three-cohort 24-month survival models, ELSA recorded-status evaluation, and analysis-level plotting code.

**Scope of verification:** the review copy was statically parsed in R and Python, scanned for private inputs and machine-specific paths, and checked against a source hash manifest. Statistical models were **not rerun** from this portable copy. A complete fresh-environment numerical reproduction has **not** been demonstrated. The package is suitable for code review and configured execution subject to the prerequisites below. It is not a self-contained public-data reproduction archive.

## Required licensed and restricted inputs

Obtain the same harmonized releases under the data providers' terms and retain these relative paths inside a separate, read-only data root:

- `Harmonized_CHARLS_D/H_CHARLS_D_Data.dta`
- `randhrs1992_2020v2_archive_STATA/randhrs1992_2020v2.dta`
- `randhrs1992_2020v2_archive_STATA/H_HRS_d_stata/H_HRS_d.dta` (original grip, incontinence and care supplement)
- `Harmonized SHARE/H_SHARE_f2.dta`
- `H_KLoSA/H_KLoSA_e2.dta`
- `Harmonized ELSA/h_elsa_g3.dta`

Exact reproduction additionally requires the authors' approved **44-record BMI quality-control manifest**, which contains study participant identifiers and source values. It is intentionally excluded. Request controlled access from the authors subject to the cohort agreements; availability cannot be guaranteed independently of those permissions. Set `CAFI_BMI_QC_FILE` to this authorised local CSV. The code stops if it is absent; do not substitute an empty manifest, fabricate records, or silently skip this QC step. See `restricted_inputs/BMI_QC_REQUIRED.md`.

No individual-level cohort data, participant split lists, predictions, SHAP objects, trained models, model RDS files, raw study identifiers, original machine-path inventory, or licensed data files are distributed here. Re-execution generates individual-level intermediate files **locally** inside this package; those generated files must not subsequently be redistributed without the required permissions.

## Configure the environment

Use R 4.5.2 and compatible versions listed in `environment/recorded_R_versions.json`. Key dependencies include haven/dplyr/tidyr, lme4/lmerTest/emmeans, mclust, survival, pROC, xgboost, lightgbm, CatBoost's R package, reticulate and shapviz. CatBoost and LightGBM may require their own official installation procedures; no package installation is performed by this archive. The Python runtime metadata captured at packaging, together with its historical-evidence limits, is in `environment/recorded_python_versions.json`. HistGradientBoosting uses explicit `X_val`/`y_val` arguments and therefore requires scikit-learn that supports them. Python plotting/export dependencies are listed in `environment/python_requirements.txt`; scienceplots is optional with a documented style fallback. No environment lockfile/container is claimed.

Extract this package into a new folder outside the licensed data root. Keep its internal directory structure unchanged. The software folder is also the analysis output root; scripts write newly generated `data/`, `models/`, `results/`, `logs/`, and `verification/` there. Choose the output location by placing the package in the desired folder. Do not use the licensed data directory as output.

Example configuration (replace placeholders with local paths):

```sh
export CAFI_REVISION_ROOT="/path/to/CAFI_analysis"
export CAFI_ORIGINAL_ROOT="/path/to/licensed_cohort_data"
export CAFI_BMI_QC_FILE="/path/to/authorised/BMI_confirmed_errors.csv"
export RETICULATE_PYTHON="/path/to/python_with_sklearn"
export CAFI_ARTIFACT_PYTHON="/path/to/python_with_docx"
export CAFI_PLOT_PYTHON="/path/to/python_with_matplotlib"
cd "$CAFI_REVISION_ROOT"
python3 run_review.py --list-stages
python3 run_review.py --stages data --check
```

`CAFI_RSCRIPT` can specify Rscript. The input and output directories must be separate and non-nested. `--check` is a path/configuration check only, not proof that dependencies, numerical results or graphics will reproduce.

## Execution order and coverage

Run explicitly selected stages in this order; each later stage needs the earlier locally generated outputs. There is no automatic all-in-one fitting default.

```sh
python3 run_review.py --stages data
python3 run_review.py --stages baseline,longitudinal,trajectory
python3 run_review.py --stages prediction
python3 run_review.py --stages shap,supplements
python3 run_review.py --stages survival
python3 run_review.py --stages elsa
```

- **data:** five original-item cleaning scripts, source-level item verification, harmonized data and frozen-input hashes. Requires all licensed files and the restricted BMI QC manifest. Preserves the original catalogue and actual-item 70% rule; does not impute unobserved health scores.
- **baseline / longitudinal:** baseline summaries; observed-visit plots; four-cohort random-intercept mixed model and Holm-adjusted sex contrasts.
- **trajectory:** three-visit OLS intercept/slope mixtures, EEE/VVV uncertainty/stability summaries, continuous slope increment test and four separate sensitivity plots. Computationally substantial; neither group labels nor outcomes are redefined by the portability adaptation.
- **prediction:** deterministic train/early-stopping/calibration/test splits, five algorithms, LOCO, feature comparisons and paired bootstrap CIs. Requires all R/Python model libraries. Trains 108 configured models as in the active implementation. Saved models contain local paths; move neither trained outputs nor their paired source/data snapshots between stages without updating the original integrity workflow.
- **shap / supplements:** native SHAP from the locally fitted primary CatBoost and stored outputs; no packaged participant examples or fitted model objects are supplied.
- **survival:** prepares post-third-visit dated follow-up; four-cohort next-wave OR; HRS/SHARE/KLoSA 24-month KM/Cox; PH diagnostics; 0–12/12–24 month effects and age-shape sensitivity. CHARLS remains in binary OR and trajectory analyses but has no conventional observed-time KM/Cox. Unverified CHARLS date assumptions, their scenario models/plots, and the incomplete interval-PH pilot are **excluded** from this formal review workflow. The retained conventional formulas and 24-month event definitions are unchanged. The preparation script retains date-availability audit fields and dated interval bounds but no interval inference is run.
- **elsa:** applies locally generated frozen development models to the ELSA recorded-status subset excluding `iwstat=9`, then recovers apparent training AUC for plot annotation. No ELSA fitting, calibration or threshold selection. Both evaluated waves share 281 recorded deaths in the analysed release; this is exploratory recorded-status evaluation, not complete mortality follow-up validation.

All stages were read and statically parsed in this packaging task; **none was numerically rerun from this review copy**. The original scientific outputs were already generated by the source version identified in `SOURCE_MANIFEST.csv`. A numerical rerun using licensed data remains required to establish cross-machine reproducibility. Exact output counts/assertions are intentional release-specific checks; investigate mismatches rather than relaxing them to make another release pass.

## Adaptations and provenance

`SOURCE_MANIFEST.csv` records relative source paths and pre-/post-adaptation SHA-256 hashes. `PORTABILITY_CHANGES.diff` shows the adaptations; the review diff redacts private machine paths and omits the removed composite plotting commands. It is intended for inspection only. Changes are limited to configurable roots/runtimes/fonts, mandatory external restricted QC, safe stage orchestration, separate exports of the four trajectory sensitivity plots, primary endpoint labels and removal of optional unverified/pilot survival branches from the formal workflow. Statistical score rules, predictors, splits, model formulas, fitted-parameter choices, and inference implementations are retained.

`VERIFICATION.json` records static parsing and content checks. These do not replace a model rerun or visual inspection. `ARCHIVE_MANIFEST.csv` lists distributed files and hashes; no external absolute paths are included. No open-source licence is specified.

## December 2026 update

The October source digests still match all 33 original scripts. The packaged launcher now passes the KM table unit (years) to the plotter, which converts both curves and risk-table times to months. The original R stage already censors at two years. The four trajectory sensitivity plots are exported individually. Prediction figures and metadata identify the primary endpoint as cumulative recorded mortality through the fourth selected wave in each cohort (CHARLS 4, HRS 14, SHARE 7 and KLoSA 7). These edits leave the time-to-event models and score definitions unchanged.

The [December supplement](sensitivity_20261216/README.md) contains the 11 R files from the review archive, including its own launcher. Its inputs are the completed local analysis and authorised data. Use a code directory without spaces, keep the output in a new private directory and retain the reference helper versions in helpers.sha256. The accompanying versions and output digests describe the archived December runs. The packaging checks do not constitute a new run of those analyses.

## Packaging update — 8 October 2026

The standalone composite-figure assembly, recolouring and publication-page layout workflow is excluded at the authors' request. Its source-plot copies, runner stage and presentation mapping are also excluded. Analysis-level plots remain part of the baseline, longitudinal, trajectory, prediction, SHAP, survival and ELSA stages. These raw analysis figures are not a byte-identical reproduction of the final submission composites or their later typography/wording changes.

No statistical analysis implementation or model specification was changed in this packaging update. The core source hashes match the current original-code revision. Only the packaging launcher and documentation were adjusted to omit the independent assembly workflow. Original project scripts and results remain outside this archive and unchanged.
