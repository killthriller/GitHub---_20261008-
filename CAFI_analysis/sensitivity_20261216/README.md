# CAFI sensitivity analyses for peer review

Frailty trajectories and mortality prediction across international ageing cohorts

These post hoc analyses retain the original score, endpoints and exploratory group labels. The additional fits assess their stability and the conditions under which the findings persist. See analysis_scope.md for the comparisons and their interpretation. Supplementary Information, Figs. 12–13 and Tables 8–11, presents selected results. Supplementary Data 1 includes the full set of aggregate checks.

## Prerequisites

Use an authorised local copy of the completed analysis archive. The original code base is the CAFI_analysis folder at https://github.com/killthriller/GitHub---_20261008-/tree/67a650b98a75bb63cc2885612138bb8ad683a095/CAFI_analysis . The two prediction helpers called here have the fingerprints in helpers.sha256. They must be present under code/helpers. Consult the original README.md and REPRODUCIBILITY.md for the licensed files, software and required study-specific BMI corrections. An unprocessed checkout alone will not run the sensitivity analyses.

Recreating the input archive requires the original data, baseline, longitudinal, trajectory, prediction and survival stages and their upstream dependencies. Preserve the original folder names, including non-ASCII names, input row order, stored models, participant partitions, fitted probabilities and derived variable names. The original cohort access rules apply. A restricted, record-linked BMI correction list is required by the original pipeline. Permission and a route to share that list with authorised reviewers remain unconfirmed. Do not substitute an empty list. These scripts start from the existing analysis archive. We did not reproduce the entire pipeline from raw files in a fresh environment.

The analysis also reads the following licensed files below CAFI_ORIGINAL_ROOT for baseline household and spouse identifiers, selected instrument fields and the SHARE country variable.

- Harmonized_CHARLS_D/H_CHARLS_D_Data.dta
- randhrs1992_2020v2_archive_STATA/randhrs1992_2020v2.dta
- Harmonized SHARE/H_SHARE_f2.dta
- H_KLoSA/H_KLoSA_e2.dta

The tested R platform and key packages are recorded in R_version.txt and versions.csv. Install the original dependencies in the same R library, including the CatBoost R package. No installation or network call is made by this extension. Use a UTF-8 environment with enough memory for the archived files. One worker is the default.

## Run

Run the bundled extension from its own subdirectory. Use a code path without spaces to avoid escaping of the Rscript file argument. Point the paths below to the licensed data directory and the completed local analysis root. Supply a new, private output directory whose parent already exists. Keep the output outside the input and code directories.

~~~sh
cd "/path/to/completed/CAFI_analysis/sensitivity_20261216"
export CAFI_ORIGINAL_ROOT="/path/to/licensed_cohorts"
Rscript --vanilla run.R "/path/to/completed/CAFI_analysis" "/path/to/private/new_run" 1
~~~

The final argument is the number of local mixture-search workers, from 1 to 6. Windows uses a single worker. The launcher refuses to reuse an existing directory. Keep all intermediate files, logs and raw run outputs private. Do not redistribute participant assignments, fitted values or individual records.

## Reading the results

- 01 and 02 fit and compare mixtures without using outcomes. Step 02 locks allocations before the outcome analysis. The search covers one to six components and is finite. A boundary maximum does not establish the number of classes.
- 03 compares mortality associations across allocations, evaluates third-visit score overlap and restricts comparisons to shared intervals. 07 adds household intervals and two alternative minimum counts.
- 04 estimates uncertainty for longitudinal change and repeats the analysis with selected domains removed.
- 05 examines household separation, fixed-prediction resampling, reduced scores and outcome availability. A positive difference favours inclusion of the baseline score or, in the separate landmark task, the slope. The repeat ranges are descriptive.
- 06 checks coding, outcome flow and the archived allocation. The scripts use the original analysis files for the continuous slope association.

The output res directory contains 27 aggregate CSV files. results_index.csv lists the SHA-256 digest for each reference output and the corresponding workbook tab. Repeating this run from the same archived inputs and software produced identical aggregate files. Row order, numerical libraries, locale and software versions may affect byte-level comparisons on other systems. Compare the underlying estimates as well. The checks cover the extension only.

Workbook presentation differs in three respects. The Third visit intervals tab masks participant counts below five, and sparse event counts are withheld. The Mixture starts tab omits the empty failure-reason column. Slope and latest CAFI also displays the two corresponding latest-score terms from results/trajectory/landmark_logistic_OR.csv. The reference digests describe the direct script outputs before these display changes. This archive contains analysis scripts, documentation, environment details and checksums only.
