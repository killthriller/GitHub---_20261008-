#!/usr/bin/env python3
"""Run explicitly selected review stages; --check validates paths without analysis."""
from pathlib import Path
import argparse, csv, os, shutil, subprocess, sys
ROOT = Path(__file__).resolve().parent
SURV = ROOT / 'results/四队列轨迹生存分析_20260926'
ELSA = ROOT / 'results/ELSA_排除状态9_外部验证_20260924'
SCRIPTS = {
 'data': ['code/01_prepare_data.R'],
 'baseline': ['code/sections/02_baseline.R'],
 'longitudinal': ['code/sections/03_longitudinal.R'],
 'trajectory': ['code/sections/04_trajectory.R','code/_k_sensitivity.R','code/_figure_s4_trajectory_K.R'],
 'prediction': ['code/sections/05_prediction.R'],
 'shap': ['code/sections/06_shap.R'],
 'supplements': ['code/_sensitivity_analysis.R','code/_recalibration.R'],
 'survival': ['results/四队列轨迹生存分析_20260926/code/01_prepare_survival.R','results/四队列轨迹生存分析_20260926/code/03_conventional_and_sensitivity.R','results/四队列轨迹生存分析_20260926/code/04_make_figures.py'],
 'elsa': ['results/ELSA_排除状态9_外部验证_20260924/code/run_elsa_status_observed_validation.R','results/ELSA_排除状态9_外部验证_20260924/AUC_training_labels_20260924/code/replot_auc_with_training.R'],
}
LICENSED_FILES = ['Harmonized_CHARLS_D/H_CHARLS_D_Data.dta','randhrs1992_2020v2_archive_STATA/randhrs1992_2020v2.dta','randhrs1992_2020v2_archive_STATA/H_HRS_d_stata/H_HRS_d.dta','Harmonized SHARE/H_SHARE_f2.dta','H_KLoSA/H_KLoSA_e2.dta','Harmonized ELSA/h_elsa_g3.dta']

def main():
 parser=argparse.ArgumentParser(description=__doc__)
 parser.add_argument('--stages',default='data',help='Comma-separated explicit stages in the desired order; see README.')
 parser.add_argument('--check',action='store_true',help='Check configuration and input paths only; never fit or export.')
 parser.add_argument('--list-stages',action='store_true')
 args=parser.parse_args()
 if args.list_stages:
  print('\n'.join(SCRIPTS));return
 stages=args.stages.split(',')
 if any(s not in SCRIPTS for s in stages):parser.error('Unknown stage')
 if 'CAFI_REVISION_ROOT' in os.environ and Path(os.environ['CAFI_REVISION_ROOT']).resolve()!=ROOT:
  raise SystemExit('CAFI_REVISION_ROOT must point to this extracted review_software directory; move the package to choose its output location.')
 raw=os.environ.get('CAFI_ORIGINAL_ROOT','')
 if not raw:raise SystemExit('Set CAFI_ORIGINAL_ROOT to the separate licensed data root.')
 raw=Path(raw).expanduser().resolve()
 if not raw.is_dir():raise SystemExit('Licensed data root does not exist.')
 if ROOT==raw or raw in ROOT.parents or ROOT in raw.parents:
  raise SystemExit('Software/output and licensed input directories must be separate non-nested locations.')
 rscript=os.environ.get('CAFI_RSCRIPT') or shutil.which('Rscript')
 if not rscript:raise SystemExit('Rscript is required.')
 if 'data' in stages:
  missing=[f for f in LICENSED_FILES if not (raw/f).is_file()]
  if missing:raise SystemExit('Missing licensed files: '+', '.join(missing))
  qc=os.environ.get('CAFI_BMI_QC_FILE','')
  if not qc or not Path(qc).is_file():raise SystemExit('Set CAFI_BMI_QC_FILE to the restricted QC manifest; no empty-manifest fallback is permitted.')
  with open(qc,newline='') as f: rows=list(csv.DictReader(f))
  if len(rows)!=44 or not {'cohort','raw_id','wave','original_bmi'}.issubset(rows[0]):
   raise SystemExit('The approved QC manifest must contain 44 records and the documented columns.')
 for stage in stages:
  for relative in SCRIPTS[stage]:
   if not (ROOT/relative).is_file():raise SystemExit('Missing stage script: '+relative)
 if args.check:
  print('Configuration and script/input path check passed; no analysis was run. This is not a dependency or numerical-reproduction test.');return
 env=os.environ.copy();env['CAFI_REVISION_ROOT']=str(ROOT);env['CAFI_ORIGINAL_ROOT']=str(raw)
 for variable in ('RETICULATE_PYTHON','CAFI_ARTIFACT_PYTHON','CAFI_PLOT_PYTHON'):env.setdefault(variable,sys.executable)
 for relative in ['data','models','logs','docs','verification', 'results/tables', 'results/figures']:
  (ROOT/relative).mkdir(parents=True,exist_ok=True)
 for folder in (SURV,ELSA,ELSA/'AUC_training_labels_20260924'):
  for sub in ('tables','figures','verification','data'):(folder/sub).mkdir(parents=True,exist_ok=True)
 for stage in stages:
  for relative in SCRIPTS[stage]:
   file=ROOT/relative; command=[rscript,'--vanilla',str(file)] if file.suffix=='.R' else [sys.executable,str(file)]
   # The R stage exports KM times in years. The plotting script converts them to months.
   if file.name=='04_make_figures.py':command+=['--time-unit','years']
   print('Running '+stage+': '+file.name,flush=True)
   subprocess.run(command,cwd=ROOT,env=env,check=True)
 print('Selected analysis stages completed. See README for output and verification limits.')

if __name__=='__main__':main()
