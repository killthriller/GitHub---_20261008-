#!/usr/bin/env python3
"""
Figure 1: Study Design Flowchart — horizontal layout, clean style
Cross-national Ageing Frailty Index (CAFI) + Mortality Prediction + External Validation
"""

from pathlib import Path
import os
import csv
ROOT = Path(os.environ.get('CAFI_REVISION_ROOT', Path(__file__).resolve().parents[1])).resolve()
assert (ROOT/'code/data_helpers.R').is_file()
assert (ROOT/'code/data_helpers.R').is_file()
os.chdir(ROOT)
with (ROOT/'results/tables/baseline_endpoint_counts.csv').open(newline='') as f:
    COUNTS = {r['cohort']: r for r in csv.DictReader(f)}
TOTAL = sum(int(r['N']) for r in COUNTS.values())
KNOWN = sum(int(r['primary_known']) for r in COUNTS.values())
DEATHS = sum(int(r['primary_deaths']) for r in COUNTS.values())
FOUR_COHORT_N = TOTAL - int(COUNTS['ELSA']['N'])
os.environ.setdefault('MPLCONFIGDIR',str(ROOT/'verification/matplotlib_cache'))

def nlabel(co):
    return 'n = {:,}'.format(int(COUNTS[co]['N']))

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch

plt.rcParams.update({'font.family': 'Arial', 'font.size': 14})

fig, ax = plt.subplots(1, 1, figsize=(26, 12.5), dpi=300)
ax.set_xlim(0, 26)
ax.set_ylim(0, 12.5)
ax.axis('off')

# === Colors ===
C_BLUE   = '#2B6CB0'
C_GREEN  = '#2F855A'
C_ORANGE = '#C05621'
C_PURPLE = '#6B46C1'
C_GRAY   = '#718096'
C_DARK   = '#1A202C'
C_BG_BLUE  = '#EBF4FF'
C_BG_GREEN = '#F0FFF4'
C_BG_ORANGE = '#FFFAF0'
C_BG_PURPLE = '#FAF5FF'

# === Helpers ===
def box(ax, x, y, w, h, text, sub='', fc='white', ec=C_DARK, lw=1.5, fs=14, fs_sub=11, bold=True, color=C_DARK):
    r = FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.05",
                       facecolor=fc, edgecolor=ec, linewidth=lw, zorder=2)
    ax.add_patch(r)
    if sub:
        ax.text(x + w/2, y + h*0.68, text, ha='center', va='center',
                fontsize=fs, fontweight='bold' if bold else 'normal', color=color, zorder=3)
        ax.text(x + w/2, y + h*0.25, sub, ha='center', va='center',
                fontsize=fs_sub, color=C_GRAY, zorder=3)
    else:
        ax.text(x + w/2, y + h/2, text, ha='center', va='center',
                fontsize=fs, fontweight='bold' if bold else 'normal', color=color, zorder=3)

def arrow(ax, x1, y1, x2, y2, color=C_GRAY, lw=1.0):
    ax.annotate('', xy=(x2, y2), xytext=(x1, y1),
                arrowprops=dict(arrowstyle='->', color=color, lw=lw), zorder=1)

# ============================================================
# TITLE
# ============================================================
ax.text(13, 11.9, 'Study Design and Analytical Workflow',
        ha='center', fontsize=26, fontweight='bold', color=C_DARK)

# ============================================================
# LAYER 1 — Five Cohorts  (y=8.2, top row)
# ============================================================
Y1 = 10.3
BW, BH = 3.5, 1.1
cohorts = [
    ('CHARLS (China)', nlabel('CHARLS'), C_BLUE),
    ('HRS (USA)', nlabel('HRS'), C_BLUE),
    ('SHARE (Europe)', nlabel('SHARE'), C_BLUE),
    ('KLoSA (Korea)', nlabel('KLoSA'), C_BLUE),
    ('ELSA (UK)', nlabel('ELSA'), C_ORANGE),
]
gap = 0.25
start_x = 4.0
cohort_cx = []
for i, (name, n, c) in enumerate(cohorts):
    cx = start_x + i * (BW + gap)
    cohort_cx.append(cx + BW/2)
    box(ax, cx, Y1, BW, BH, name, n, ec=c, lw=1.6, fs=14, fs_sub=11)

# Total N annotation
ax.text(13, Y1 - 0.45, f'Total N = {TOTAL:,}  |  Age ≥ 50 at baseline  |  5 international cohorts',
        ha='center', va='top', fontsize=13, fontstyle='italic', color=C_GRAY, zorder=4,
        bbox=dict(boxstyle='round,pad=0.25', facecolor='white', edgecolor='none', alpha=0.9))

# ============================================================
# LAYER 2 — Harmonization → CAFI  (y=8.35)
Y2 = 8.35
harm_x, harm_w = 4.5, 17.0
box(ax, harm_x, Y2, harm_w, 1.0,
    'Original Cohort-specific Item Lists → Observed-item CAFI',
    'Original item catalogue retained; ≥70% of measurable items required at each scored visit',
    ec=C_GRAY, lw=1.6, fs=15, fs_sub=12)

for cx in cohort_cx:
    arrow(ax, cx, Y1, cx, Y2 + 1.0, C_GRAY, 0.8)

# ============================================================
# LAYER 3 — Data Split  (y=6.85)
Y3 = 6.85

# Training
train_x, train_w = 4.0, 8.0
box(ax, train_x, Y3, train_w, 1.0,
    'Four-cohort Analysis Populations',
    f'Baseline eligible: {FOUR_COHORT_N:,}\nMortality known: {KNOWN:,}; recorded deaths: {DEATHS:,}',
    ec=C_BLUE, fc=C_BG_BLUE, lw=1.8, fs=14, fs_sub=11)

# ELSA
elsa_x = train_x + train_w + 1.5
elsa_w = 6.5
box(ax, elsa_x, Y3, elsa_w, 1.0,
    'ELSA Descriptive Analyses', 'Mortality endpoint unavailable in the local release',
    ec=C_ORANGE, fc=C_BG_ORANGE, lw=1.8, fs=14, fs_sub=11)

arrow(ax, harm_x + harm_w*0.38, Y2, train_x + train_w/2, Y3 + 1.0, C_BLUE, 1.0)
arrow(ax, harm_x + harm_w*0.72, Y2, elsa_x + elsa_w/2, Y3 + 1.0, C_ORANGE, 1.0)

# ============================================================
# LAYER 4 — Analysis Modules  (y=4.9)
# ============================================================
Y4 = 4.9
MW, MH = 5.2, 1.5
mgap = 0.3
mx_start = 2.15
modules = [
    ('CAFI Trends and Sex Differences',
     'Observed living interviews\nAge-adjusted mixed models',
     C_BLUE, C_BG_BLUE),
    ('Three-wave Landmark Analysis',
     'Visits 1–3 define change\nVisit 4 recorded death; odds ratios',
     C_BLUE, C_BG_BLUE),
    ('Machine Learning Models',
     'Four boosting algorithms + logistic\nTrain / early-stop / calibrate / test',
     C_BLUE, C_BG_BLUE),
    ('Internal–External Validation',
     'Four whole-cohort hold-outs\nFollow-up duration varies',
     C_ORANGE, C_BG_ORANGE),
]

mod_cx = []
for i, (title, desc, ec, fc) in enumerate(modules):
    mx = mx_start + i * (MW + mgap)
    mod_cx.append(mx + MW/2)
    box(ax, mx, Y4, MW, MH, title, desc, ec=ec, fc=fc, lw=1.4, fs=14, fs_sub=11)

# arrows training → first 3 modules
for i in range(3):
    arrow(ax, train_x + train_w/2, Y3, mod_cx[i], Y4 + MH, C_BLUE, 0.8)
# All mortality evaluations use the four eligible cohorts; ELSA stays descriptive.
arrow(ax, train_x + train_w/2, Y3, mod_cx[3], Y4 + MH, C_ORANGE, 0.8)

# ============================================================
# LAYER 5 — Best Model + SHAP  (y=3.0)
Y5 = 3.0
box(ax, 5.0, Y5, 6.0, 1.0,
    'Algorithm and Score Comparisons',
    'Independent evaluation and paired confidence intervals',
    ec=C_GREEN, fc=C_BG_GREEN, lw=1.8, fs=14, fs_sub=11)

box(ax, 15.0, Y5, 6.0, 1.0,
    'SHAP Interpretability',
    'Prespecified internal CatBoost; not causal effects',
    ec=C_PURPLE, fc=C_BG_PURPLE, lw=1.8, fs=14, fs_sub=11)

# ML module → CatBoost
arrow(ax, mod_cx[2], Y4, 8.0, Y5 + 1.0, C_GREEN, 0.9)
# validation module → CatBoost (via SHARE withheld)
arrow(ax, mod_cx[3], Y4, 8.0, Y5 + 1.0, C_ORANGE, 0.7)
# The prespecified internal model supplies SHAP; test comparisons do not select it.
arrow(ax, mod_cx[2], Y4, 18.0, Y5 + 1.0, C_PURPLE, 1.0)

# Conclusion bar at bottom
box(ax, 6.0, 1.3, 14.0, 0.85,
    'Original-item scoring · prospective outcome ordering · separate development and evaluation',
    ec=C_DARK, lw=2.0, fc='white', fs=14, bold=False)

# ============================================================
# SAVE
# ============================================================
plt.tight_layout(pad=0.2)
for fmt, kw in [('png', {}), ('pdf', {}), ('tiff', {'pil_kwargs': {'compression': 'tiff_lzw'}})]:
    fig.savefig(ROOT/'results/figures'/f'Figure1_Flowchart.{fmt}', dpi=300, bbox_inches='tight',
                facecolor='white', edgecolor='none', **kw)
print('Done: revised Figure1_Flowchart saved only in results/figures/')
plt.close()
