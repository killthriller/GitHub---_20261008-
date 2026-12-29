#!/usr/bin/env python3
"""Draw publication figures from this analysis's exported aggregate tables.

This script never fits a model or modifies source data. Time is in years unless
--time-unit months is supplied. It only writes to the adjacent figures folder.
"""
from __future__ import annotations

import argparse
import os
from pathlib import Path
import tempfile

os.environ.setdefault("MPLCONFIGDIR", tempfile.mkdtemp(prefix="trajectory_mpl_"))
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import FuncFormatter, FixedLocator
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
TABLES = ROOT / "tables"
FIGURES = ROOT / "figures"
GROUPS = ("G1", "G2", "G3", "G4")
CONTRASTS = ("G1", "G3", "G4")
COLORS = {"G1": "#0072B2", "G2": "#56B4E9", "G3": "#009E73", "G4": "#E69F00"}
THREE = ("HRS", "SHARE", "KLoSA", "Pooled")
FOUR = ("CHARLS", "HRS", "SHARE", "KLoSA", "Pooled")


def setup_style() -> None:
    """Nature-like sans-serif layout, following the science-figures skill."""
    try:
        import scienceplots  # noqa: F401
        plt.style.use(["science", "nature", "no-latex"])
    except ImportError:
        # The skill explicitly allows its equivalent built-in style fallback.
        plt.style.use("default")
    plt.rcParams.update({
        "text.usetex": False,
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "DejaVu Sans"],
        "font.size": 10,
        "axes.titlesize": 12,
        "axes.labelsize": 10,
        "axes.linewidth": 0.7,
        "xtick.labelsize": 9,
        "ytick.labelsize": 9,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "xtick.direction": "out",
        "ytick.direction": "out",
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "svg.fonttype": "none",
        "savefig.dpi": 320,
        "figure.facecolor": "white",
    })


def read_table(filename: str, required: set[str]) -> pd.DataFrame:
    path = TABLES / filename
    if not path.exists():
        raise FileNotFoundError(f"Required model output is not yet present: {path}")
    frame = pd.read_csv(path)
    missing = required.difference(frame.columns)
    if missing:
        raise ValueError(f"{filename}: missing columns {sorted(missing)}")
    return frame


def save_figure(fig: plt.Figure, stem: str) -> None:
    FIGURES.mkdir(parents=True, exist_ok=True)
    for suffix in ("png", "pdf", "svg"):
        fig.savefig(FIGURES / f"{stem}.{suffix}", dpi=320, facecolor="white",
                    bbox_inches="tight", pad_inches=0.16)
    plt.close(fig)
    print(f"Saved {stem}: PNG, PDF, SVG")


def group_legend() -> list[Line2D]:
    return [Line2D([0], [0], color=COLORS[g], lw=2, label=g) for g in GROUPS]


def make_km(time_unit: str) -> None:
    curves = read_table("KM_curves.csv", {"scope", "trajectory", "time", "survival",
                                         "lower", "upper", "n_risk", "n_event"})
    risk = read_table("KM_risk.csv", {"scope", "trajectory", "time", "n_risk"})
    if not set(THREE).issubset(set(curves.scope)):
        raise ValueError("KM table must contain HRS, SHARE, KLoSA and Pooled.")
    factor = 12 if time_unit == "years" else 1
    curves = curves.copy()
    risk = risk.copy()
    curves["months"] = curves["time"] * factor
    risk["months"] = risk["time"] * factor
    if not curves.survival.dropna().between(0, 1).all():
        raise ValueError("KM survival probabilities must be in [0,1].")
    max_time = float(curves.months.max())
    if max_time > 24 + 1e-6:
        raise ValueError("KM tables have not yet been refreshed to the common 24-month horizon.")
    xmax = 24.0
    ticks = sorted(float(t) for t in risk.months.unique() if t <= xmax + 1e-7)
    if not ticks:
        raise ValueError("No supplied risk-table time points.")
    # A common full probability axis prevents silently clipping a sparse tail.
    ybottom = 0.0
    fig = plt.figure(figsize=(12.8, 10.2))
    outer = fig.add_gridspec(2, 2, left=0.085, right=0.985, top=0.88,
                            bottom=0.145, hspace=0.33, wspace=0.22)
    for index, scope in enumerate(THREE):
        inner = outer[index // 2, index % 2].subgridspec(
            2, 1, height_ratios=[3.9, 1.35], hspace=0.20)
        ax = fig.add_subplot(inner[0])
        rx = fig.add_subplot(inner[1])
        c = curves.loc[curves.scope == scope]
        rr = risk.loc[risk.scope == scope]
        at_zero = rr.loc[np.isclose(rr.months, 0)]
        n = int(at_zero.n_risk.sum()) if len(at_zero) else None
        events = int(c.n_event.fillna(0).sum())
        title = scope if scope != "Pooled" else "Pooled · 3 cohorts"
        ax.set_title(title, loc="left", fontweight="bold", pad=24)
        ax.text(0, 1.025, f"N = {n:,}; total deaths = {events:,}" if n is not None else
                f"Total deaths = {events:,}", transform=ax.transAxes, fontsize=9, color="#555555")
        ax.text(-0.135, 1.12, chr(97 + index), transform=ax.transAxes,
                fontsize=17, fontweight="bold", va="bottom")
        for group in GROUPS:
            cg = c.loc[c.trajectory == group].sort_values("months", kind="stable")
            if cg.empty:
                raise ValueError(f"No KM rows for {scope}/{group}.")
            initial_n = int(cg.iloc[0].n_risk)
            support_threshold = max(10.0, 0.01 * initial_n)
            unsupported = np.flatnonzero(cg.n_risk.to_numpy(float) < support_threshold)
            if len(unsupported):
                cg = cg.iloc[:int(unsupported[0])]
            cg = cg.loc[cg.months <= xmax + 1e-7]
            if cg.empty:
                continue
            x = cg.months.to_numpy(float)
            s = cg.survival.to_numpy(float)
            lo = cg.lower.to_numpy(float)
            hi = cg.upper.to_numpy(float)
            if x[0] > 0:
                x = np.r_[0, x]
                s, lo, hi = [np.r_[1, v] for v in (s, lo, hi)]
            ax.step(x, s, where="post", lw=1.65, color=COLORS[group], zorder=3)
            ax.fill_between(x, lo, hi, step="post", alpha=0.075,
                            color=COLORS[group], linewidth=0, zorder=2)
        ax.set(xlim=(0, xmax), ylim=(ybottom, 1.012), ylabel="Survival probability")
        ax.set_xticks(ticks)
        ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{100*v:.0f}%"))
        ax.grid(axis="y", color="#E8ECEF", lw=0.55, zorder=0)
        ax.set_axisbelow(True)
        ax.tick_params(axis="x", labelbottom=False)
        rx.set(xlim=(0, xmax), ylim=(-0.55, 3.7))
        rx.set_xticks(ticks)
        rx.set_xlabel("Months since the third analysed interview", labelpad=7)
        rx.set_yticks([])
        rx.text(0, 1.04, "Number at risk", transform=rx.transAxes,
                fontsize=8.5, color="#555555")
        for gi, group in enumerate(GROUPS):
            rx.text(-0.07, 3-gi, group, transform=rx.get_yaxis_transform(),
                    ha="right", va="center", color=COLORS[group],
                    fontweight="bold", fontsize=8.8)
            rg = rr.loc[rr.trajectory == group]
            if rg.duplicated("months").any():
                raise ValueError(f"Duplicate risk-table time: {scope}/{group}")
            for row in rg.itertuples():
                if row.months > xmax + 1e-7:
                    continue
                rx.text(float(row.months), 3-gi, f"{int(row.n_risk):,}",
                        color=COLORS[group], ha="center", va="center", fontsize=8.3,
                        clip_on=False)
        for spine in rx.spines.values():
            spine.set_visible(False)
        rx.tick_params(axis="both", length=0)
    fig.suptitle("Trajectory groups and 24-month survival after the landmark",
                 fontsize=17, fontweight="bold", y=0.975)
    fig.text(0.5, 0.938, "HRS, SHARE and KLoSA · common 24-month horizon, with earlier censoring at the last observed visit",
             ha="center", fontsize=10.5)
    fig.legend(handles=group_legend(), loc="lower center", bbox_to_anchor=(0.5, 0.052),
               ncol=4, frameon=False, columnspacing=2.8)
    fig.text(0.085, 0.024,
             "Unadjusted KM; selected dated sample. Curves and 95% CIs stop when the risk set falls below max(10, 1% of initial group N).\n"
             "Models and death totals use the common 24-month horizon. Risk tables show actual counts; curve trimming changes display only.",
             fontsize=8.6, color="#555555", linespacing=1.5)
    save_figure(fig, "Fig01_KM_three_cohorts_and_pooled")


def numeric_text(row: pd.Series | None) -> str:
    if row is None:
        return "Not estimable"
    vals = np.array([row.estimate, row.CI_low, row.CI_high], dtype=float)
    if not np.isfinite(vals).all() or (vals <= 0).any():
        return "Not estimable"
    return f"{vals[0]:.2f} ({vals[1]:.2f}–{vals[2]:.2f})"


def make_forest(filename: str, effect: str, scopes: tuple[str, ...], stem: str,
                model_labels: dict[str, str], frame: pd.DataFrame | None = None,
                custom_title: str | None = None, custom_subtitle: str | None = None,
                custom_footer: str | None = None, meta_label: bool = False) -> None:
    df = frame if frame is not None else read_table(
        filename, {"model", "scope", "term", "estimate", "CI_low",
                   "CI_high", "p_value", "n", "events"})
    df = df.loc[df.term.isin([f"trajectory{g}" for g in CONTRASTS]) & df.scope.isin(scopes)]
    if df.duplicated(["model", "scope", "term"]).any():
        raise ValueError(f"{filename}: duplicated model/scope/contrast.")
    models = [m for m in ("M1", "M2") if m in set(df.model)]
    if models != ["M1", "M2"]:
        raise ValueError(f"{filename}: both M1 and M2 are required.")
    # Keep a row even for an unestimable contrast; never silently omit it.
    rows = []
    for scope in scopes:
        rows.append(("heading", scope, None))
        rows.extend(("estimate", scope, g) for g in CONTRASTS)
        rows.append(("space", scope, None))
    row_count = len(rows)
    good = df.loc[(df.CI_low > 0) & np.isfinite(df.CI_low) & np.isfinite(df.CI_high)]
    if good.empty:
        raise ValueError(f"{filename}: no finite positive confidence intervals.")
    xmin = min(0.65, float(good.CI_low.min()) / 1.2, float(good.estimate.min()) / 1.2)
    xmax = max(1.6, float(good.CI_high.max()) * 1.18, float(good.estimate.max()) * 1.18)
    fig = plt.figure(figsize=(14.1, max(6.7, 2.8 + 0.29 * row_count)))
    outer = fig.add_gridspec(1, 2, left=0.045, right=0.99, top=0.82,
                            bottom=0.17, wspace=0.09)
    for index, model in enumerate(models):
        inner = outer[index].subgridspec(1, 3, width_ratios=[1.8, 2.6, 2.5], wspace=0.025)
        lax, ax, tax = [fig.add_subplot(inner[j]) for j in range(3)]
        for axis in (lax, ax, tax):
            axis.set_ylim(row_count - 0.4, -1.4)
        lax.set_xlim(0, 1)
        tax.set_xlim(0, 1)
        for axis in (lax, tax):
            axis.axis("off")
        ax.set_xscale("log")
        ax.set_xlim(xmin, xmax)
        ax.set_yticks([])
        ax.spines["left"].set_visible(False)
        ax.axvline(1, color="#89939B", lw=0.9, ls=(0, (3, 3)), zorder=1)
        candidates = [0.1, 0.2, 0.5, 1, 2, 5, 10, 20, 50, 100]
        ticks = [v for v in candidates if xmin <= v <= xmax]
        ax.xaxis.set_major_locator(FixedLocator(ticks))
        ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
        ax.minorticks_off()
        ax.set_xlabel(f"{effect} (log scale)", labelpad=9)
        lax.text(0, 1.045, chr(97+index), transform=lax.transAxes,
                 fontsize=17, fontweight="bold")
        ax.text(0.5, 1.09, model_labels[model], transform=ax.transAxes,
                fontsize=12, fontweight="bold", ha="center")
        tax.text(0.03, 1.017, f"{effect} (95% CI)", transform=tax.transAxes,
                 fontsize=9.5, fontweight="bold")
        for y, (kind, scope, group) in enumerate(rows):
            if kind == "space":
                continue
            if kind == "heading":
                display_scope = "RE meta-analysis" if scope == "Pooled" and meta_label else scope
                lax.text(0, y, display_scope, fontsize=11, fontweight="bold", va="center")
                sm = df.loc[(df.model == model) & (df.scope == scope)]
                if (len(sm) and sm.iloc[0]["n"] == sm.iloc[0]["n"] and
                    not (meta_label and scope == "Pooled" and sm.estimate.isna().all())):
                    n, nevents = int(sm.iloc[0]["n"]), int(sm.iloc[0]["events"])
                    tax.text(0.03, y, f"N {n:,} · deaths {nevents:,}", fontsize=8.1,
                             va="center", color="#626B73")
                continue
            rowset = df.loc[(df.model == model) & (df.scope == scope) &
                            (df.term == f"trajectory{group}")]
            row = rowset.iloc[0] if len(rowset) else None
            lax.text(0.11, y, f"{group} vs G2", color=COLORS[group], va="center", fontsize=9.5)
            tax.text(0.03, y, numeric_text(row), va="center", fontsize=9.1)
            if row is not None and numeric_text(row) != "Not estimable":
                x, low, high = [float(row[v]) for v in ("estimate", "CI_low", "CI_high")]
                if low > high:
                    raise ValueError(f"Reversed confidence limits: {scope}/{model}/{group}")
                # Bootstrap percentile CIs need not contain the original point
                # estimate, so draw limits directly rather than using xerr.
                ax.hlines(y, low, high, color=COLORS[group], lw=1.4, zorder=3)
                ax.vlines([low, high], y-0.09, y+0.09, color=COLORS[group], lw=1.1, zorder=3)
                ax.plot(x, y, "o", color=COLORS[group], markersize=5.7, zorder=4)
    if effect == "HR":
        title = "Trajectory groups and 24-month mortality: Cox models"
        subtitle = "Three cohorts with usable dates · common 24-month horizon after the trajectory landmark"
        footer = (
            "G2 is the reference group. Estimates: hazard ratios (HR); horizontal lines: 95% confidence intervals.\n"
            "Global PH checks indicate time variation; see period-specific estimates. Pooled models stratify by cohort."
        )
    else:
        title = "Trajectory groups and next-wave mortality status"
        subtitle = "Four cohorts · CHARLS, HRS, SHARE and KLoSA · logistic regression"
        footer = (
            "G2 is the reference group. Estimates: odds ratios (OR); horizontal lines: 95% confidence intervals.\n"
            "Next-wave status after the trajectory landmark; windows differ across cohorts. Pooled models adjust for cohort. ORs are not hazard ratios."
        )
    fig.suptitle(custom_title or title, fontsize=17, fontweight="bold", y=0.985)
    fig.text(0.5, 0.93, custom_subtitle or subtitle, ha="center", fontsize=10.5)
    fig.text(0.045, 0.034, custom_footer or footer, fontsize=8.8, color="#555555", linespacing=1.6)
    save_figure(fig, stem)


def make_period_forest(model_labels: dict[str, str]) -> None:
    df = read_table("Cox_period_specific_HR.csv", {"model", "scope", "term", "period",
        "estimate", "CI_low", "CI_high", "p_value", "n", "events"})
    df = df.loc[df.term.str.match(r"^trajectoryG[134]_p[123]$")].copy()
    labels = {"0-1 year": "0–12 months", "1-2 years": "12–24 months"}
    if not set(df.period).issubset(labels):
        raise ValueError("Unexpected period in Cox_period_specific_HR.csv")
    df["scope"] = df.period.map(labels)
    df["term"] = df.term.str.replace(r"_p[123]$", "", regex=True)
    # The exported n is the number of split rows, not participants at risk.
    df["n"] = np.nan
    make_forest("Cox_period_specific_HR.csv", "HR", tuple(labels.values()),
        "Fig05_Cox_period_specific_three_cohorts", model_labels, frame=df,
        custom_title="Trajectory associations by follow-up period",
        custom_subtitle="Three cohorts with usable dates · common 24-month horizon; period-specific Cox models",
        custom_footer="G2 is the reference. HRs and 95% CIs vary by period; models stratify by cohort and period. Age, sex and current CAFI (M2) effects also vary.\n"
            "Interpret these as period-specific associations within the selected dated sample, not causal effects.")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--time-unit", choices=("years", "months"), default="years")
    parser.add_argument("--only", choices=("all", "km", "cox", "or", "period"), default="all")
    parser.add_argument("--model1-label", default="M1: age + sex")
    parser.add_argument("--model2-label", default="M2: M1 + current CAFI")
    args = parser.parse_args()
    setup_style()
    labels = {"M1": args.model1_label, "M2": args.model2_label}
    if args.only in ("all", "km"):
        make_km(args.time_unit)
    if args.only in ("all", "cox"):
        make_forest("cox_HR.csv", "HR", THREE, "Fig02_Cox_three_cohorts", labels)
    if args.only in ("all", "or"):
        make_forest("logistic_OR.csv", "OR", FOUR, "Fig03_Logistic_four_cohorts", labels)
    if args.only == "period" or (args.only == "all" and (TABLES / "Cox_period_specific_HR.csv").exists()):
        make_period_forest(labels)


if __name__ == "__main__":
    main()
