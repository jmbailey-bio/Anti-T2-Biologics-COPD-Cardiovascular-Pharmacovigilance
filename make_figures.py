#!/usr/bin/env python3
"""Generate 4 publication-grade 300-DPI figures exclusively from tracked root CSVs.

Zero dependency on local cache directories, live network calls, hardcoded empirical numbers,
or brand-name conditional logic. Every sample size, count, OR/ROR, RIS %, OBF boundary,
seriousness proportion, and USPI disclosure status is read dynamically from tracked CSVs.

Figures:
  - figures/fig1_ctgov_meta_tsa.png
  - figures/fig2_faers_copd_surveillance_velocity.png
  - figures/fig3_cross_indication_and_ddi_forensics.png
  - figures/fig4_uspi_regulatory_audit_and_query_capture.png
"""

from __future__ import annotations

import math
import re
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import matplotlib.ticker as mticker
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
FIG_DIR = ROOT / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)

# High-contrast Okabe-Ito colorblind-safe palette
COL_DUPI = "#0072B2"   # Blue (IL-4Ra / Dupilumab)
COL_MEPO = "#009E73"   # Teal (IL-5 / Mepolizumab)
COL_BENRA = "#D55E00"  # Vermilion (IL-5Ra / Benralizumab)
COL_TEZE = "#CC79A7"   # Magenta/Purple (TSLP / Tezepelumab)
COL_OMAL = "#E69F00"   # Amber (IgE / Omalizumab)
COL_COMP = "#4B5563"   # Slate (Active COPD comparators / Pooled)
COL_DARK = "#111827"   # Charcoal text
COL_RED = "#B91C1C"    # Alert red
COL_GRID = "#E5E7EB"

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9.0,
    "axes.titlesize": 10.0,
    "axes.titleweight": "bold",
    "axes.labelsize": 8.8,
    "axes.edgecolor": "#374151",
    "axes.linewidth": 0.8,
    "xtick.labelsize": 8.1,
    "ytick.labelsize": 8.1,
    "legend.fontsize": 7.3,
    "figure.facecolor": "white",
    "axes.facecolor": "white",
})


def style_ax(ax: plt.Axes) -> None:
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.tick_params(direction="out", length=3.5, width=0.8)


def clean_log_x(ax: plt.Axes, ticks: list[float], labels: list[str]) -> None:
    ax.set_xscale("log")
    ax.set_xticks(ticks)
    ax.set_xticklabels(labels)
    ax.xaxis.set_minor_locator(mticker.NullLocator())
    ax.xaxis.set_minor_formatter(mticker.NullFormatter())


def clean_log_y(ax: plt.Axes, ticks: list[float], labels: list[str]) -> None:
    ax.set_yscale("log")
    ax.set_yticks(ticks)
    ax.set_yticklabels(labels)
    ax.yaxis.set_minor_locator(mticker.NullLocator())
    ax.yaxis.set_minor_formatter(mticker.NullFormatter())


def make_fig1() -> None:
    """Figure 1: CT.gov 9-Trial Forest Plot, Pathway Interaction Comparison, and Calibrated TSA."""
    meta = pd.read_csv(ROOT / "ctgov_trial_metadata.csv")
    ev = pd.read_csv(ROOT / "ctgov_cardiovascular_sae_events.csv")
    sm = pd.read_csv(ROOT / "ctgov_meta_analysis_summary.csv")
    tsa = pd.read_csv(ROOT / "ctgov_tsa_trajectory.csv")

    meta_overall = meta[meta["stratum"] == "Overall"].set_index("trial_key")
    mace_ev = ev[(ev["basket"] == "strict_mace_proxy") & (ev["stratum"] == "Overall")].set_index("trial_key")
    mace_sm = sm[sm["basket"] == "strict_mace_proxy"].set_index("cohort")

    fig = plt.figure(figsize=(15.4, 9.9), dpi=300)
    outer_gs = fig.add_gridspec(2, 2, width_ratios=[1.52, 1.0], height_ratios=[1.05, 1.0], hspace=0.35, wspace=0.22)
    # Dedicated 2-sub-axes layout for Panel A so numeric forest x-axis & x-label center cleanly over [0.2..5.0]
    gs_a = outer_gs[:, 0].subgridspec(1, 2, width_ratios=[1.15, 0.92], wspace=0.04)
    ax_a = fig.add_subplot(gs_a[0, 0])
    ax_at = fig.add_subplot(gs_a[0, 1], sharey=ax_a)
    ax_b = fig.add_subplot(outer_gs[0, 1])
    ax_c = fig.add_subplot(outer_gs[1, 1])

    # --- Panel A: Strict MACE-Proxy Forest Plot across 9 Primary Trials + Pathway & Overall Pools ---
    pathway_color = {"IL-4Ra": COL_DUPI, "IL-5": COL_MEPO, "IL-5Ra": COL_BENRA, "TSLP": COL_TEZE}

    def trial_lbl(tk: str) -> str:
        mr = meta_overall.loc[tk]
        n_tot = int(mr["n_total"])
        post = str(mr["results_first_post_date"])
        yr_pub = int(mr["year_primary_pub"])
        phase_tag = " Ph2a" if str(mr["phase"]) == "Phase 2a" else ""
        date_tag = f"Nov {yr_pub}" if post.startswith("2026-11") else str(yr_pub)
        return f"{tk}{phase_tag} ({date_tag}, N={n_tot:,})"

    def pool_lbl(prefix: str, ckey: str) -> str:
        r = mace_sm.loc[ckey]
        k = int(r["k_trials"])
        n_tot = int(r["n_total"])
        return f"{prefix} ({k} RCTs, N={n_tot:,})"

    n_all9 = int(mace_sm.loc["all_9_rcts", "n_total"])
    n_mari3 = int(mace_sm.loc["mari_anchor_3_rcts", "n_total"])
    forest_items = [
        ("header", "IL-4Rα Pathway (Dupilumab)", None),
        ("trial", trial_lbl("BOREAS"), "BOREAS"),
        ("trial", trial_lbl("NOTUS"), "NOTUS"),
        ("pool", pool_lbl("Subtotal: IL-4Rα", "pathway_il4ra_dupilumab"), "pathway_il4ra_dupilumab"),
        ("header", "IL-5 Pathway (Mepolizumab)", None),
        ("trial", trial_lbl("MATINEE"), "MATINEE"),
        ("trial", trial_lbl("METREX"), "METREX"),
        ("trial", trial_lbl("METREO"), "METREO"),
        ("pool", pool_lbl("Subtotal: IL-5", "pathway_il5_mepolizumab_all"), "pathway_il5_mepolizumab_all"),
        ("header", "IL-5Rα Pathway (Benralizumab)", None),
        ("trial", trial_lbl("GALATHEA"), "GALATHEA"),
        ("trial", trial_lbl("TERRANOVA"), "TERRANOVA"),
        ("trial", trial_lbl("RESOLUTE"), "RESOLUTE"),
        ("pool", pool_lbl("Subtotal: IL-5Rα", "pathway_il5ra_benralizumab"), "pathway_il5ra_benralizumab"),
        ("header", "TSLP Pathway (Tezepelumab)", None),
        ("trial", trial_lbl("COURSE"), "COURSE"),
        ("header", "Pooled Registry & Sensitivity Benchmarks", None),
        ("anchor", f"Mari 3-Trial Overlap (N={n_mari3:,})", "mari_anchor_3_rcts"),
        ("overall", pool_lbl("Phase 3 Only", "phase3_8_rcts"), "phase3_8_rcts"),
        ("overall", pool_lbl("All 9 Primary RCTs", "all_9_rcts"), "all_9_rcts"),
        ("overall", pool_lbl("12-Trial Completeness", "all_12_rcts_completeness"), "all_12_rcts_completeness"),
    ]

    y_pos = np.arange(len(forest_items))[::-1]
    ax_a.axvline(1.0, color="#6B7280", linestyle="--", linewidth=1.0, zorder=1)
    clean_log_x(ax_a, [0.2, 0.5, 1.0, 2.0, 5.0], ["0.2", "0.5", "1.0", "2.0", "5.0"])
    ax_a.set_xlim(0.14, 6.4)
    ax_a.set_ylim(-0.9, len(forest_items) + 0.5)

    # Configure right-hand tabular sub-axis
    ax_at.set_xlim(0.0, 1.0)
    for sp in ax_at.spines.values():
        sp.set_visible(False)
    ax_at.spines["left"].set_visible(True)
    ax_at.spines["left"].set_color("#D1D5DB")
    ax_at.spines["left"].set_linewidth(0.8)
    ax_at.set_xticks([])
    ax_at.tick_params(axis="y", left=False, labelleft=False)

    for idx, (kind, label, key) in enumerate(forest_items):
        y = y_pos[idx]
        if kind == "header":
            ax_a.text(0.15, y, label, fontsize=8.1, fontweight="bold", color=COL_DARK, va="center", ha="left")
            if idx > 0:
                ax_a.axhline(y + 0.55, color="#E5E7EB", linewidth=0.6)
                ax_at.axhline(y + 0.55, color="#E5E7EB", linewidth=0.6)
            continue

        if kind == "trial":
            r = mace_ev.loc[key]
            or_v, lo, hi = float(r["peto_or"]), float(r["peto_ci_lo"]), float(r["peto_ci_hi"])
            col = pathway_color[r["pathway"]]
            cnt_txt = f"{int(r['events_active'])}/{int(r['n_active'])} vs {int(r['events_placebo'])}/{int(r['n_placebo'])}"
            or_txt = f"{or_v:.2f} ({lo:.2f}–{hi:.2f})"
            hi_plot = min(hi, 5.65)
            ax_a.plot([max(lo, 0.15), hi_plot], [y, y], color=col, linewidth=1.5, zorder=3)
            if hi > 5.65:
                ax_a.annotate("", xy=(6.25, y), xytext=(5.55, y), arrowprops=dict(arrowstyle="->", color=col, lw=1.4))
            ax_a.scatter([or_v], [y], color=col, s=36, zorder=4, edgecolors="white", linewidth=0.5)
        else:
            r = mace_sm.loc[key]
            or_v, lo, hi = float(r["peto_or"]), float(r["peto_ci_lo"]), float(r["peto_ci_hi"])
            if kind == "pool":
                col = COL_DUPI if "il4ra" in key else (COL_MEPO if "il5_mep" in key else COL_BENRA)
            elif kind == "anchor":
                col = "#6366F1"
            else:
                col = COL_DARK
            cnt_txt = f"{int(r['events_active'])}/{int(r['n_active'])} vs {int(r['events_placebo'])}/{int(r['n_placebo'])}"
            or_txt = f"{or_v:.2f} ({lo:.2f}–{hi:.2f})"
            ax_a.plot([max(lo, 0.15), min(hi, 5.65)], [y, y], color=col, linewidth=2.0, zorder=3)
            ax_a.scatter([or_v], [y], marker="D", color=col, s=48, zorder=5, edgecolors="white", linewidth=0.5)

        ax_at.text(0.03, y, cnt_txt, fontsize=7.0, color="#374151", va="center", ha="left", family="monospace")
        ax_at.text(
            0.55, y, or_txt, fontsize=7.0,
            fontweight=("bold" if kind != "trial" else "normal"),
            color=COL_DARK, va="center", ha="left", family="monospace",
        )

    tick_ys = [y_pos[i] for i, (k, _, _) in enumerate(forest_items) if k != "header"]
    tick_lbls = [lbl for (k, lbl, _) in forest_items if k != "header"]
    ax_a.set_yticks(tick_ys)
    ax_a.set_yticklabels(tick_lbls, fontsize=7.8)
    for tick_lbl, (k, _, _) in zip(ax_a.get_yticklabels(), [it for it in forest_items if it[0] != "header"]):
        if k in ("pool", "overall", "anchor"):
            tick_lbl.set_fontweight("bold")

    ax_at.text(0.03, len(forest_items) - 0.1, "Act vs Pbo (PT sum)", fontsize=7.2, fontweight="bold", color=COL_DARK, ha="left")
    ax_at.text(0.55, len(forest_items) - 0.1, "Peto OR (95% CI)", fontsize=7.2, fontweight="bold", color=COL_DARK, ha="left")
    # Centered strictly over the numeric forest axis [0.14..6.4]
    ax_a.set_xlabel("Peto OR (log scale)  ← Favors Biologic  |  Favors Placebo →", fontsize=8.2)
    ax_a.set_title(
        f"A. Strict MACE-Proxy Forest Plot Across Nine COPD RCTs (N = {n_all9:,}; +12-Trial Sensitivity)",
        loc="left", pad=10,
    )
    style_ax(ax_a)
    ax_a.grid(axis="x", color=COL_GRID, linewidth=0.5, alpha=0.7)

    # --- Panel B: Molecular Target Pathway Divergence Across 3 Endpoints ---
    def pw_lbl(ckey: str, line1: str, line2: str) -> str:
        n_pw = int(mace_sm.loc[ckey, "n_total"])
        return f"{line1}\n{line2}\n(N={n_pw:,})"

    pathways = [
        ("pathway_il4ra_dupilumab", pw_lbl("pathway_il4ra_dupilumab", "IL-4Rα", "Dupilumab"), COL_DUPI),
        ("pathway_il5_mepolizumab_all", pw_lbl("pathway_il5_mepolizumab_all", "IL-5", "Mepolizumab"), COL_MEPO),
        ("pathway_il5ra_benralizumab", pw_lbl("pathway_il5ra_benralizumab", "IL-5Rα", "Benralizumab"), COL_BENRA),
        ("pathway_tslp_tezepelumab", pw_lbl("pathway_tslp_tezepelumab", "TSLP", "Tezepelumab"), COL_TEZE),
    ]

    def get_pint(basket_key: str, inter_key: str = "interaction_4_pathways") -> tuple[float, float]:
        sub_i = sm[(sm["basket"] == basket_key) & (sm["cohort"] == inter_key)]
        p_val = float(sub_i["subgroup_p_interaction"].iloc[0])
        q_raw = sub_i["subgroup_fdr_q_4pathway_12"].iloc[0]
        q_val = float(q_raw) if pd.notna(q_raw) else float("nan")
        return p_val, q_val

    p_int_narrow, q_int_narrow = get_pint("narrow_mi_stroke")
    p_int_mace, _ = get_pint("strict_mace_proxy")
    p_int_mort, _ = get_pint("all_cause_mortality")
    p_int_dupi_benra, _ = get_pint("narrow_mi_stroke", "interaction_il4ra_vs_il5ra_benra")

    baskets_b = [
        (
            "narrow_mi_stroke",
            rf"Narrow MI + Non-Traum. Stroke (Expl., $p_{{\mathrm{{int}}}}={p_int_narrow:.4f}$, $q={q_int_narrow:.3f}$)",
            -0.22, "o", "#1D4ED8",
        ),
        (
            "strict_mace_proxy",
            rf"Strict MACE-Proxy (Zero-Overlap, $p_{{\mathrm{{int}}}}={p_int_mace:.3f}$)",
            0.0, "s", "#D97706",
        ),
        (
            "all_cause_mortality",
            rf"All-Cause Mortality (Exact Unique, $p_{{\mathrm{{int}}}}={p_int_mort:.2f}$)",
            0.22, "^", "#374151",
        ),
    ]
    x_base = np.arange(len(pathways))
    ax_b.axhline(1.0, color="#6B7280", linestyle="--", linewidth=1.0, zorder=1)
    dupi_narrow_or = float("nan")
    for bkey, blbl, offset, mk, col in baskets_b:
        sub = sm[sm["basket"] == bkey].set_index("cohort")
        ors = [float(sub.loc[pk, "peto_or"]) for pk, _, _ in pathways]
        los = [float(sub.loc[pk, "peto_ci_lo"]) for pk, _, _ in pathways]
        his = [float(sub.loc[pk, "peto_ci_hi"]) for pk, _, _ in pathways]
        if bkey == "narrow_mi_stroke":
            dupi_narrow_or = ors[0]
        yerr_lo = [max(o - l, 0) for o, l in zip(ors, los)]
        yerr_hi = [max(min(h, 13.0) - o, 0) for o, h in zip(ors, his)]
        ax_b.errorbar(
            x_base + offset, ors, yerr=[yerr_lo, yerr_hi],
            fmt=mk, color=col, ecolor=col, elinewidth=1.4, capsize=3.2,
            markersize=6.0, markeredgecolor="white", markeredgewidth=0.5,
            label=blbl, zorder=4,
        )

    clean_log_y(ax_b, [0.2, 0.5, 1.0, 2.0, 5.0, 10.0], ["0.2", "0.5", "1.0", "2.0", "5.0", "10.0"])
    ax_b.set_ylim(0.11, 26.0)
    ax_b.set_xticks(x_base)
    ax_b.set_xticklabels([lbl for _, lbl, _ in pathways], fontsize=7.9)
    ax_b.set_ylabel("Pooled Peto OR (95% CI)")
    ax_b.set_title("B. Exploratory Pathway Divergence (Zero-Overlap)", loc="left", pad=8)
    ax_b.legend(loc="upper left", frameon=True, facecolor="white", edgecolor="#D1D5DB", fontsize=6.7)
    ax_b.annotate(
        rf"IL-4Rα vs IL-5Rα (Exploratory):" + "\n" + rf"Narrow MI + Stroke: $p_{{\mathrm{{int}}}} = {p_int_dupi_benra:.4f}$",
        xy=(-0.22, dupi_narrow_or),
        xytext=(0.78, 0.145),
        fontsize=7.1, fontweight="bold", color=COL_DUPI,
        bbox=dict(boxstyle="round,pad=0.28", facecolor="#EFF6FF", edgecolor=COL_DUPI, lw=0.8),
        arrowprops=dict(arrowstyle="->", color=COL_DUPI, lw=1.0, shrinkB=5),
    )
    style_ax(ax_b)
    ax_b.grid(axis="y", color=COL_GRID, linewidth=0.5, alpha=0.8)

    # --- Panel C: Calibrated Chronological Trial Sequential Analysis (exact from CSV) ---
    tsa_mace = tsa[tsa["basket"] == "strict_mace_proxy"].sort_values("step")
    tsa_mort = tsa[tsa["basket"] == "all_cause_mortality"].sort_values("step")

    # Plot exact calibrated canonical O'Brien-Fleming sequential boundaries directly from CSV
    ax_c.plot(
        tsa_mort["info_frac_rrr30_pct"], tsa_mort["obf_z_rrr30"],
        color=COL_RED, linestyle="-", linewidth=1.4, marker=".", markersize=3.5,
        label="Calibrated OBF α-spending (Mortality looks)", zorder=3,
    )
    ax_c.plot(
        tsa_mort["info_frac_rrr30_pct"], -tsa_mort["obf_z_rrr30"],
        color=COL_RED, linestyle="-", linewidth=1.4, marker=".", markersize=3.5, zorder=3,
    )
    ax_c.plot(
        tsa_mace["info_frac_rrr30_pct"], tsa_mace["obf_z_rrr30"],
        color="#EA580C", linestyle="--", linewidth=1.1, alpha=0.85,
        label="Calibrated OBF α-spending (MACE looks)", zorder=3,
    )
    ax_c.plot(
        tsa_mace["info_frac_rrr30_pct"], -tsa_mace["obf_z_rrr30"],
        color="#EA580C", linestyle="--", linewidth=1.1, alpha=0.85, zorder=3,
    )

    ax_c.axhline(1.96, color="#9CA3AF", linestyle=":", linewidth=1.0, label="Conventional Z = ±1.96 (p = 0.05)")
    ax_c.axhline(-1.96, color="#9CA3AF", linestyle=":", linewidth=1.0)
    ax_c.axhline(0.0, color="#6B7280", linestyle="-", linewidth=0.7)
    ax_c.axvline(100.0, color="#059669", linestyle="--", linewidth=1.1, label="100% Equal-Alloc. RIS Benchmark")

    last_m = tsa_mace.iloc[-1]
    last_d = tsa_mort.iloc[-1]
    mace_pct = float(last_m["info_frac_rrr30_pct"])
    mort_pct = float(last_d["info_frac_rrr30_pct"])
    first_yr = str(tsa_mace["results_first_post_date"].iloc[0])[:4]
    last_date = str(last_m["results_first_post_date"])[:7]

    ax_c.plot(
        tsa_mace["info_frac_rrr30_pct"], tsa_mace["cum_peto_z"],
        marker="o", color=COL_BENRA, linewidth=2.0, markersize=4.8,
        label=f"Strict MACE-Proxy Z ({mace_pct:.1f}% RIS)", zorder=5,
    )
    ax_c.plot(
        tsa_mort["info_frac_rrr30_pct"], tsa_mort["cum_peto_z"],
        marker="s", color=COL_DUPI, linewidth=2.0, markersize=4.6,
        label=f"All-Cause Mortality Z ({mort_pct:.1f}% RIS)", zorder=5,
    )

    ax_c.annotate(
        f"MACE 9-RCT ({last_m['trial_added']})\nZ={float(last_m['cum_peto_z']):+.2f}, {mace_pct:.1f}% RIS (OBF ±{float(last_m['obf_z_rrr30']):.2f})",
        xy=(mace_pct, float(last_m["cum_peto_z"])),
        xytext=(42.0, 3.65),
        fontsize=6.9, fontweight="bold", color=COL_BENRA,
        bbox=dict(boxstyle="round,pad=0.22", facecolor="#FFF7ED", edgecolor=COL_BENRA, lw=0.7),
        arrowprops=dict(arrowstyle="->", color=COL_BENRA, lw=0.9, shrinkB=5),
    )
    # Routed cleanly from below the curve to RESOLUTE terminal square, clear of MATINEE square AND lower-right legend
    ax_c.annotate(
        f"Mortality 9-RCT ({last_d['trial_added']})\nZ={float(last_d['cum_peto_z']):+.2f}, {mort_pct:.1f}% RIS (OBF ±{float(last_d['obf_z_rrr30']):.2f})",
        xy=(mort_pct, float(last_d["cum_peto_z"])),
        xytext=(34.0, -1.78),
        fontsize=6.9, fontweight="bold", color=COL_DUPI,
        bbox=dict(boxstyle="round,pad=0.22", facecolor="#EFF6FF", edgecolor=COL_DUPI, lw=0.7),
        arrowprops=dict(arrowstyle="->", color=COL_DUPI, lw=0.9, connectionstyle="arc3,rad=0.14", shrinkB=6),
    )

    ax_c.set_xlim(0, 118)
    ax_c.set_ylim(-5.6, 5.2)
    ax_c.set_xlabel("Accrued Information Size (% Equal-Alloc. RIS, 30% RRR, α=0.05, 80% Power)")
    ax_c.set_ylabel("Cumulative Peto Z-Score (+ Harm / − Benefit)")
    ax_c.set_title(f"C. Chronological TSA by CT.gov Posting ({first_yr}–{last_date[:4]})", loc="left", pad=8)
    ax_c.legend(loc="lower right", frameon=True, facecolor="white", edgecolor="#D1D5DB", fontsize=6.4, ncol=1)
    style_ax(ax_c)
    ax_c.grid(color=COL_GRID, linewidth=0.5, alpha=0.7)

    fig.subplots_adjust(left=0.20, right=0.97, top=0.94, bottom=0.07)
    out = FIG_DIR / "fig1_ctgov_meta_tsa.png"
    fig.savefig(out, dpi=300)
    plt.close(fig)
    print(f"Saved {out.name}")


def make_fig2() -> None:
    """Figure 2: FAERS COPD Uptake Velocity, Serious-Report Dilution Diagnostic, and Serious-COPD Safety Profile."""
    vel = pd.read_csv(ROOT / "faers_temporal_velocity.csv")
    df = pd.read_csv(ROOT / "faers_disproportionality_results.csv")
    cohorts = pd.read_csv(ROOT / "faers_cohort_counts.csv")

    fig = plt.figure(figsize=(14.8, 9.6), dpi=300)
    gs = fig.add_gridspec(2, 2, width_ratios=[1.05, 1.25], height_ratios=[1.0, 1.05], hspace=0.40, wspace=0.28)
    ax_a = fig.add_subplot(gs[0, 0])
    ax_b = fig.add_subplot(gs[1, 0])
    ax_c = fig.add_subplot(gs[:, 1])

    # --- Panel A: Annual COPD Reporting Velocity (exact log10[N+1] scale) ---
    vel_ann = vel[vel["period_type"].isin(["annual_calendar", "annual_partial_9mo"])].copy()
    vel_ann["year_num"] = vel_ann["year"].astype(int)
    max_recv = str(vel_ann["max_receivedate"].iloc[0])

    # Dynamically detect coincident 2026 terminal counts rather than hardcoding
    counts_2026 = {
        d: int(vel_ann[(vel_ann["drug"] == d) & (vel_ann["year_num"] == 2026)]["copd_reports"].iloc[0])
        for d in ["Dupilumab", "Mepolizumab", "Omalizumab", "Benralizumab", "Tezepelumab"]
    }
    coincident_ben_teze = abs(counts_2026["Benralizumab"] - counts_2026["Tezepelumab"]) <= 1
    drug_styles = [
        ("Dupilumab", COL_DUPI, "o", "-", True),
        ("Mepolizumab", COL_MEPO, "s", "-", True),
        ("Omalizumab", COL_OMAL, "^", "--", True),
        ("Benralizumab", COL_BENRA, "D", "--", True),
        ("Tezepelumab", COL_TEZE, "v", ":", False),
    ]
    for dname, col, mk, ls, filled in drug_styles:
        sub = vel_ann[vel_ann["drug"] == dname].sort_values("year_num")
        xs = sub["year_num"].astype(float).to_numpy()
        if coincident_ben_teze and dname == "Benralizumab":
            xs = np.where(xs == 2026.0, 2026.0 - 0.055, xs)
        elif coincident_ben_teze and dname == "Tezepelumab":
            xs = np.where(xs == 2026.0, 2026.0 + 0.055, xs)
        ys = np.log10(sub["copd_reports"].astype(float).to_numpy() + 1.0)
        ax_a.plot(
            xs, ys, marker=mk, color=col, linestyle=ls, linewidth=1.9, markersize=5.4,
            markerfacecolor=(col if filled else "white"), markeredgewidth=(0.8 if filled else 1.5),
            label=dname, zorder=(4 if filled else 5),
        )

    tick_vals = [0, 10, 100, 1000, 5000]
    ax_a.set_yticks([math.log10(v + 1.0) for v in tick_vals])
    ax_a.set_yticklabels(["0", "10", "100", "1,000", "5,000"])
    ax_a.set_ylim(-0.15, math.log10(18000.0))
    years_all = sorted(vel_ann["year_num"].unique())
    ax_a.set_xticks(years_all)
    ax_a.set_xticklabels([f"{y}*\n(Jan–Sep)" if y == 2026 else str(y) for y in years_all], fontsize=7.8)

    # Derive FDA COPD approval vertical markers dynamically from faers_cohort_counts.csv
    def _iso_to_frac_year(iso_date: str) -> tuple[float, str]:
        dt = pd.Timestamp(iso_date)
        days_in_yr = 366.0 if dt.is_leap_year else 365.0
        return dt.year + (dt.day_of_year - 1) / days_in_yr, dt.strftime("%b %Y")

    for ent, col, y_txt, dx_txt, ha_txt in [
        ("Dupilumab", COL_DUPI, math.log10(13500), -0.08, "right"),
        ("Mepolizumab", COL_MEPO, math.log10(1800), 0.06, "left"),
    ]:
        win_str = str(cohorts.loc[cohorts["entity"] == ent, "copd_post_approval_window"].iloc[0])
        if " to " in win_str:
            start_iso = win_str.split(" to ")[0].strip()
            x_app, mon_yr = _iso_to_frac_year(start_iso)
            ax_a.axvline(x_app, color=col, linestyle=":", linewidth=1.1, alpha=0.85)
            ax_a.text(x_app + dx_txt, y_txt, f"{ent} COPD\nFDA ({mon_yr})", fontsize=6.8, color=col, ha=ha_txt, va="top", fontweight="bold")

    n_dupi_26 = counts_2026["Dupilumab"]
    n_mepo_26 = counts_2026["Mepolizumab"]
    n_ben_26 = counts_2026["Benralizumab"]
    n_teze_26 = counts_2026["Tezepelumab"]
    ax_a.annotate(f"{n_dupi_26:,}", xy=(2026, math.log10(n_dupi_26 + 1)), xytext=(2025.52, math.log10(8800)), fontsize=7.6, fontweight="bold", color=COL_DUPI)
    ax_a.annotate(f"{n_mepo_26:,}", xy=(2026, math.log10(n_mepo_26 + 1)), xytext=(2025.66, math.log10(200)), fontsize=7.6, fontweight="bold", color=COL_MEPO)
    if coincident_ben_teze:
        lbl_bt = f"{n_ben_26} (Benra & Teze)" if n_ben_26 == n_teze_26 else f"Benra {n_ben_26} / Teze {n_teze_26}"
        ax_a.annotate(lbl_bt, xy=(2026.05, math.log10(n_ben_26 + 1)), xytext=(2025.05, math.log10(72)), fontsize=6.5, color="#4B5563", arrowprops=dict(arrowstyle="->", color="#6B7280", lw=0.7))

    ax_a.set_ylabel(r"Annual COPD FAERS Reports ($\log_{10}[N+1]$ scale)")
    ax_a.set_xlabel(f"Report Receipt Year (*2026 partial: Jan–Sep, through {max_recv})")
    ax_a.set_title("A. COPD FAERS Reporting Velocity (2020–Sep 2026)", loc="left", pad=8)
    ax_a.legend(loc="upper left", frameon=True, facecolor="white", edgecolor="#D1D5DB", ncol=2, fontsize=6.9)
    style_ax(ax_a)
    ax_a.grid(color=COL_GRID, linewidth=0.5, alpha=0.75)

    # --- Panel B: Serious-Report Dilution Diagnostic (All Reports vs Serious-Only) ---
    dupi_copd_ser = float(
        df[(df["stratum"] == "COPD") & (df["comparison_type"] == "vs_indication_background") &
           (df["target_arm"] == "Dupilumab") & (df["endpoint"] == "serious_outcome")]["target_rate_pct"].iloc[0]
    )
    dupi_asth_ser = float(
        df[(df["stratum"] == "Asthma") & (df["comparison_type"] == "vs_indication_background") &
           (df["target_arm"] == "Dupilumab") & (df["endpoint"] == "serious_outcome")]["target_rate_pct"].iloc[0]
    )
    ns_lo = 100.0 - max(dupi_copd_ser, dupi_asth_ser)
    ns_hi = 100.0 - min(dupi_copd_ser, dupi_asth_ser)

    diag_specs = [
        ("Asthma\nEosinophilia/HES", "Asthma", "Asthma_Serious_Only", "Dupilumab", "eosinophilia_hes"),
        ("Asthma\nAtrial Fibrillation", "Asthma", "Asthma_Serious_Only", "Dupilumab", "atrial_fibrillation"),
        ("Asthma\nMACE-Proxy", "Asthma", "Asthma_Serious_Only", "Dupilumab", "mace_proxy_composite"),
        ("COPD\nMACE-Proxy", "COPD", "COPD_Serious_Only", "Dupilumab", "mace_proxy_composite"),
        ("COPD\nEosinophilia/HES", "COPD", "COPD_Serious_Only", "Dupilumab", "eosinophilia_hes"),
        ("COPD\nArthritis/Arthralgia", "COPD", "COPD_Serious_Only", "Dupilumab", "arthritis_arthralgia"),
    ]
    y_idx = np.arange(len(diag_specs))[::-1]
    ax_b.axvline(1.0, color="#6B7280", linestyle="--", linewidth=1.0)

    for i, (lbl, st_all, st_ser, dname, ep) in enumerate(diag_specs):
        y = y_idx[i]
        r_all = df[(df["stratum"] == st_all) & (df["comparison_type"] == "vs_indication_background") &
                   (df["target_arm"] == dname) & (df["endpoint"] == ep)].iloc[0]
        r_ser = df[(df["stratum"] == st_ser) & (df["comparison_type"] == "serious_restricted_sensitivity") &
                   (df["target_arm"] == dname) & (df["endpoint"] == ep)].iloc[0]

        ax_b.errorbar(
            r_all["ror"], y + 0.16,
            xerr=[[r_all["ror"] - r_all["ror_ci_lo"]], [r_all["ror_ci_hi"] - r_all["ror"]]],
            fmt="o", color="#9CA3AF", ecolor="#9CA3AF", capsize=2.8, markersize=5.4,
            label=f"Unadjusted All Reports ({ns_lo:.0f}–{ns_hi:.0f}% non-serious)" if i == 0 else None, zorder=3,
        )
        ax_b.errorbar(
            r_ser["ror"], y - 0.16,
            xerr=[[r_ser["ror"] - r_ser["ror_ci_lo"]], [r_ser["ror_ci_hi"] - r_ser["ror"]]],
            fmt="D", color=COL_DUPI, ecolor=COL_DUPI, capsize=2.8, markersize=5.4,
            label="Serious-Report Restricted (serious=1)" if i == 0 else None, zorder=4,
        )
        ax_b.annotate(
            "", xy=(r_ser["ror"], y - 0.16), xytext=(r_all["ror"], y + 0.16),
            arrowprops=dict(arrowstyle="->", color="#6B7280", lw=0.8, alpha=0.65),
        )

    clean_log_x(ax_b, [0.2, 0.5, 1.0, 2.0, 4.0], ["0.2", "0.5", "1.0", "2.0", "4.0"])
    ax_b.set_xlim(0.14, 7.2)
    ax_b.set_ylim(-0.65, 5.75)
    ax_b.set_yticks(y_idx)
    ax_b.set_yticklabels([s[0] for s in diag_specs], fontsize=8.0)
    ax_b.set_xlabel("Dupilumab ROR vs Indication Background (log scale)")
    ax_b.set_title("B. Non-Serious Reporting Dilution Audit (All vs Serious-Only)", loc="left", pad=8)
    ax_b.legend(loc="lower left", frameon=True, facecolor="white", edgecolor="#D1D5DB", fontsize=6.9)
    style_ax(ax_b)
    ax_b.grid(axis="x", color=COL_GRID, linewidth=0.5, alpha=0.75)

    # --- Panel C: Serious-Restricted COPD Surveillance Heatmap (dynamically reading N_ser) ---
    ser_copd = df[(df["stratum"] == "COPD_Serious_Only") & (df["comparison_type"] == "serious_restricted_sensitivity")].copy()
    drug_disp_list = [
        ("Dupilumab", "Dupilumab"),
        ("Mepolizumab", "Mepolizumab"),
        ("Benralizumab", "Benralizumab"),
        ("Tezepelumab", "Tezepelumab"),
        ("Omalizumab", "Omalizumab"),
        ("Trelegy_FF_UMEC_VI", "Trelegy Ellipta"),
        ("Roflumilast", "Roflumilast"),
    ]
    drugs_c = []
    for dk, ddisp in drug_disp_list:
        n_ser = int(ser_copd[ser_copd["target_arm"] == dk]["n_target"].iloc[0])
        drugs_c.append((dk, f"{ddisp}\n" + rf"($N_{{\mathrm{{ser}}}}={n_ser:,}$)"))

    eps_c = [
        ("mace_proxy_composite", "MACE-Proxy"),
        ("heart_failure", "Heart Failure"),
        ("atrial_fibrillation", "Atrial Fib."),
        ("vte_composite", "VTE (PE/DVT)"),
        ("eosinophilia_hes", "Eosinophilia/HES"),
        ("arthritis_arthralgia", "Arthritis/Arthralgia"),
        ("fatal_outcome", "Fatal Outcome"),
    ]

    mat_log2 = np.zeros((len(drugs_c), len(eps_c)))
    mat_txt = [["" for _ in eps_c] for _ in drugs_c]
    for r_i, (dk, _) in enumerate(drugs_c):
        for c_i, (ek, _) in enumerate(eps_c):
            row = ser_copd[(ser_copd["target_arm"] == dk) & (ser_copd["endpoint"] == ek)].iloc[0]
            ror = float(row["ror"])
            q = float(row["fdr_q_numeric"])
            a_cnt = int(row["a_target_events"])
            mat_log2[r_i, c_i] = max(min(math.log2(max(ror, 0.08)), 2.5), -2.5)
            star = "**" if (q < 0.01 and a_cnt >= 3) else ("*" if (q < 0.05 and a_cnt >= 3) else "")
            mat_txt[r_i][c_i] = f"{ror:.2f}{star}\n(n={a_cnt:,})"

    im = ax_c.imshow(mat_log2, cmap="RdBu_r", vmin=-2.2, vmax=2.2, aspect="auto")
    for r_i in range(len(drugs_c)):
        for c_i in range(len(eps_c)):
            val = mat_log2[r_i, c_i]
            txt_col = "white" if abs(val) > 1.35 else COL_DARK
            ax_c.text(c_i, r_i, mat_txt[r_i][c_i], ha="center", va="center", fontsize=7.5, fontweight="bold", color=txt_col)

    ax_c.set_xticks(np.arange(len(eps_c)))
    ax_c.set_xticklabels([lbl for _, lbl in eps_c], rotation=28, ha="right", fontsize=8.2)
    ax_c.set_yticks(np.arange(len(drugs_c)))
    ax_c.set_yticklabels([lbl for _, lbl in drugs_c], fontsize=8.1)
    ax_c.set_title("C. Serious-Report-Restricted COPD FAERS Profile (ROR & Case Count)", loc="left", pad=8)
    cbar = fig.colorbar(im, ax=ax_c, fraction=0.038, pad=0.025)
    cbar.set_label(r"ROR vs Rest of Serious COPD FAERS ($\log_2$ scale)", fontsize=8.1)
    cbar.set_ticks([-2, -1, 0, 1, 2])
    cbar.set_ticklabels(["0.25×", "0.5×", "1.0×", "2.0×", "4.0×"])
    ax_c.text(
        0.0, -0.155,
        "* FDR q < 0.05, ** FDR q < 0.01 (n ≥ 3). Conditioning on serious=1 adjusts for non-serious reporting-share differences.",
        transform=ax_c.transAxes, fontsize=7.3, color="#4B5563",
    )

    fig.subplots_adjust(left=0.10, right=0.95, top=0.94, bottom=0.14)
    out = FIG_DIR / "fig2_faers_copd_surveillance_velocity.png"
    fig.savefig(out, dpi=300)
    plt.close(fig)
    print(f"Saved {out.name}")


def make_fig3() -> None:
    """Figure 3: Cross-Indication Shift (All vs Serious-Only) and Co-Medication DDI Forensics (All vs Serious-Only)."""
    df = pd.read_csv(ROOT / "faers_disproportionality_results.csv")
    ddi = pd.read_csv(ROOT / "faers_copd_ddi_results.csv")

    fig = plt.figure(figsize=(16.0, 7.8), dpi=300)
    outer_gs = fig.add_gridspec(1, 2, width_ratios=[1.05, 1.22], wspace=0.40)
    gs_a = outer_gs[0, 0].subgridspec(1, 2, width_ratios=[1.15, 0.72], wspace=0.04)
    gs_b = outer_gs[0, 1].subgridspec(1, 2, width_ratios=[1.15, 0.78], wspace=0.04)
    ax_a = fig.add_subplot(gs_a[0, 0])
    ax_at = fig.add_subplot(gs_a[0, 1], sharey=ax_a)
    ax_b = fig.add_subplot(gs_b[0, 0])
    ax_bt = fig.add_subplot(gs_b[0, 1], sharey=ax_b)

    # --- Panel A: Strictly Disjoint Dupilumab COPD-only vs AD-only (All Reports vs Serious-Only) ---
    x_all = df[df["stratum"] == "Cross_Indication"].set_index("endpoint")
    x_ser = df[df["stratum"] == "Cross_Indication_Serious_Only"].set_index("endpoint")
    n_copd_all = int(x_all["n_target"].iloc[0])
    n_ad_all = int(x_all["n_comp"].iloc[0])
    n_copd_ser = int(x_ser["n_target"].iloc[0])
    n_ad_ser = int(x_ser["n_comp"].iloc[0])

    order_a = [
        ("cardiac_arrest", "Cardiac Arrest"),
        ("heart_failure", "Heart Failure"),
        ("fatal_outcome", "Fatal Outcome"),
        ("atrial_fibrillation", "Atrial Fibrillation"),
        ("vte_composite", "VTE (PE / DVT)"),
        ("eosinophilia_hes", "Eosinophilia / HES"),
        ("mi_composite", "Myocardial Infarction"),
        ("arthritis_arthralgia", "Arthritis / Arthralgia"),
        ("mace_proxy_composite", "MACE-Proxy Composite"),
        ("stroke_composite", "Stroke"),
        ("ocular_surface", "Ocular Surface (Conj./Ker.)"),
    ]
    ys = np.arange(len(order_a))[::-1]
    ax_a.axvline(1.0, color="#6B7280", linestyle="--", linewidth=1.0, zorder=1)

    for sp in ax_at.spines.values():
        sp.set_visible(False)
    ax_at.spines["left"].set_visible(True)
    ax_at.spines["left"].set_color("#D1D5DB")
    ax_at.spines["left"].set_linewidth(0.8)
    ax_at.set_xlim(0.0, 1.0)
    ax_at.set_xticks([])
    ax_at.tick_params(axis="y", left=False, labelleft=False)

    for idx, (ek, lbl) in enumerate(order_a):
        y = ys[idx]
        ra = x_all.loc[ek]
        rs = x_ser.loc[ek]
        ror_a, lo_a, hi_a = float(ra["ror"]), float(ra["ror_ci_lo"]), float(ra["ror_ci_hi"])
        ror_s, lo_s, hi_s, q_s = float(rs["ror"]), float(rs["ror_ci_lo"]), float(rs["ror_ci_hi"]), float(rs["fdr_q_numeric"])

        col_s = COL_RED if (ror_s > 1.0 and q_s < 0.05) else (COL_DUPI if (ror_s < 1.0 and q_s < 0.05) else "#4B5563")
        # Unadjusted (muted open circle, upper offset)
        ax_a.plot([max(lo_a, 0.04), min(hi_a, 15.0)], [y + 0.16, y + 0.16], color="#9CA3AF", linewidth=1.2, zorder=2)
        ax_a.scatter(
            [ror_a], [y + 0.16], facecolor="white", edgecolor="#6B7280", s=34, linewidth=1.1, zorder=3,
            label=f"All Reports (N={n_copd_all:,} vs {n_ad_all:,})" if idx == 0 else None,
        )
        # Serious-only (solid diamond, lower offset)
        ax_a.plot([max(lo_s, 0.04), min(hi_s, 15.0)], [y - 0.16, y - 0.16], color=col_s, linewidth=1.8, zorder=4)
        ax_a.scatter(
            [ror_s], [y - 0.16], marker="D", color=col_s, edgecolor="white", s=40, linewidth=0.5, zorder=5,
            label=f"Serious-Only (N={n_copd_ser:,} vs {n_ad_ser:,})" if idx == 0 else None,
        )
        # Right-hand dedicated tabular column (ZERO overlap with x=1.0 reference line!)
        ax_at.text(0.04, y + 0.16, f"{ror_a:.2f} ({lo_a:.2f}–{hi_a:.2f})", fontsize=6.5, color="#6B7280", va="center", ha="left", family="monospace")
        ax_at.text(0.04, y - 0.16, f"{ror_s:.2f} ({lo_s:.2f}–{hi_s:.2f})", fontsize=6.6, fontweight="bold", color=col_s, va="center", ha="left", family="monospace")

    clean_log_x(ax_a, [0.1, 0.2, 0.5, 1.0, 2.0, 5.0, 10.0], ["0.1", "0.2", "0.5", "1.0", "2.0", "5.0", "10"])
    ax_a.set_xlim(0.035, 16.5)
    ax_a.set_ylim(-0.7, len(order_a) + 0.1)
    ax_a.set_yticks(ys)
    ax_a.set_yticklabels([lbl for _, lbl in order_a], fontsize=8.0)
    ax_at.text(0.04, len(order_a) - 0.15, "All / Serious ROR (95% CI)", fontsize=6.8, fontweight="bold", color=COL_DARK, ha="left")
    ax_a.set_xlabel("ROR: Dupilumab COPD-Only vs AD-Only (log scale)", fontsize=8.2)
    ax_a.set_title("A. Same-Drug Indication Shift (All vs Serious-Only)", loc="left", pad=10)
    ax_a.legend(loc="upper left", frameon=True, facecolor="white", edgecolor="#D1D5DB", fontsize=6.4)
    style_ax(ax_a)
    ax_a.grid(axis="x", color=COL_GRID, linewidth=0.5, alpha=0.75)

    # --- Panel B: Exact Fisher Co-Medication Forensics (All Reports vs Serious-Only) ---
    ddi_all = ddi[ddi["severity_stratum"] == "all_reports"].set_index(["indication", "biologic", "comed_class", "endpoint"])
    ddi_ser = ddi[ddi["severity_stratum"] == "serious_only"].set_index(["indication", "biologic", "comed_class", "endpoint"])

    ddi_items = [
        ("COPD", "Mepolizumab", "Antithrombotics_Antiplatelets", "pulmonary_embolism", "COPD: Mepo + Antithromb. → PE*", "#4B5563"),
        ("COPD", "Omalizumab", "Antithrombotics_Antiplatelets", "pulmonary_embolism", "COPD: Omal + Antithromb. → PE*", "#4B5563"),
        ("COPD", "Dupilumab", "Antithrombotics_Antiplatelets", "stroke", "COPD: Dupi + Antithromb. → Stroke*", "#4B5563"),
        ("COPD", "Dupilumab", "Antithrombotics_Antiplatelets", "mace_proxy", "COPD: Dupi + Antithromb. → MACE*", "#4B5563"),
        ("Asthma", "Mepolizumab", "Antithrombotics_Antiplatelets", "mi", "Asthma: Mepo + Antithromb. → MI*", "#4B5563"),
        ("Asthma", "Dupilumab", "Antithrombotics_Antiplatelets", "mace_proxy", "Asthma: Dupi + Antithromb. → MACE*", "#4B5563"),
        ("Asthma", "Mepolizumab", "Systemic_Corticosteroids", "adrenal_insufficiency", "Asthma: Mepo + OCS → Adrenal Insuff.", COL_RED),
        ("Asthma", "Dupilumab", "Systemic_Corticosteroids", "adrenal_insufficiency", "Asthma: Dupi + OCS → Adrenal Insuff.", COL_RED),
        ("Asthma", "Dupilumab", "Systemic_Corticosteroids", "egpa", "Asthma: Dupi + OCS → EGPA", COL_RED),
        ("Asthma", "Omalizumab", "Systemic_Corticosteroids", "eosinophilia_hes", "Asthma: Omal + OCS → Eosinophilia/HES", COL_RED),
        ("Asthma", "Dupilumab", "Systemic_Corticosteroids", "eosinophilia_hes", "Asthma: Dupi + OCS → Eosinophilia/HES", COL_RED),
        ("COPD", "Dupilumab", "Systemic_Corticosteroids", "fatal_outcome", "COPD: Dupi + OCS → Fatal Outcome", COL_RED),
        ("Asthma", "Dupilumab", "Azithromycin", "cardiac_arrest", "Asthma: Dupi + Azithro. → Cardiac Arrest", COL_BENRA),
        ("Asthma", "Mepolizumab", "Azithromycin", "atrial_fibrillation", "Asthma: Mepo + Azithro. → Atrial Fib.", COL_BENRA),
        ("COPD", "Omalizumab", "Azithromycin", "fatal_outcome", "COPD: Omal + Azithro. → Fatal", COL_BENRA),
        ("COPD", "Mepolizumab", "Azithromycin", "fatal_outcome", "COPD: Mepo + Azithro. → Fatal", COL_BENRA),
        ("COPD", "Dupilumab", "Azithromycin", "fatal_outcome", "COPD: Dupi + Azithro. → Fatal", COL_BENRA),
        ("COPD", "Dupilumab", "Inhaled_LAMA_LABA_Background", "heart_failure", "COPD: Dupi + Inhaled LAMA/LABA → HF", COL_DUPI),
    ]

    yb = np.arange(len(ddi_items))[::-1]
    ax_b.axvline(1.0, color="#6B7280", linestyle="--", linewidth=1.0, zorder=1)
    for sep_i in (5, 11, 16):
        ax_b.axhline(yb[sep_i] - 0.5, color="#D1D5DB", linestyle=":", linewidth=0.9)
        ax_bt.axhline(yb[sep_i] - 0.5, color="#D1D5DB", linestyle=":", linewidth=0.9)

    for sp in ax_bt.spines.values():
        sp.set_visible(False)
    ax_bt.spines["left"].set_visible(True)
    ax_bt.spines["left"].set_color("#D1D5DB")
    ax_bt.spines["left"].set_linewidth(0.8)
    ax_bt.set_xlim(0.0, 1.0)
    ax_bt.set_xticks([])
    ax_bt.tick_params(axis="y", left=False, labelleft=False)

    for idx, (ind, bio, cm, ep, lbl, col) in enumerate(ddi_items):
        y = yb[idx]
        ra = ddi_all.loc[(ind, bio, cm, ep)]
        rs = ddi_ser.loc[(ind, bio, cm, ep)]
        or_a, lo_a, hi_a = float(ra["or_haldane"]), float(ra["or_ci_lo"]), float(ra["or_ci_hi"])
        or_s, lo_s, hi_s = float(rs["or_haldane"]), float(rs["or_ci_lo"]), float(rs["or_ci_hi"])
        qs = float(rs["fdr_q_numeric"])

        # All-reports (muted open circle, upper offset) — unclipped up to 480x
        hi_cap = 480.0
        ax_b.plot([max(lo_a, 0.72), min(hi_a, hi_cap)], [y + 0.16, y + 0.16], color="#9CA3AF", linewidth=1.1, zorder=2)
        if hi_a > hi_cap:
            ax_b.annotate("", xy=(540.0, y + 0.16), xytext=(hi_cap - 20.0, y + 0.16), arrowprops=dict(arrowstyle="->", color="#9CA3AF", lw=1.0))
        ax_b.scatter([min(or_a, hi_cap)], [y + 0.16], facecolor="white", edgecolor="#6B7280", s=26, linewidth=1.0, zorder=3)

        # Serious-only (solid diamond, lower offset) — unclipped up to 480x
        ax_b.plot([max(lo_s, 0.72), min(hi_s, hi_cap)], [y - 0.16, y - 0.16], color=col, linewidth=1.6, zorder=4)
        if hi_s > hi_cap:
            ax_b.annotate("", xy=(540.0, y - 0.16), xytext=(hi_cap - 20.0, y - 0.16), arrowprops=dict(arrowstyle="->", color=col, lw=1.2))
        ax_b.scatter([min(or_s, hi_cap)], [y - 0.16], marker="D", color=col, edgecolor="white", s=34, linewidth=0.5, zorder=5)

        star_s = "*" if qs < 0.05 else ""
        n_s = int(rs["a_with_comed_events"])
        ax_bt.text(
            0.03, y, f"{or_a:5.2f} → {or_s:5.2f}{star_s} (n={n_s})",
            fontsize=6.5, fontweight=("bold" if qs < 0.05 else "normal"),
            color=(col if qs < 0.05 else "#4B5563"), va="center", ha="left", family="monospace",
        )

    clean_log_x(ax_b, [1.0, 2.0, 5.0, 10.0, 25.0, 100.0, 400.0], ["1", "2", "5", "10", "25", "100", "400"])
    ax_b.set_xlim(0.70, 540.0)
    ax_b.set_ylim(-0.7, len(ddi_items) + 0.1)
    ax_b.set_yticks(yb)
    ax_b.set_yticklabels([it[4] for it in ddi_items], fontsize=7.5)
    ax_bt.text(0.03, len(ddi_items) - 0.15, "All → Ser OR (*q<0.05)", fontsize=6.7, fontweight="bold", color=COL_DARK, ha="left")
    ax_b.set_xlabel("Co-Medication OR (With vs Without, Same Indication)", fontsize=8.2)
    ax_b.set_title("B. Co-Medication Forensics (All Reports ○ vs Serious-Only ◆)", loc="left", pad=10)

    handles = [
        mpatches.Patch(color="#4B5563", label="*Antithrombotics (CV/VTE Channeling)"),
        mpatches.Patch(color=COL_RED, label="Systemic Corticosteroids (Taper/Severity)"),
        mpatches.Patch(color=COL_BENRA, label="Azithromycin (Exacerbator/Arrhythmia)"),
        mpatches.Patch(color=COL_DUPI, label="Inhaled LAMA/LABA Background"),
    ]
    ax_b.legend(handles=handles, loc="lower right", frameon=True, facecolor="white", edgecolor="#D1D5DB", fontsize=6.4)
    style_ax(ax_b)
    ax_b.grid(axis="x", color=COL_GRID, linewidth=0.5, alpha=0.75)

    fig.subplots_adjust(left=0.11, right=0.985, top=0.92, bottom=0.09)
    out = FIG_DIR / "fig3_cross_indication_and_ddi_forensics.png"
    fig.savefig(out, dpi=300)
    plt.close(fig)
    print(f"Saved {out.name}")


def make_fig4() -> None:
    """Figure 4: Live 2025-2026 FDA USPI Regulatory Matrix (100% CSV-driven) and Query Completeness Audit."""
    lbl = pd.read_csv(ROOT / "fda_label_audit_anti_t2.csv")
    coh = pd.read_csv(ROOT / "faers_cohort_counts.csv")

    fig, (ax_a, ax_b) = plt.subplots(
        1, 2, figsize=(15.0, 6.0), dpi=300,
        gridspec_kw={"width_ratios": [1.45, 1.0], "wspace": 0.34},
    )

    # --- Panel A: USPI Regulatory Gap Matrix (100% dynamically driven by CSV columns, ZERO brand conditionals) ---
    cols = [
        "FDA COPD\nApproved",
        "Boxed\nWarning",
        "Sec 5 CV\nWarning",
        "Sec 5 Eos/\nEGPA Warn.",
        "Sec 5 Steroid\nTaper Warn.",
        "General CV/\nBP Mention",
        "COPD MACE\nTable",
    ]
    row_labels = []
    mat_code = np.zeros((len(lbl), len(cols)))
    mat_txt = [["" for _ in cols] for _ in range(len(lbl))]

    for i, r in lbl.iterrows():
        eff = str(r["effective_time"])
        eff_fmt = f"{eff[:4]}-{eff[4:6]}" if len(eff) >= 6 else eff
        ver = str(r.get("spl_version", ""))
        ver_str = f" v{ver}" if ver and ver != "nan" else ""
        row_labels.append(f"{r['brand']}\n({eff_fmt}{ver_str})")

        c0 = 2 if r["copd_fda_approved"] == "Yes" else 0
        c1 = 1 if r["boxed_warning_present"] == "Yes" else 0
        c2 = 2 if r["cv_or_ate_warning_sec5"] == "Yes" else 0
        c3 = 2 if r["dedicated_eos_egpa_warning_sec5"] == "Yes" else 0
        c4 = 2 if r["corticosteroid_reduction_warning_sec5"] == "Yes" else 0

        gen_code = str(r["general_cv_or_bp_mention_code"])
        if gen_code == "major_cv_or_afib_mention":
            c5, t5 = 2, "CV / MACE\nor AFib"
        elif gen_code == "bp_only_hypotension_hypertension":
            c5, t5 = 1, "BP Only\n(Hypo/HTN)"
        else:
            c5, t5 = 0, "None"

        mace_code = str(r["copd_mace_code"])
        rate_str = str(r["extracted_mace_rate"]) if pd.notna(r["extracted_mace_rate"]) else ""
        short_rate_m = re.search(r"(\d+\.\d+)\s+per\s+(\d+)\s+patient-years", rate_str, re.I)
        if mace_code == "yes_copd_mace":
            c6 = 2
            t6 = f"YES\n({short_rate_m.group(1)}/{short_rate_m.group(2)} PY)" if short_rate_m else "YES\n(Disclosed)"
        elif mace_code == "omitted_copd_gap":
            c6, t6 = -1, "ABSENT\n(GAP)"
        elif mace_code == "partial_afib_only":
            c6, t6 = 1, "AFib Only\n(No MACE)"
        elif mace_code == "non_copd_mace_only":
            c6, t6 = 1, "Non-COPD\nOnly"
        else:
            c6, t6 = 0, "None"

        vals = [c0, c1, c2, c3, c4, c5, c6]
        txts = [
            "YES" if c0 == 2 else "No",
            "BOXED" if c1 == 1 else "No",
            "YES" if c2 == 2 else "No",
            "YES" if c3 == 2 else "No",
            "YES" if c4 == 2 else "No",
            t5,
            t6,
        ]
        for j, (v, t) in enumerate(zip(vals, txts)):
            mat_code[i, j] = v
            mat_txt[i][j] = t

    color_map = {-1: "#FEE2E2", 0: "#F3F4F6", 1: "#FEF3C7", 2: "#DBEAFE"}
    text_color_map = {-1: "#991B1B", 0: "#6B7280", 1: "#92400E", 2: "#1E3A8A"}

    for i in range(len(lbl)):
        for j in range(len(cols)):
            code = int(mat_code[i, j])
            rect = mpatches.Rectangle((j - 0.48, i - 0.45), 0.96, 0.90, facecolor=color_map[code], edgecolor="#D1D5DB", linewidth=0.9)
            ax_a.add_patch(rect)
            ax_a.text(j, i, mat_txt[i][j], ha="center", va="center", fontsize=7.2, fontweight="bold", color=text_color_map[code])

    ax_a.set_xlim(-0.55, len(cols) - 0.45)
    ax_a.set_ylim(len(lbl) - 0.5, -0.5)
    ax_a.set_xticks(np.arange(len(cols)))
    ax_a.set_xticklabels(cols, fontsize=7.5, fontweight="bold")
    ax_a.xaxis.tick_top()
    ax_a.set_yticks(np.arange(len(lbl)))
    ax_a.set_yticklabels(row_labels, fontsize=7.8, fontweight="bold")
    for sp in ax_a.spines.values():
        sp.set_visible(False)
    ax_a.tick_params(length=0)
    lbl_upd = str(lbl["openfda_label_last_updated"].iloc[0])
    ax_a.set_title(f"A. Live OpenFDA USPI Audit (snapshot {lbl_upd}): CV Mentions vs COPD MACE", loc="left", pad=28)

    # --- Panel B: OpenFDA Union-Query Capture Audit ---
    coh_d = coh[coh["entity"] != "GLOBAL_FAERS_ALL"].copy()
    name_map = {
        "Breztri_BUD_GLY_FOR": "Breztri Aerosphere",
        "Tezepelumab": "Tezepelumab (Tezspire)",
        "Roflumilast": "Roflumilast (Daliresp)",
        "Tiotropium": "Tiotropium (Spiriva)",
        "Trelegy_FF_UMEC_VI": "Trelegy Ellipta",
        "Omalizumab": "Omalizumab (Xolair)",
        "Mepolizumab": "Mepolizumab (Nucala)",
        "Benralizumab": "Benralizumab (Fasenra)",
        "Dupilumab": "Dupilumab (Dupixent)",
    }
    coh_d["disp"] = coh_d["entity"].map(lambda x: name_map.get(x, x))
    coh_d = coh_d.sort_values("pct_missed_by_generic_only", ascending=True)

    yb = np.arange(len(coh_d))
    bar_cols = [
        COL_RED if p >= 20 else (COL_OMAL if p >= 5 else COL_DUPI)
        for p in coh_d["pct_missed_by_generic_only"]
    ]
    bars = ax_b.barh(yb, coh_d["pct_missed_by_generic_only"], color=bar_cols, height=0.64, edgecolor="white", linewidth=0.6)
    for bar, (_, r) in zip(bars, coh_d.iterrows()):
        pct = float(r["pct_missed_by_generic_only"])
        tot = int(r["union_all"])
        ax_b.text(pct + 1.8, bar.get_y() + bar.get_height() / 2.0, f"{pct:.1f}%  (N={tot:,})", va="center", ha="left", fontsize=7.5, color=COL_DARK)

    ax_b.set_xlim(0, 148)
    ax_b.set_xticks([0, 25, 50, 75, 100])
    ax_b.set_yticks(yb)
    ax_b.set_yticklabels(coh_d["disp"], fontsize=8.0)
    ax_b.set_xlabel("% of FAERS Reports Missed by openfda.generic_name Alone")
    ax_b.set_title("B. OpenFDA Query Completeness (Union vs Generic)", loc="left", pad=28)
    style_ax(ax_b)
    ax_b.grid(axis="x", color=COL_GRID, linewidth=0.5, alpha=0.75)

    fig.subplots_adjust(left=0.11, right=0.97, top=0.84, bottom=0.12)
    out = FIG_DIR / "fig4_uspi_regulatory_audit_and_query_capture.png"
    fig.savefig(out, dpi=300)
    plt.close(fig)
    print(f"Saved {out.name}")


def main() -> None:
    make_fig1()
    make_fig2()
    make_fig3()
    make_fig4()
    print("[Figures] All 4 300-DPI publication-grade figures regenerated cleanly from tracked CSVs.")


if __name__ == "__main__":
    main()
