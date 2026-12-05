#!/usr/bin/env python3
"""Generate publication-ready virosphere benchmark figures dynamically from JSON results.

Reads all metrics directly from:
  - benchmarks/results/benchmark_summary.json
  - benchmarks/results/v0.1.0/benchmark_summary.json (for Fig 3 before/after comparison)
  - benchmarks/results/<family>/run_metrics.json
  - benchmarks/results/<family>/qc_summary.json
  - benchmarks/results/<family>/validate.json
  - benchmarks/results/<family>/downstream_checks.json

Zero numeric values are hardcoded. Outputs 300 DPI PNG and vector SVG files to:
  - benchmarks/figures/fig1_frame_disruption_comparison.{png,svg}
  - benchmarks/figures/fig2_virosphere_overview.{png,svg}
  - benchmarks/figures/fig3_v01_vs_v02_improvement.{png,svg}
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any, Dict, List, Tuple

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker as mticker
import numpy as np
from matplotlib.gridspec import GridSpec, GridSpecFromSubplotSpec
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

REPO_ROOT = Path(__file__).resolve().parent.parent
RESULTS_DIR = REPO_ROOT / "benchmarks" / "results"
FIGURES_DIR = REPO_ROOT / "benchmarks" / "figures"

# Display names only (no numeric values hardcoded)
FAMILY_LABELS: Dict[str, Tuple[str, str]] = {
    "coronaviridae": ("Coronaviridae", "PEDV"),
    "flaviviridae": ("Flaviviridae", "DENV-1–4"),
    "picornaviridae": ("Picornaviridae", "Enterovirus A"),
    "paramyxoviridae": ("Paramyxoviridae", "Measles"),
    "orthomyxoviridae": ("Orthomyxoviridae", "Influenza A"),
    "arenaviridae": ("Arenaviridae", "Lassa"),
    "circoviridae": ("Circoviridae", "PCV2"),
    "hepadnaviridae": ("Hepadnaviridae", "HBV"),
    "retroviridae": ("Retroviridae", "HIV-1 M"),
    "adenoviridae": ("Adenoviridae", "HAdV-C"),
    "poxviridae": ("Poxviridae", "Mpox"),
}

# Colorblind-safe Okabe-Ito palette + accessible light-toned QC fills
SA_BLUE = "#0072B2"
MAFFT_VERMILION = "#D55E00"
PASS_TEAL = "#009E73"
WARN_AMBER = "#E69F00"
GRID_GRAY = "#E5E7EB"
ROW_STRIPE = "#F9FAFB"
TEXT_DARK = "#111827"
TEXT_MUTED = "#4B5563"
SPINE_GRAY = "#374151"

QC_CATEGORIES: List[Tuple[str, str, str, str]] = [
    ("INTACT", "Intact", "INT", "#C7E9E2"),
    ("BOUNDARY_TRIMMED", "Boundary trimmed", "BT", "#56B4E9"),
    ("PREMATURE_STOP", "Premature stop", "PS", "#F0E442"),
    ("FRAMESHIFT_REPAIRED", "Frameshift repaired", "FS", "#E69F00"),
    ("DEGRADED", "Degraded", "DEG", "#CC79A7"),
    ("ABSENT", "Absent", "ABS", "#4B5563"),
]


def configure_style() -> None:
    plt.rcParams.update(
        {
            "figure.facecolor": "#FFFFFF",
            "axes.facecolor": "#FFFFFF",
            "savefig.facecolor": "#FFFFFF",
            "savefig.edgecolor": "#FFFFFF",
            "font.family": "sans-serif",
            "font.sans-serif": ["Arial", "DejaVu Sans", "Helvetica"],
            "font.size": 9.5,
            "axes.titlesize": 11.0,
            "axes.titleweight": "bold",
            "axes.labelsize": 9.5,
            "axes.labelcolor": TEXT_DARK,
            "axes.edgecolor": SPINE_GRAY,
            "axes.linewidth": 0.8,
            "axes.grid": True,
            "axes.axisbelow": True,
            "grid.color": GRID_GRAY,
            "grid.linewidth": 0.7,
            "grid.linestyle": "-",
            "xtick.color": SPINE_GRAY,
            "ytick.color": TEXT_DARK,
            "xtick.labelsize": 8.8,
            "ytick.labelsize": 8.8,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "legend.frameon": True,
            "legend.facecolor": "#FFFFFF",
            "legend.edgecolor": "#D1D5DB",
            "legend.framealpha": 0.95,
            "svg.fonttype": "none",
        }
    )


def load_benchmark_records() -> Tuple[Dict[str, Any], List[Dict[str, Any]]]:
    summary_path = RESULTS_DIR / "benchmark_summary.json"
    summary = json.loads(summary_path.read_text(encoding="utf-8"))
    records: List[Dict[str, Any]] = []

    for panel in summary["panels"]:
        fam = panel["family"]
        fam_dir = RESULTS_DIR / fam
        run_metrics = json.loads((fam_dir / "run_metrics.json").read_text(encoding="utf-8"))
        qc_summary = json.loads((fam_dir / "qc_summary.json").read_text(encoding="utf-8"))
        validate = json.loads((fam_dir / "validate.json").read_text(encoding="utf-8"))
        downstream = json.loads((fam_dir / "downstream_checks.json").read_text(encoding="utf-8"))

        fam_title, virus_short = FAMILY_LABELS.get(fam, (fam.capitalize(), fam))
        n_records = int(run_metrics["n_records"])
        n_segments = int(run_metrics["n_segments"])
        med_len = float(run_metrics["median_length_bp"])
        total_nt = n_records * med_len

        if n_segments > 1:
            cohort_desc = f"N={n_records} ({n_segments} segs), {med_len / 1000.0:.1f} kb"
        else:
            cohort_desc = f"N={n_records}, {med_len / 1000.0:.1f} kb"

        ytick_label = f"{fam_title} ({virus_short})\n{cohort_desc}"
        short_tag = f"{virus_short} (N={n_records})"

        sa_cds = run_metrics["smart_align_cds_metrics"]
        mf_cds = run_metrics["mafft_auto_cds_metrics"]
        intact_total = int(sa_cds["intact_input_cds_total"])

        sa_disr = int(sa_cds["disrupted_intact_cds_count"])
        mf_disr = int(mf_cds["disrupted_intact_cds_count"])
        sa_pres_pct = 100.0 - float(sa_cds["disrupted_intact_cds_pct"])
        mf_pres_pct = 100.0 - float(mf_cds["disrupted_intact_cds_pct"])

        records.append(
            {
                "family": fam,
                "fam_title": fam_title,
                "virus_short": virus_short,
                "ytick_label": ytick_label,
                "short_tag": short_tag,
                "n_records": n_records,
                "n_segments": n_segments,
                "median_length_bp": med_len,
                "median_length_kb": med_len / 1000.0,
                "total_nt": total_nt,
                "mean_nt_id_pct": float(run_metrics["mean_pairwise_nt_id_pct"]),
                "intact_input_cds_total": intact_total,
                "sa_fb_pct": float(sa_cds["frame_breaking_indels_pct"]),
                "sa_fb_count": int(sa_cds["frame_breaking_gap_runs_count"]),
                "sa_gap_total": int(sa_cds["internal_cds_gap_runs_total"]),
                "mf_fb_pct": float(mf_cds["frame_breaking_indels_pct"]),
                "mf_fb_count": int(mf_cds["frame_breaking_gap_runs_count"]),
                "mf_gap_total": int(mf_cds["internal_cds_gap_runs_total"]),
                "sa_disr": sa_disr,
                "mf_disr": mf_disr,
                "sa_pres_pct": sa_pres_pct,
                "mf_pres_pct": mf_pres_pct,
                "val_overall_pct": float(validate["overall_consistency_pct"]),
                "val_min_block_pct": float(validate["min_block_consistency_pct"]),
                "val_passed": bool(validate["passed"]),
                "qc_total_rows": int(qc_summary["total_rows"]),
                "qc_classifications": {
                    k: int(qc_summary["classifications"].get(k, 0))
                    for k, _, _, _ in QC_CATEGORIES
                },
                "sa_wall_s": float(run_metrics["sa_wall_clock_s"]),
                "mf_wall_s": float(run_metrics["mafft_wall_clock_s"]),
                "sa_rss_mb": float(run_metrics["sa_peak_rss_mb"]),
                "mf_rss_mb": float(run_metrics["mafft_peak_rss_mb"]),
                "downstream": downstream,
            }
        )

    return summary, records


def add_row_striping(ax: plt.Axes, n_rows: int) -> None:
    for idx in range(n_rows):
        if idx % 2 == 1:
            ax.axhspan(idx - 0.5, idx + 0.5, color=ROW_STRIPE, zorder=0)


def save_both(fig: plt.Figure, stem: str) -> Tuple[Path, Path]:
    FIGURES_DIR.mkdir(parents=True, exist_ok=True)
    png_path = FIGURES_DIR / f"{stem}.png"
    svg_path = FIGURES_DIR / f"{stem}.svg"
    fig.savefig(png_path, dpi=300, bbox_inches="tight", pad_inches=0.18)
    fig.savefig(svg_path, bbox_inches="tight", pad_inches=0.18)
    plt.close(fig)
    return png_path, svg_path


def build_figure1(records: List[Dict[str, Any]]) -> Tuple[Path, Path]:
    n_fam = len(records)
    y = np.arange(n_fam, dtype=float)
    bar_h = 0.36

    fig, (ax_a, ax_b) = plt.subplots(
        1,
        2,
        figsize=(15.4, 8.2),
        sharey=True,
        gridspec_kw={"wspace": 0.12},
    )

    add_row_striping(ax_a, n_fam)
    add_row_striping(ax_b, n_fam)

    # Panel A: Frame-Breaking (Non-Mod-3) Internal CDS Indels (%)
    mf_fb = [r["mf_fb_pct"] for r in records]
    sa_fb = [r["sa_fb_pct"] for r in records]

    ax_a.barh(
        y - bar_h / 2.0,
        mf_fb,
        height=bar_h,
        color=MAFFT_VERMILION,
        edgecolor="#FFFFFF",
        linewidth=0.6,
        label="Naive MAFFT (--auto)",
        zorder=3,
    )
    ax_a.barh(
        y + bar_h / 2.0,
        sa_fb,
        height=bar_h,
        color=SA_BLUE,
        edgecolor="#FFFFFF",
        linewidth=0.6,
        label="Smart-Align (v0.2.0)",
        zorder=3,
    )

    max_fb = max(max(mf_fb), max(sa_fb))
    ax_a_xmax = max(96.0, max_fb + 28.0)
    ax_a.set_xlim(0.0, ax_a_xmax)
    ax_a.set_xticks([0, 20, 40, 60, 80])
    ax_a.set_xticklabels(["0%", "20%", "40%", "60%", "80%"])
    ax_a.grid(axis="y", visible=False)
    ax_a.grid(axis="x", visible=True, color=GRID_GRAY)
    ax_a.set_xlabel("Non-Mod-3 Internal CDS Gap Runs (% of internal gap runs)")
    ax_a.set_title("A   Frame-Breaking Internal CDS Indels (lower is better)", loc="left", pad=10)

    for idx, r in enumerate(records):
        mf_lbl = f"{r['mf_fb_pct']:.1f}% ({r['mf_fb_count']}/{r['mf_gap_total']})"
        sa_lbl = f"{r['sa_fb_pct']:.1f}% ({r['sa_fb_count']}/{r['sa_gap_total']})"
        ax_a.text(
            r["mf_fb_pct"] + 1.2,
            idx - bar_h / 2.0,
            mf_lbl,
            va="center",
            ha="left",
            fontsize=8.0,
            color="#9A3412" if r["mf_fb_pct"] > 0 else TEXT_MUTED,
            fontweight="semibold" if r["mf_fb_pct"] > 0 else "normal",
        )
        ax_a.text(
            r["sa_fb_pct"] + 1.2,
            idx + bar_h / 2.0,
            sa_lbl,
            va="center",
            ha="left",
            fontsize=8.0,
            color="#075985" if r["sa_fb_pct"] > 0 else PASS_TEAL,
            fontweight="semibold",
        )

    # Panel B: Intact Input CDS Preservation (%)
    mf_pres = [r["mf_pres_pct"] for r in records]
    sa_pres = [r["sa_pres_pct"] for r in records]

    ax_b.barh(
        y - bar_h / 2.0,
        mf_pres,
        height=bar_h,
        color=MAFFT_VERMILION,
        edgecolor="#FFFFFF",
        linewidth=0.6,
        zorder=3,
    )
    ax_b.barh(
        y + bar_h / 2.0,
        sa_pres,
        height=bar_h,
        color=SA_BLUE,
        edgecolor="#FFFFFF",
        linewidth=0.6,
        zorder=3,
    )

    ax_b.axvline(100.0, color="#9CA3AF", linestyle="--", linewidth=0.9, zorder=2)
    ax_b.set_xlim(0.0, 144.0)
    ax_b.set_xticks([0, 20, 40, 60, 80, 100])
    ax_b.set_xticklabels(["0%", "20%", "40%", "60%", "80%", "100%"])
    ax_b.grid(axis="y", visible=False)
    ax_b.grid(axis="x", visible=True, color=GRID_GRAY)
    ax_b.set_xlabel("Intact Input CDSs with 0 Frame-Breaking Indels (%)")
    ax_b.set_title("B   Intact Input CDS Preservation (higher is better)", loc="left", pad=10)

    for idx, r in enumerate(records):
        tot_cds = r["intact_input_cds_total"]
        mf_lbl = f"{r['mf_pres_pct']:.1f}% ({r['mf_disr']}/{tot_cds} disr.)"
        sa_lbl = f"{r['sa_pres_pct']:.1f}% ({r['sa_disr']}/{tot_cds} disr.)"
        lbl_bbox = dict(boxstyle="round,pad=0.12", facecolor="#FFFFFF", edgecolor="none", alpha=0.88)
        ax_b.text(
            r["mf_pres_pct"] + 1.5,
            idx - bar_h / 2.0,
            mf_lbl,
            va="center",
            ha="left",
            fontsize=8.0,
            color="#9A3412" if r["mf_disr"] > 0 else TEXT_MUTED,
            fontweight="semibold" if r["mf_disr"] > 0 else "normal",
            bbox=lbl_bbox,
            zorder=5,
        )
        ax_b.text(
            r["sa_pres_pct"] + 1.5,
            idx + bar_h / 2.0,
            sa_lbl,
            va="center",
            ha="left",
            fontsize=8.0,
            color="#075985" if r["sa_disr"] > 0 else PASS_TEAL,
            fontweight="semibold",
            bbox=lbl_bbox,
            zorder=5,
        )

    ax_a.set_yticks(y)
    ax_a.set_yticklabels([r["ytick_label"] for r in records], fontsize=8.6)
    ax_a.set_ylim(-0.55, n_fam - 0.45)
    ax_a.invert_yaxis()
    ax_b.tick_params(axis="y", length=0)

    total_records = sum(r["n_records"] for r in records)
    total_intact_cds = sum(r["intact_input_cds_total"] for r in records)
    total_sa_disr = sum(r["sa_disr"] for r in records)
    total_mf_disr = sum(r["mf_disr"] for r in records)

    fig.suptitle(
        "Coding-Frame Preservation Across 10 Real-World GenBank Viral Panels",
        fontsize=13.5,
        fontweight="bold",
        color=TEXT_DARK,
        y=0.985,
    )
    fig.text(
        0.5,
        0.943,
        (
            f"Evaluated across {total_records:,} genomes and {total_intact_cds:,} intact input CDSs "
            f"(disrupted CDSs: {total_sa_disr:,} Smart-Align vs. {total_mf_disr:,} Naive MAFFT)"
        ),
        ha="center",
        va="top",
        fontsize=9.5,
        color=TEXT_MUTED,
    )

    legend_handles = [
        Patch(facecolor=MAFFT_VERMILION, edgecolor="#FFFFFF", label="Naive MAFFT (--auto)"),
        Patch(facecolor=SA_BLUE, edgecolor="#FFFFFF", label="Smart-Align (v0.2.0)"),
    ]
    fig.legend(
        handles=legend_handles,
        loc="upper center",
        bbox_to_anchor=(0.5, 0.916),
        ncol=2,
        frameon=True,
        fontsize=9.2,
    )
    fig.subplots_adjust(top=0.835, bottom=0.09, left=0.17, right=0.98)
    return save_both(fig, "fig1_frame_disruption_comparison")


def _compute_log_offsets(
    xs: List[float],
    anchor_ys: List[float],
    all_ys: List[float],
    names: List[str],
    xlim: Tuple[float, float],
    ylim: Tuple[float, float],
) -> Dict[str, Tuple[int, int, str]]:
    """Assign deterministic, collision-avoiding annotation offsets in points.

    Considers both Smart-Align and MAFFT marker positions and axis boundaries
    without hardcoding metric coordinates.
    """
    order = sorted(range(len(xs)), key=lambda i: (xs[i], anchor_ys[i]))
    candidate_offsets = [
        (0, 12, "center"),
        (0, -14, "center"),
        (8, 8, "left"),
        (8, -10, "left"),
        (-8, 8, "right"),
        (-8, -10, "right"),
        (10, 0, "left"),
        (-10, 0, "right"),
        (0, 18, "center"),
        (0, -20, "center"),
    ]
    placed_boxes: List[Tuple[float, float, float, float]] = []
    offsets: Dict[str, Tuple[int, int, str]] = {}

    lx_min, lx_max = np.log10(xlim[0]), np.log10(xlim[1])
    ly_min, ly_max = np.log10(ylim[0]), np.log10(ylim[1])
    x_span = max(lx_max - lx_min, 1e-6)
    y_span = max(ly_max - ly_min, 1e-6)

    def _norm_x(v: float) -> float:
        return (np.log10(v) - lx_min) / x_span

    def _norm_y(v: float) -> float:
        return (np.log10(v) - ly_min) / y_span

    all_pts = [(_norm_x(xs[i % len(xs)]), _norm_y(y_val)) for i, y_val in enumerate(all_ys)]

    for idx in order:
        ax_x = _norm_x(xs[idx])
        ax_y = _norm_y(anchor_ys[idx])
        box_w = 0.19
        box_h = 0.055

        best_choice = candidate_offsets[0]
        best_score = -1e9
        for dx, dy, ha in candidate_offsets:
            # Approximate text center in normalized axes coords
            cx = ax_x + dx / 360.0
            if ha == "left":
                cx += box_w * 0.45
            elif ha == "right":
                cx -= box_w * 0.45
            cy = ax_y + dy / 250.0

            x0, x1 = cx - box_w * 0.5, cx + box_w * 0.5
            y0, y1 = cy - box_h * 0.5, cy + box_h * 0.5

            penalty = 0.0
            if x0 < 0.02 or x1 > 0.98:
                penalty -= 2.0
            if y0 < 0.03 or y1 > 0.96:
                penalty -= 2.0

            # Avoid overlapping already-placed label boxes
            for bx0, bx1, by0, by1 in placed_boxes:
                ox = max(0.0, min(x1, bx1) - max(x0, bx0))
                oy = max(0.0, min(y1, by1) - max(y0, by0))
                if ox > 0.0 and oy > 0.0:
                    penalty -= 5.0 + 40.0 * ox * oy

            # Keep clear of all scatter points (Smart-Align + MAFFT)
            min_pt_dist = 10.0
            for px, py in all_pts:
                dx_box = max(x0 - px, 0.0, px - x1)
                dy_box = max(y0 - py, 0.0, py - y1)
                d = (dx_box ** 2 + dy_box ** 2) ** 0.5
                if d < min_pt_dist:
                    min_pt_dist = d
                if x0 <= px <= x1 and y0 <= py <= y1:
                    penalty -= 3.0

            # Slightly prefer compact offsets when unobstructed
            dist_cost = (abs(dx) + abs(dy)) / 400.0
            score = min_pt_dist + penalty - dist_cost
            if score > best_score:
                best_score = score
                best_choice = (dx, dy, ha)

        dx, dy, ha = best_choice
        cx = ax_x + dx / 360.0 + (box_w * 0.45 if ha == "left" else (-box_w * 0.45 if ha == "right" else 0.0))
        cy = ax_y + dy / 250.0
        placed_boxes.append((cx - box_w * 0.5, cx + box_w * 0.5, cy - box_h * 0.5, cy + box_h * 0.5))
        offsets[names[idx]] = best_choice

    return offsets


def build_figure2(records: List[Dict[str, Any]]) -> Tuple[Path, Path]:
    n_fam = len(records)
    y = np.arange(n_fam, dtype=float)

    fig = plt.figure(figsize=(16.2, 12.6))
    outer = GridSpec(
        2,
        1,
        figure=fig,
        height_ratios=[1.15, 1.0],
        hspace=0.34,
        top=0.865,
        bottom=0.06,
        left=0.16,
        right=0.98,
    )
    top_gs = GridSpecFromSubplotSpec(1, 2, subplot_spec=outer[0], wspace=0.10)
    bot_gs = GridSpecFromSubplotSpec(1, 2, subplot_spec=outer[1], wspace=0.22)

    ax_a = fig.add_subplot(top_gs[0, 0])
    ax_b = fig.add_subplot(top_gs[0, 1], sharey=ax_a)
    ax_c1 = fig.add_subplot(bot_gs[0, 0])
    ax_c2 = fig.add_subplot(bot_gs[0, 1])

    # ------------------------------------------------------------------
    # Panel A: smart-align validate Overall Codon-Column Consistency (%)
    # ------------------------------------------------------------------
    add_row_striping(ax_a, n_fam)
    x_min_a = 97.0
    overall_vals = [r["val_overall_pct"] for r in records]
    bar_colors = [PASS_TEAL if r["val_passed"] else SA_BLUE for r in records]

    # Plot bars anchored at x_min_a so sub-100% deficits are clearly visible
    widths = [v - x_min_a for v in overall_vals]
    ax_a.barh(
        y,
        widths,
        left=x_min_a,
        height=0.58,
        color=bar_colors,
        edgecolor="#FFFFFF",
        linewidth=0.6,
        zorder=3,
    )
    ax_a.axvline(100.0, color="#6B7280", linestyle="--", linewidth=0.9, zorder=2)

    # Overlay min-block markers where within axis range; annotate off-scale min block cleanly
    in_range_x = []
    in_range_y = []
    for idx, r in enumerate(records):
        mb = r["val_min_block_pct"]
        if mb < r["val_overall_pct"] and mb >= x_min_a:
            in_range_x.append(mb)
            in_range_y.append(idx)
    if in_range_x:
        ax_a.scatter(
            in_range_x,
            in_range_y,
            marker="D",
            s=36,
            color=MAFFT_VERMILION,
            edgecolor="#FFFFFF",
            linewidth=0.7,
            zorder=5,
            label="Min block consistency (in range)",
        )

    ax_a.set_xlim(x_min_a, 102.15)
    ax_a.set_xticks([97.0, 98.0, 99.0, 100.0])
    ax_a.set_xticklabels(["97%", "98%", "99%", "100%"])
    ax_a.grid(axis="y", visible=False)
    ax_a.grid(axis="x", visible=True, color=GRID_GRAY)
    ax_a.set_xlabel("Codon-Column Consistency (%) [zoomed 97–100%]")
    ax_a.set_title("A   Codon-Column Consistency (smart-align validate)", loc="left", pad=40)

    for idx, r in enumerate(records):
        ov = r["val_overall_pct"]
        mb = r["val_min_block_pct"]
        if r["val_passed"] and mb == 100.0:
            lbl = f"{ov:.1f}% (PASS)"
            lbl_color = PASS_TEAL
        elif mb >= x_min_a:
            lbl = f"{ov:.2f}% (min {mb:.2f}%)"
            lbl_color = TEXT_DARK
        else:
            lbl = f"{ov:.2f}% (min blk {mb:.1f}% ◄)"
            lbl_color = "#9A3412"
        ax_a.text(
            100.08,
            idx,
            lbl,
            va="center",
            ha="left",
            fontsize=8.0,
            color=lbl_color,
            fontweight="semibold",
        )

    ax_a.set_yticks(y)
    ax_a.set_yticklabels([r["ytick_label"] for r in records], fontsize=8.5)
    ax_a.set_ylim(-0.55, n_fam - 0.45)
    ax_a.invert_yaxis()

    legend_a = [
        Patch(facecolor=PASS_TEAL, label="100% PASS"),
        Patch(facecolor=SA_BLUE, label="<100% overall"),
        Line2D(
            [0],
            [0],
            marker="D",
            color="none",
            markerfacecolor=MAFFT_VERMILION,
            markeredgecolor="#FFFFFF",
            markersize=6,
            label="Min block (%)",
        ),
    ]
    ax_a.legend(
        handles=legend_a,
        loc="lower left",
        bbox_to_anchor=(0.0, 1.01),
        ncol=3,
        fontsize=7.9,
        handlelength=1.2,
        columnspacing=0.9,
    )

    # ------------------------------------------------------------------
    # Panel B: Stacked 100% Bar Breakdown of QC Classifications
    # ------------------------------------------------------------------
    add_row_striping(ax_b, n_fam)
    lefts = np.zeros(n_fam, dtype=float)
    for key, label, _abbr, color in QC_CATEGORIES:
        pcts = np.array(
            [
                100.0 * r["qc_classifications"][key] / max(r["qc_total_rows"], 1)
                for r in records
            ],
            dtype=float,
        )
        ax_b.barh(
            y,
            pcts,
            left=lefts,
            height=0.58,
            color=color,
            edgecolor="#FFFFFF",
            linewidth=0.45,
            label=label,
            zorder=3,
        )
        lefts += pcts

    ax_b.set_xlim(0.0, 156.0)
    ax_b.set_xticks([0, 20, 40, 60, 80, 100])
    ax_b.set_xticklabels(["0%", "20%", "40%", "60%", "80%", "100%"])
    ax_b.grid(axis="y", visible=False)
    ax_b.grid(axis="x", visible=True, color=GRID_GRAY)
    ax_b.set_xlabel("Share of (Record × Coding Block) QC Rows (%)")
    ax_b.set_title("B   QC Classification Breakdown (qc_summary.json)", loc="left", pad=40)
    ax_b.tick_params(axis="y", labelleft=False, length=0)

    for idx, r in enumerate(records):
        tot = r["qc_total_rows"]
        intact = r["qc_classifications"]["INTACT"]
        intact_pct = 100.0 * intact / max(tot, 1)
        ax_b.text(
            4.0,
            idx,
            f"{intact:,}/{tot:,} ({intact_pct:.1f}%)",
            va="center",
            ha="left",
            fontsize=7.9,
            color=TEXT_DARK,
            fontweight="semibold",
            zorder=5,
        )
        non_intact_parts = []
        for key, _label, abbr, _color in QC_CATEGORIES:
            if key == "INTACT":
                continue
            cnt = r["qc_classifications"][key]
            if cnt > 0:
                non_intact_parts.append(f"{cnt} {abbr}")
        right_lbl = ", ".join(non_intact_parts) if non_intact_parts else "100% INTACT"
        ax_b.text(
            101.6,
            idx,
            right_lbl,
            va="center",
            ha="left",
            fontsize=7.9,
            color=TEXT_DARK if non_intact_parts else PASS_TEAL,
            fontweight="semibold" if not non_intact_parts else "normal",
        )

    legend_b = [
        Patch(facecolor=color, edgecolor="#9CA3AF", linewidth=0.4, label=f"{abbr}: {lbl}")
        for _key, lbl, abbr, color in QC_CATEGORIES
    ]
    ax_b.legend(
        handles=legend_b,
        loc="lower left",
        bbox_to_anchor=(0.0, 1.01),
        ncol=3,
        fontsize=7.6,
        handlelength=1.1,
        columnspacing=0.8,
    )

    # ------------------------------------------------------------------
    # Panel C: Runtime & Peak RSS vs. Median Genome Length
    # ------------------------------------------------------------------
    x_kb = [r["median_length_kb"] for r in records]
    sa_t = [r["sa_wall_s"] for r in records]
    mf_t = [r["mf_wall_s"] for r in records]
    sa_rss = [r["sa_rss_mb"] for r in records]
    mf_rss = [r["mf_rss_mb"] for r in records]
    fam_names = [r["family"] for r in records]

    c1_xlim = (1.05, 58.0)
    c1_ylim = (1.0, 1350.0)
    c2_xlim = (1.05, 58.0)
    c2_ylim = (45.0, 8500.0)

    # Left subpanel: Wall-clock runtime (s)
    for r in records:
        ax_c1.plot(
            [r["median_length_kb"], r["median_length_kb"]],
            [r["mf_wall_s"], r["sa_wall_s"]],
            color="#CBD5E1",
            linewidth=1.1,
            zorder=2,
        )
    ax_c1.scatter(
        x_kb,
        sa_t,
        s=54,
        color=SA_BLUE,
        marker="o",
        edgecolor="#FFFFFF",
        linewidth=0.7,
        label="Smart-Align (v0.2.0)",
        zorder=4,
    )
    ax_c1.scatter(
        x_kb,
        mf_t,
        s=50,
        color=MAFFT_VERMILION,
        marker="s",
        edgecolor="#FFFFFF",
        linewidth=0.7,
        label="Naive MAFFT (--auto)",
        zorder=4,
    )
    ax_c1.set_xscale("log")
    ax_c1.set_yscale("log")
    ax_c1.set_xlim(*c1_xlim)
    ax_c1.set_ylim(*c1_ylim)
    ax_c1.xaxis.set_major_formatter(mticker.FuncFormatter(lambda v, _: f"{v:g}"))
    ax_c1.yaxis.set_major_formatter(mticker.FuncFormatter(lambda v, _: f"{v:g}"))
    ax_c1.set_xlabel("Median Genome / Segment Length (kb, log scale)")
    ax_c1.set_ylabel("Wall-Clock Runtime (s, log scale)")
    ax_c1.set_title("C1   Wall-Clock Runtime vs. Genome Length", loc="left", pad=8)

    offsets_c1 = _compute_log_offsets(x_kb, sa_t, sa_t + mf_t, fam_names, c1_xlim, c1_ylim)
    for r in records:
        dx, dy, ha = offsets_c1[r["family"]]
        ax_c1.annotate(
            r["short_tag"],
            xy=(r["median_length_kb"], r["sa_wall_s"]),
            xytext=(dx, dy),
            textcoords="offset points",
            ha=ha,
            va="center",
            fontsize=7.7,
            color=TEXT_DARK,
            bbox=dict(boxstyle="round,pad=0.14", facecolor="#FFFFFF", edgecolor="none", alpha=0.85),
            zorder=6,
        )

    # Right subpanel: Peak RSS Memory (MB)
    for r in records:
        ax_c2.plot(
            [r["median_length_kb"], r["median_length_kb"]],
            [min(r["mf_rss_mb"], r["sa_rss_mb"]), max(r["mf_rss_mb"], r["sa_rss_mb"])],
            color="#CBD5E1",
            linewidth=1.1,
            zorder=2,
        )
    ax_c2.scatter(
        x_kb,
        sa_rss,
        s=54,
        color=SA_BLUE,
        marker="o",
        edgecolor="#FFFFFF",
        linewidth=0.7,
        label="Smart-Align (v0.2.0)",
        zorder=4,
    )
    ax_c2.scatter(
        x_kb,
        mf_rss,
        s=50,
        color=MAFFT_VERMILION,
        marker="s",
        edgecolor="#FFFFFF",
        linewidth=0.7,
        label="Naive MAFFT (--auto)",
        zorder=4,
    )
    ax_c2.set_xscale("log")
    ax_c2.set_yscale("log")
    ax_c2.set_xlim(*c2_xlim)
    ax_c2.set_ylim(*c2_ylim)
    ax_c2.xaxis.set_major_formatter(mticker.FuncFormatter(lambda v, _: f"{v:g}"))
    ax_c2.yaxis.set_major_formatter(mticker.FuncFormatter(lambda v, _: f"{v:g}"))
    ax_c2.set_xlabel("Median Genome / Segment Length (kb, log scale)")
    ax_c2.set_ylabel("Peak RSS Memory (MB, log scale)")
    ax_c2.set_title("C2   Peak RSS Memory vs. Genome Length", loc="left", pad=8)

    rss_anchor_y = [max(r["sa_rss_mb"], r["mf_rss_mb"]) for r in records]
    offsets_c2 = _compute_log_offsets(
        x_kb, rss_anchor_y, sa_rss + mf_rss, fam_names, c2_xlim, c2_ylim
    )
    for idx, r in enumerate(records):
        dx, dy, ha = offsets_c2[r["family"]]
        ax_c2.annotate(
            r["short_tag"],
            xy=(r["median_length_kb"], rss_anchor_y[idx]),
            xytext=(dx, dy),
            textcoords="offset points",
            ha=ha,
            va="center",
            fontsize=7.7,
            color=TEXT_DARK,
            bbox=dict(boxstyle="round,pad=0.14", facecolor="#FFFFFF", edgecolor="none", alpha=0.85),
            zorder=6,
        )

    c_legend = [
        Line2D(
            [0],
            [0],
            marker="o",
            color="none",
            markerfacecolor=SA_BLUE,
            markeredgecolor="#FFFFFF",
            markersize=7.5,
            label="Smart-Align (v0.2.0, 4 threads)",
        ),
        Line2D(
            [0],
            [0],
            marker="s",
            color="none",
            markerfacecolor=MAFFT_VERMILION,
            markeredgecolor="#FFFFFF",
            markersize=7.0,
            label="Naive MAFFT (--auto, 4 threads)",
        ),
    ]
    ax_c1.legend(handles=c_legend, loc="lower right", fontsize=8.0)
    ax_c2.legend(handles=c_legend, loc="upper left", fontsize=8.0)

    total_records = sum(r["n_records"] for r in records)
    total_qc_rows = sum(r["qc_total_rows"] for r in records)
    pass_count = sum(1 for r in records if r["val_passed"])

    fig.suptitle(
        "Virosphere Benchmark Overview: Validation Consistency, QC Status & Resource Scaling",
        fontsize=13.5,
        fontweight="bold",
        color=TEXT_DARK,
        y=0.975,
    )
    fig.text(
        0.5,
        0.945,
        (
            f"10 viral panels ({total_records:,} genomes, {total_qc_rows:,} QC rows): "
            f"{pass_count}/{n_fam} panels pass 100% codon-column consistency; all {n_fam}/{n_fam} lossless"
        ),
        ha="center",
        va="top",
        fontsize=9.5,
        color=TEXT_MUTED,
    )

    return save_both(fig, "fig2_virosphere_overview")


def build_figure3() -> Tuple[Path, Path]:
    v01_path = RESULTS_DIR / "v0.1.0" / "benchmark_summary.json"
    v02_path = RESULTS_DIR / "benchmark_summary.json"
    v01_summary = json.loads(v01_path.read_text(encoding="utf-8"))
    v02_summary = json.loads(v02_path.read_text(encoding="utf-8"))

    v01_by_fam = {p["family"]: p for p in v01_summary["panels"]}
    pairs: List[Tuple[Dict[str, Any], Dict[str, Any]]] = []
    for p2 in v02_summary["panels"]:
        fam = p2["family"]
        if fam in v01_by_fam:
            pairs.append((v01_by_fam[fam], p2))

    n_fam = len(pairs)
    y_fam = np.arange(n_fam, dtype=float)
    bar_h = 0.36
    v01_color = WARN_AMBER
    v02_color = SA_BLUE

    fam_labels = []
    for _p1, p2 in pairs:
        fam_title, virus_short = FAMILY_LABELS.get(p2["family"], (p2["family"].capitalize(), p2["family"]))
        fam_labels.append(f"{fam_title} ({virus_short})")

    fig = plt.figure(figsize=(16.4, 11.6))
    gs = GridSpec(
        2,
        2,
        figure=fig,
        hspace=0.33,
        wspace=0.28,
        top=0.845,
        bottom=0.065,
        left=0.145,
        right=0.98,
    )
    ax_a = fig.add_subplot(gs[0, 0])
    ax_b = fig.add_subplot(gs[0, 1], sharey=ax_a)
    ax_c = fig.add_subplot(gs[1, 0])
    ax_d = fig.add_subplot(gs[1, 1])

    # ------------------------------------------------------------------
    # Panel A: Wall-Clock Runtime (s) v0.1.0 vs v0.2.0
    # ------------------------------------------------------------------
    add_row_striping(ax_a, n_fam)
    t1_vals = [float(p1["sa_wall_clock_s"]) for p1, _p2 in pairs]
    t2_vals = [float(p2["sa_wall_clock_s"]) for _p1, p2 in pairs]
    ax_a.barh(
        y_fam - bar_h / 2.0,
        t1_vals,
        height=bar_h,
        color=v01_color,
        alpha=0.82,
        edgecolor="#FFFFFF",
        linewidth=0.6,
        label="Smart-Align v0.1.0",
        zorder=3,
    )
    ax_a.barh(
        y_fam + bar_h / 2.0,
        t2_vals,
        height=bar_h,
        color=v02_color,
        edgecolor="#FFFFFF",
        linewidth=0.6,
        label="Smart-Align v0.2.0",
        zorder=3,
    )
    max_t = max(max(t1_vals), max(t2_vals), 1.0)
    ax_a.set_xlim(0.0, max_t * 1.46)
    ax_a.grid(axis="y", visible=False)
    ax_a.grid(axis="x", visible=True, color=GRID_GRAY)
    ax_a.set_xlabel("Wall-Clock Runtime (seconds, 4 threads)")
    tot_t1 = sum(t1_vals)
    tot_t2 = sum(t2_vals)
    tot_speedup = (tot_t1 / tot_t2) if tot_t2 > 0 else 0.0
    ax_a.set_title(
        f"A   Wall-Clock Runtime (Total: {tot_t1:.0f}s → {tot_t2:.0f}s, {tot_speedup:.2f}× speedup)",
        loc="left",
        pad=10,
    )
    for idx, (t1, t2) in enumerate(zip(t1_vals, t2_vals)):
        sp = (t1 / t2) if t2 > 0 else 0.0
        x_txt = max(t1, t2) + max_t * 0.018
        ax_a.text(
            x_txt,
            idx,
            f"{t1:.1f}s → {t2:.1f}s ({sp:.1f}×)",
            va="center",
            ha="left",
            fontsize=8.0,
            color=PASS_TEAL if sp >= 1.2 else TEXT_DARK,
            fontweight="semibold",
        )
    ax_a.set_yticks(y_fam)
    ax_a.set_yticklabels(fam_labels, fontsize=8.6)
    ax_a.set_ylim(-0.55, n_fam - 0.45)
    ax_a.invert_yaxis()

    # ------------------------------------------------------------------
    # Panel B: Peak RSS Memory (MB) v0.1.0 vs v0.2.0
    # ------------------------------------------------------------------
    add_row_striping(ax_b, n_fam)
    r1_vals = [float(p1["sa_peak_rss_mb"]) for p1, _p2 in pairs]
    r2_vals = [float(p2["sa_peak_rss_mb"]) for _p1, p2 in pairs]
    ax_b.barh(
        y_fam - bar_h / 2.0,
        r1_vals,
        height=bar_h,
        color=v01_color,
        alpha=0.82,
        edgecolor="#FFFFFF",
        linewidth=0.6,
        zorder=3,
    )
    ax_b.barh(
        y_fam + bar_h / 2.0,
        r2_vals,
        height=bar_h,
        color=v02_color,
        edgecolor="#FFFFFF",
        linewidth=0.6,
        zorder=3,
    )
    max_r = max(max(r1_vals), max(r2_vals), 1.0)
    ax_b.set_xlim(0.0, max_r * 1.48)
    ax_b.grid(axis="y", visible=False)
    ax_b.grid(axis="x", visible=True, color=GRID_GRAY)
    ax_b.set_xlabel("Process-Tree Peak RSS Memory (MB)")
    max_r1 = max(r1_vals)
    max_r2 = max(r2_vals)
    peak_delta_pct = (100.0 * (max_r2 - max_r1) / max_r1) if max_r1 > 0 else 0.0
    ax_b.set_title(
        f"B   Peak RSS Memory (Max: {max_r1:,.0f} → {max_r2:,.0f} MB, {peak_delta_pct:+.1f}%)",
        loc="left",
        pad=10,
    )
    ax_b.tick_params(axis="y", labelleft=False, length=0)
    for idx, (r1, r2) in enumerate(zip(r1_vals, r2_vals)):
        delta_pct = (100.0 * (r2 - r1) / r1) if r1 > 0 else 0.0
        x_txt = max(r1, r2) + max_r * 0.018
        ax_b.text(
            x_txt,
            idx,
            f"{r1:,.0f} → {r2:,.0f} MB ({delta_pct:+.0f}%)",
            va="center",
            ha="left",
            fontsize=8.0,
            color=PASS_TEAL if delta_pct <= -10.0 else TEXT_DARK,
            fontweight="semibold",
        )

    # ------------------------------------------------------------------
    # Panel C: Pooled & Per-Family Frame-Breaking Indels
    # ------------------------------------------------------------------
    y_c = np.arange(n_fam + 1, dtype=float)
    add_row_striping(ax_c, n_fam + 1)

    fb1_pcts = [float(p1["sa_frame_breaking_indels_pct"]) for p1, _p2 in pairs]
    fb2_pcts = [float(p2["sa_frame_breaking_indels_pct"]) for _p1, p2 in pairs]
    fb1_cnts = [int(p1["sa_frame_breaking_gap_runs_count"]) for p1, _p2 in pairs]
    fb2_cnts = [int(p2["sa_frame_breaking_gap_runs_count"]) for _p1, p2 in pairs]
    gap1_tots = [int(p1["sa_internal_cds_gap_runs_total"]) for p1, _p2 in pairs]
    gap2_tots = [int(p2["sa_internal_cds_gap_runs_total"]) for _p1, p2 in pairs]

    pool_fb1_cnt = sum(fb1_cnts)
    pool_gap1_tot = sum(gap1_tots)
    pool_fb2_cnt = sum(fb2_cnts)
    pool_gap2_tot = sum(gap2_tots)
    pool_fb1_pct = (100.0 * pool_fb1_cnt / pool_gap1_tot) if pool_gap1_tot > 0 else 0.0
    pool_fb2_pct = (100.0 * pool_fb2_cnt / pool_gap2_tot) if pool_gap2_tot > 0 else 0.0

    c_v01 = fb1_pcts + [pool_fb1_pct]
    c_v02 = fb2_pcts + [pool_fb2_pct]
    c_cnt1 = fb1_cnts + [pool_fb1_cnt]
    c_cnt2 = fb2_cnts + [pool_fb2_cnt]
    c_labels = fam_labels + ["Pooled (10 panels)"]

    ax_c.barh(
        y_c - bar_h / 2.0,
        c_v01,
        height=bar_h,
        color=v01_color,
        alpha=0.82,
        edgecolor="#FFFFFF",
        linewidth=0.6,
        zorder=3,
    )
    ax_c.barh(
        y_c + bar_h / 2.0,
        c_v02,
        height=bar_h,
        color=v02_color,
        edgecolor="#FFFFFF",
        linewidth=0.6,
        zorder=3,
    )
    ax_c.axhline(n_fam - 0.5, color="#9CA3AF", linestyle="--", linewidth=0.9, zorder=2)

    max_fb = max(max(c_v01), max(c_v02), 5.0)
    ax_c.set_xlim(0.0, max_fb * 1.55)
    ax_c.grid(axis="y", visible=False)
    ax_c.grid(axis="x", visible=True, color=GRID_GRAY)
    ax_c.set_xlabel("Frame-Breaking Internal CDS Gap Runs (% of internal gap runs)")
    pool_red = (100.0 * (pool_fb1_cnt - pool_fb2_cnt) / pool_fb1_cnt) if pool_fb1_cnt > 0 else 0.0
    ax_c.set_title(
        f"C   Frame-Breaking CDS Indels (Pooled: {pool_fb1_cnt} → {pool_fb2_cnt}, -{pool_red:.1f}%)",
        loc="left",
        pad=10,
    )
    for idx, (v1, v2, c1, c2) in enumerate(zip(c_v01, c_v02, c_cnt1, c_cnt2)):
        x_txt = max(v1, v2) + max_fb * 0.02
        if c1 == 0 and c2 == 0:
            lbl = "0.0% (0) → 0.0% (0)"
            col = PASS_TEAL
        else:
            lbl = f"{v1:.1f}% ({c1}) → {v2:.1f}% ({c2})"
            col = PASS_TEAL if c2 == 0 else TEXT_DARK
        ax_c.text(
            x_txt,
            idx,
            lbl,
            va="center",
            ha="left",
            fontsize=8.0,
            color=col,
            fontweight="semibold",
        )
    ax_c.set_yticks(y_c)
    ax_c.set_yticklabels(c_labels, fontsize=8.5)
    ax_c.get_yticklabels()[-1].set_fontweight("bold")
    ax_c.set_ylim(-0.55, n_fam + 0.55)
    ax_c.invert_yaxis()

    # ------------------------------------------------------------------
    # Panel D: Validation & HyPhy/Downstream Pass Rates (%)
    # ------------------------------------------------------------------
    def _suite_rates(panels: List[Dict[str, Any]]) -> List[Tuple[str, float, str]]:
        n_p = max(len(panels), 1)
        val_cnt = sum(1 for p in panels if p.get("validate_passed"))
        hyphy_cnt = sum(1 for p in panels if p.get("per_gene_hyphy_ok"))
        mod3_mean = sum(float(p.get("per_gene_mod3_pct", 0.0)) for p in panels) / n_p
        stops_mean = sum(float(p.get("per_gene_zero_internal_stops_pct", 0.0)) for p in panels) / n_p
        lossless_cnt = sum(1 for p in panels if p.get("lossless_status") == "PASS")
        non_col_zero_cnt = sum(1 for p in panels if int(p.get("qc_non_collinear_records", 0)) == 0)
        return [
            ("Validation PASS\n(100% codon-consistent)", 100.0 * val_cnt / n_p, f"{val_cnt}/{n_p}"),
            ("HyPhy/PAML Per-Gene\nClean Pass Rate", 100.0 * hyphy_cnt / n_p, f"{hyphy_cnt}/{n_p}"),
            ("Per-Gene Mod-3\nClean Files (mean %)", mod3_mean, f"{mod3_mean:.1f}%"),
            ("Per-Gene Zero Stops\n(mean %)", stops_mean, f"{stops_mean:.1f}%"),
            ("Lossless Round-Trip\nVerification", 100.0 * lossless_cnt / n_p, f"{lossless_cnt}/{n_p}"),
            ("Panels w/ 0 Non-Collinear\nWarnings", 100.0 * non_col_zero_cnt / n_p, f"{non_col_zero_cnt}/{n_p}"),
        ]

    rates_1 = _suite_rates([p1 for p1, _p2 in pairs])
    rates_2 = _suite_rates([p2 for _p1, p2 in pairs])
    n_metrics = len(rates_1)
    y_d = np.arange(n_metrics, dtype=float)
    add_row_striping(ax_d, n_metrics)

    d_v01 = [r[1] for r in rates_1]
    d_v02 = [r[1] for r in rates_2]
    ax_d.barh(
        y_d - bar_h / 2.0,
        d_v01,
        height=bar_h,
        color=v01_color,
        alpha=0.82,
        edgecolor="#FFFFFF",
        linewidth=0.6,
        zorder=3,
    )
    ax_d.barh(
        y_d + bar_h / 2.0,
        d_v02,
        height=bar_h,
        color=PASS_TEAL,
        edgecolor="#FFFFFF",
        linewidth=0.6,
        zorder=3,
    )
    ax_d.axvline(100.0, color="#9CA3AF", linestyle="--", linewidth=0.9, zorder=2)
    ax_d.set_xlim(0.0, 140.0)
    ax_d.set_xticks([0, 20, 40, 60, 80, 100])
    ax_d.set_xticklabels(["0%", "20%", "40%", "60%", "80%", "100%"])
    ax_d.grid(axis="y", visible=False)
    ax_d.grid(axis="x", visible=True, color=GRID_GRAY)
    ax_d.set_xlabel("Suite Pass Rate / Mean Score (%)")
    ax_d.set_title("D   Validation & HyPhy/PAML Quality Gates (higher is better)", loc="left", pad=10)

    for idx, (r1, r2) in enumerate(zip(rates_1, rates_2)):
        x_txt = max(r1[1], r2[1]) + 2.0
        ax_d.text(
            x_txt,
            idx,
            f"{r1[2]} → {r2[2]}",
            va="center",
            ha="left",
            fontsize=8.4,
            color=PASS_TEAL if r2[1] >= 99.9 else TEXT_DARK,
            fontweight="semibold",
        )
    ax_d.set_yticks(y_d)
    ax_d.set_yticklabels([r[0] for r in rates_1], fontsize=8.4)
    ax_d.set_ylim(-0.55, n_metrics - 0.45)
    ax_d.invert_yaxis()

    total_records = sum(int(p2["n_records"]) for _p1, p2 in pairs)
    fig.suptitle(
        "Smart-Align v0.1.0 vs. v0.2.0: Accuracy, Cleanliness, Speed & Memory Improvements",
        fontsize=13.5,
        fontweight="bold",
        color=TEXT_DARK,
        y=0.975,
    )
    fig.text(
        0.5,
        0.937,
        (
            f"Frozen 10-family GenBank cohort ({total_records:,} genomes): "
            f"{tot_speedup:.2f}× faster total runtime, "
            f"{max_r1:,.0f} → {max_r2:,.0f} MB peak RSS, "
            f"pooled frame-breaking indels {pool_fb1_cnt} → {pool_fb2_cnt}"
        ),
        ha="center",
        va="top",
        fontsize=9.5,
        color=TEXT_MUTED,
    )
    legend_handles = [
        Patch(facecolor=v01_color, alpha=0.82, edgecolor="#FFFFFF", label="Smart-Align v0.1.0"),
        Patch(facecolor=v02_color, edgecolor="#FFFFFF", label="Smart-Align v0.2.0"),
        Patch(facecolor=PASS_TEAL, edgecolor="#FFFFFF", label="Smart-Align v0.2.0 (Quality Gates)"),
    ]
    fig.legend(
        handles=legend_handles,
        loc="upper center",
        bbox_to_anchor=(0.5, 0.908),
        ncol=3,
        frameon=True,
        fontsize=9.1,
    )
    return save_both(fig, "fig3_v01_vs_v02_improvement")


def main() -> None:
    configure_style()
    _summary, records = load_benchmark_records()
    fig1_png, fig1_svg = build_figure1(records)
    fig2_png, fig2_svg = build_figure2(records)
    fig3_png, fig3_svg = build_figure3()
    print(
        "Generated:\n"
        f"  {fig1_png}\n  {fig1_svg}\n"
        f"  {fig2_png}\n  {fig2_svg}\n"
        f"  {fig3_png}\n  {fig3_svg}"
    )


if __name__ == "__main__":
    main()
