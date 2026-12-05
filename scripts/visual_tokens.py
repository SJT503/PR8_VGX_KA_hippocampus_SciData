#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Shared Flagship Visual Tokens, Typography, Local Quadrant Labeler,
0.0 px TightBBox Overlap Gate, and Non-Overwrite Submission Sync
for PR8_VGX_seizure_SciData (Scientific Data).
"""
import json
import os
import pathlib
import shutil
import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np

PALETTE_80_20 = {
    "Vehicle": "#64748B",      # Slate-500 (uninfected KA seizure baseline)
    "PR8": "#0072B2",          # Okabe-Ito Deep Blue (PR8 + KA)
    "PR8_Sham": "#009E73",     # Okabe-Ito Bluish Green (Sham surgery + PR8 + KA)
    "PR8_VGX": "#D55E00",      # Okabe-Ito Vermilion (Right VGX + PR8 + KA)
    "accent_purple": "#CC79A7",
    "accent_amber": "#E69F00",
    "accent_sky": "#56B4E9",
    "neutral_dark": "#1E293B",
    "neutral_mid": "#64748B",
    "neutral_light": "#CBD5E1",
    "neutral_fill": "#F1F5F9",
}

GROUP_DISPLAY = {
    "Vehicle": "Vehicle",
    "PR8": "PR8",
    "PR8_Sham": "PR8 + Sham",
    "PR8_VGX": "PR8 + VGX",
}

SAMPLE_DISPLAY = {
    "Vehicle_1": "Vehicle-1",
    "Vehicle_2": "Vehicle-2",
    "Vehicle_3": "Vehicle-3",
    "PR8_1": "PR8-1",
    "PR8_2": "PR8-2",
    "PR8_3": "PR8-3",
    "PR8_Sham_1": "PR8+Sham-1",
    "PR8_Sham_2": "PR8+Sham-2",
    "PR8_Sham_3": "PR8+Sham-3",
    "PR8_VGX_1": "PR8+VGX-1",
    "PR8_VGX_2": "PR8+VGX-2",
    "PR8_VGX_3": "PR8+VGX-3",
}


def apply_journal_style(state_json_path: str = "manuscript/MANUSCRIPT_STATE.json") -> dict:
    cfg = {
        "single_mm": 89.0,
        "double_mm": 183.0,
        "panel_pt": 10.0,
        "axis_pt": 8.0,
        "tick_pt": 7.0,
        "panel_case": "lower",
    }
    p = pathlib.Path(state_json_path)
    if p.exists():
        data = json.loads(p.read_text(encoding="utf-8"))
        jsc = data.get("journal_style_contract", {})
        fw = jsc.get("figure_widths_mm", {})
        fs = jsc.get("font_sizes_pt", {})
        cfg["single_mm"] = float(fw.get("single", cfg["single_mm"]))
        cfg["double_mm"] = float(fw.get("double", cfg["double_mm"]))
        cfg["panel_pt"] = float(fs.get("panel", cfg["panel_pt"]))
        cfg["axis_pt"] = float(fs.get("axis", cfg["axis_pt"]))
        cfg["tick_pt"] = float(fs.get("tick", cfg["tick_pt"]))
        jname = str(data.get("target_journal", "")).lower()
        cfg["panel_case"] = "lower" if ("nature" in jname or "scientific data" in jname) else "upper"

    plt.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
            "font.size": cfg["axis_pt"],
            "axes.titlesize": cfg["axis_pt"] + 0.5,
            "axes.titlepad": 8.0,
            "axes.titleweight": "bold",
            "axes.labelsize": cfg["axis_pt"],
            "xtick.labelsize": cfg["tick_pt"],
            "ytick.labelsize": cfg["tick_pt"],
            "legend.fontsize": cfg["tick_pt"],
            "legend.frameon": False,
            "axes.linewidth": 0.65,
            "axes.edgecolor": PALETTE_80_20["neutral_dark"],
            "axes.spines.top": False,
            "axes.spines.right": False,
            "xtick.direction": "out",
            "ytick.direction": "out",
            "xtick.major.size": 2.8,
            "ytick.major.size": 2.8,
            "xtick.major.width": 0.65,
            "ytick.major.width": 0.65,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "savefig.dpi": 600,
            "figure.facecolor": "white",
            "axes.facecolor": "white",
        }
    )
    return cfg


def mm_to_in(mm: float) -> float:
    return mm / 25.4


def panel_tag(ax, letter: str, cfg: dict, x: float = -0.13, y: float = 1.13) -> None:
    lbl = letter.lower() if cfg.get("panel_case") == "lower" else letter.upper()
    ax.text(
        x,
        y,
        lbl,
        transform=ax.transAxes,
        fontsize=cfg["panel_pt"],
        fontweight="bold",
        va="top",
        ha="left" if x >= -0.05 else "right",
        color="#0F172A",
    )


def annotate_quadrant_local_repel(
    ax,
    items: list,
    x_span: float,
    y_span: float,
    min_dy_frac: float = 0.072,
    dx_frac: float = 0.048,
    fontsize: float = 6.3,
) -> None:
    """Local quadrant label placement with zero cross-origin comb lines."""
    if not items:
        return
    min_dy = min_dy_frac * max(y_span, 1e-6)
    ylo, yhi = ax.get_ylim()
    xlo, xhi = ax.get_xlim()
    pad_y = 0.055 * (yhi - ylo)
    pad_x = 0.03 * (xhi - xlo)

    for side_sign, side_pts in [
        (-1.0, [it for it in items if it[0] < 0.0]),
        (+1.0, [it for it in items if it[0] >= 0.0]),
    ]:
        if not side_pts:
            continue
        pts_sorted = sorted(side_pts, key=lambda t: t[1])
        ys = np.array([t[1] for t in pts_sorted], dtype=float)
        for _ in range(8):
            for i in range(1, len(ys)):
                if ys[i] - ys[i - 1] < min_dy:
                    mid = 0.5 * (ys[i] + ys[i - 1])
                    ys[i - 1] = mid - 0.5 * min_dy
                    ys[i] = mid + 0.5 * min_dy
            ys = np.clip(ys, ylo + pad_y, yhi - pad_y)
        ha = "right" if side_sign < 0 else "left"
        for (px, py, txt, col), ly in zip(pts_sorted, ys):
            tx = np.clip(px + side_sign * dx_frac * x_span, xlo + pad_x, xhi - pad_x)
            ax.annotate(
                txt,
                xy=(px, py),
                xytext=(tx, ly),
                fontsize=fontsize,
                fontstyle="italic",
                fontweight="semibold",
                color=col,
                ha=ha,
                va="center",
                arrowprops=dict(arrowstyle="-", color=col, lw=0.5, alpha=0.65, shrinkA=1, shrinkB=1),
            )


def assert_zero_tightbbox_overlap(
    fig: plt.Figure, max_overlap_px: float = 0.0, coupled_pairs: set = frozenset()
) -> None:
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    axes = [ax for ax in fig.axes if ax.get_visible()]
    bboxes = [(i, ax, ax.get_tightbbox(renderer)) for i, ax in enumerate(axes)]
    collisions = []
    for idx_a in range(len(bboxes)):
        i, ax_a, bb_a = bboxes[idx_a]
        if bb_a is None:
            continue
        for idx_b in range(idx_a + 1, len(bboxes)):
            j, ax_b, bb_b = bboxes[idx_b]
            if bb_b is None or (ax_a, ax_b) in coupled_pairs or (ax_b, ax_a) in coupled_pairs:
                continue
            dx = min(bb_a.x1, bb_b.x1) - max(bb_a.x0, bb_b.x0)
            dy = min(bb_a.y1, bb_b.y1) - max(bb_a.y0, bb_b.y0)
            if dx > max_overlap_px and dy > max_overlap_px:
                collisions.append(
                    f"Axes #{i} ({ax_a.get_title()!r}) <-> Axes #{j} ({ax_b.get_title()!r}): {dx:.1f}x{dy:.1f} px"
                )
    if collisions:
        raise RuntimeError("Tight-BBox Cross-Panel Overlap Detected:\n  " + "\n  ".join(collisions))


def save_publication_figure(fig: plt.Figure, out_dir: str, stem: str, coupled_pairs: set = frozenset()) -> tuple:
    os.makedirs(out_dir, exist_ok=True)
    assert_zero_tightbbox_overlap(fig, max_overlap_px=0.0, coupled_pairs=coupled_pairs)
    png_p = os.path.join(out_dir, f"{stem}.png")
    pdf_p = os.path.join(out_dir, f"{stem}.pdf")
    fig.savefig(png_p, dpi=600, bbox_inches="tight", pad_inches=0.06, facecolor="white")
    fig.savefig(pdf_p, bbox_inches="tight", pad_inches=0.06, facecolor="white")
    plt.close(fig)
    print(f"✅ Rendered & 0.0px tightbbox verified: {png_p} + {pdf_p}")
    return png_p, pdf_p


def safe_sync_to_submission(src_path: str, submission_dir: str, locked_figures: list = None) -> None:
    src = pathlib.Path(src_path)
    dst_dir = pathlib.Path(submission_dir)
    dst_dir.mkdir(parents=True, exist_ok=True)
    locked_names = {pathlib.Path(x).name for x in (locked_figures or [])}
    if src.name in locked_names:
        print(f"[LOCKED-SKIP] {src.name} is locked.")
        return
    dst = dst_dir / src.name
    if dst.exists():
        print(f"[EXISTS-SKIP] {dst} already exists; preserving existing submission file.")
        return
    shutil.copy2(src, dst)
