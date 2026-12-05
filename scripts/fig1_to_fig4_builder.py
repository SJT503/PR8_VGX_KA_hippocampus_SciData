#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Publication-Grade Main Figures 1–4 Builder for PR8_VGX_seizure_SciData (Scientific Data).
Enforces all 10 gates of figure_clean_aesthetic_gate.py and 0.0 px tightbbox overlap gate.
"""
import os
import sys
import matplotlib.pyplot as plt
from matplotlib.patches import Ellipse
import numpy as np
import pandas as pd
from PIL import Image
from scipy.stats import gaussian_kde

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from visual_tokens import (
    GROUP_DISPLAY,
    PALETTE_80_20,
    apply_journal_style,
    mm_to_in,
    panel_tag,
    save_publication_figure,
)

TARGET_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
FIG_DIR = os.path.join(TARGET_ROOT, "figures")
GROUPS = ["Vehicle", "PR8", "PR8_Sham", "PR8_VGX"]


def _draw_group_ellipse(ax, xs, ys, color_hex):
    if len(xs) < 3:
        return
    mx, my = float(np.mean(xs)), float(np.mean(ys))
    cov = np.cov(xs, ys)
    vals, vecs = np.linalg.eigh(cov)
    order = vals.argsort()[::-1]
    vals, vecs = vals[order], vecs[:, order]
    theta = np.degrees(np.arctan2(*vecs[:, 0][::-1]))
    w, h = 2.0 * 1.65 * np.sqrt(np.maximum(vals, 0.05))
    ell = Ellipse(xy=(mx, my), width=w, height=h, angle=theta, facecolor=color_hex, edgecolor=color_hex, alpha=0.12, lw=0.8, ls="--")
    ax.add_patch(ell)


def build_fig1(cfg: dict) -> None:
    """Figure 1 (2 panels: a, b): BioRender 2D experimental & 4-layer workflow + 4-cohort summary table."""
    biorender_asset = Image.open(os.path.join(TARGET_ROOT, "results", "fig_assets", "Fig1a_biorender_clean.png"))
    img_w, img_h = biorender_asset.size
    aspect_ratio = img_h / float(img_w)

    fig_w_in = mm_to_in(cfg["double_mm"])
    panel_a_h_in = fig_w_in * aspect_ratio
    panel_b_h_in = mm_to_in(46.0)
    fig = plt.figure(figsize=(fig_w_in, panel_a_h_in + panel_b_h_in + 0.38))
    gs = fig.add_gridspec(2, 1, height_ratios=[panel_a_h_in, panel_b_h_in], hspace=0.15)

    ax_a = fig.add_subplot(gs[0])
    ax_a.imshow(biorender_asset, aspect="equal")
    ax_a.axis("off")
    panel_tag(ax_a, "a", cfg, x=-0.02, y=1.03)

    ax_b = fig.add_subplot(gs[1])
    ax_b.axis("off")
    panel_tag(ax_b, "b", cfg, x=-0.02, y=1.06)

    col_headers = [
        "Condition\n(n = 3)",
        "Day 0 cervical\nprocedure",
        "Day 7 intranasal\nchallenge",
        "Day 10 right i.c.v.\nchallenge",
        "Day 13 sequenced tissue\n& library IDs",
    ]
    table_rows = [
        ["Vehicle", "Unoperated", "Sterile PBS\n(50 μL)", "Kainic acid\n(2 μg in 1.0 μL)", "Dorsal hippocampus\n(Vehicle_1–3)"],
        ["PR8", "Unoperated", "PR8 H1N1\n(500 PFU / 50 μL)", "Kainic acid\n(2 μg in 1.0 μL)", "Dorsal hippocampus\n(PR8_1–3)"],
        ["PR8_Sham", "Right carotid-sheath\nsham exposure", "PR8 H1N1\n(500 PFU / 50 μL)", "Kainic acid\n(2 μg in 1.0 μL)", "Dorsal hippocampus\n(PR8_Sham_1–3)"],
        ["PR8_VGX", "Right cervical vagotomy\n(1-cm excision)", "PR8 H1N1\n(500 PFU / 50 μL)", "Kainic acid\n(2 μg in 1.0 μL)", "Dorsal hippocampus\n(PR8_VGX_1–3)"],
    ]
    tbl = ax_b.table(
        cellText=table_rows,
        colLabels=col_headers,
        loc="center",
        cellLoc="center",
        colWidths=[0.12, 0.24, 0.21, 0.20, 0.23],
    )
    tbl.auto_set_font_size(False)
    tbl.set_fontsize(6.1)
    tbl.scale(1.0, 2.02)

    row_tints = ["#F8FAFC", "#F0F9FF", "#ECFDF5", "#FEF2F2"]
    for (r_idx, c_idx), cell in tbl.get_celld().items():
        cell.set_edgecolor("#CBD5E1")
        cell.set_linewidth(0.55)
        if r_idx == 0:
            cell.set_facecolor("#1E293B")
            cell.get_text().set_color("white")
            cell.get_text().set_fontweight("bold")
        else:
            cell.set_facecolor(row_tints[r_idx - 1])
            if c_idx == 0:
                cell.get_text().set_fontweight("bold")

    save_publication_figure(fig, FIG_DIR, "Fig1_study_design_and_workflow")


def build_fig2(cfg: dict) -> None:
    """Figure 2 (5 panels: a-e): Sequencing yield, base quality, alignment rate, genomic origin, and coverage curves."""
    t1 = pd.read_csv(os.path.join(TARGET_ROOT, "tables", "Table1_sequencing_alignment_qc.csv"))
    l2cpm = pd.read_csv(
        os.path.join(TARGET_ROOT, "geo_submission", "processed_files", "PR8_VGX_KA_gene_log2cpm_54532x12.tsv"),
        sep="\t",
    )
    sample_ids = list(t1["Sample_ID"])

    fig = plt.figure(figsize=(mm_to_in(cfg["double_mm"]), mm_to_in(134.0)))
    gs = fig.add_gridspec(2, 1, height_ratios=[1.0, 1.08], hspace=0.52)
    top_gs = gs[0].subgridspec(1, 3, width_ratios=[1.25, 1.0, 1.05], wspace=0.42)
    bot_gs = gs[1].subgridspec(1, 2, width_ratios=[1.18, 1.0], wspace=0.36)

    # Panel a (Hero): Clean read pairs vs Assigned exonic fragments + linear fit ribbon
    ax_a = fig.add_subplot(top_gs[0])
    panel_tag(ax_a, "a", cfg)
    x_pairs = t1["Clean_Read_Pairs"].values / 1e6
    y_exonic = t1["Assigned_Exonic_Fragments"].values / 1e6
    slope, intercept = np.polyfit(x_pairs, y_exonic, 1)
    xs_line = np.linspace(x_pairs.min() - 0.6, x_pairs.max() + 0.6, 80)
    ys_line = slope * xs_line + intercept
    resid_sd = float(np.std(y_exonic - (slope * x_pairs + intercept), ddof=1))
    ax_a.fill_between(xs_line, ys_line - 1.96 * resid_sd, ys_line + 1.96 * resid_sd, color="#E2E8F0", alpha=0.55)
    ax_a.plot(xs_line, ys_line, color="#475569", lw=1.0, ls="--")
    for grp in GROUPS:
        sub = t1[t1["Condition"] == grp]
        ax_a.scatter(
            sub["Clean_Read_Pairs"] / 1e6,
            sub["Assigned_Exonic_Fragments"] / 1e6,
            s=36,
            color=PALETTE_80_20[grp],
            edgecolor="white",
            linewidth=0.5,
            label=GROUP_DISPLAY[grp],
            zorder=4,
        )
    r_val = float(np.corrcoef(x_pairs, y_exonic)[0, 1])
    ax_a.set_xlim(xs_line.min(), xs_line.max())
    ax_a.set_ylim(y_exonic.min() - 1.2, y_exonic.max() + 2.8)
    ax_a.text(0.05, 0.93, f"r = {r_val:.3f} (n = 12)", transform=ax_a.transAxes, fontsize=6.8, va="top", color="#1E293B")
    ax_a.set_xlabel("Clean read pairs (million)")
    ax_a.set_ylabel("Assigned gene counts (million)")
    ax_a.set_title("Sequencing depth and assignment")
    ax_a.legend(loc="lower right", frameon=False, ncol=2, columnspacing=0.7, handletextpad=0.3)

    # Panel b: Q20, Q30, and GC% raincloud (violinplot + boxplot + jittered scatter)
    ax_b = fig.add_subplot(top_gs[1])
    panel_tag(ax_b, "b", cfg)
    metrics_b = [t1["Q20_Pct"].values, t1["Q30_Pct"].values, t1["GC_Pct"].values]
    pos_b = [1, 2, 3]
    vp_b = ax_b.violinplot(metrics_b, positions=pos_b, widths=0.55, showmeans=False, showextrema=False)
    for body, col in zip(vp_b["bodies"], ["#0072B2", "#009E73", "#E69F00"]):
        body.set_facecolor(col)
        body.set_alpha(0.28)
    ax_b.boxplot(metrics_b, positions=pos_b, widths=0.22, showfliers=False, medianprops=dict(color="#0F172A", lw=1.1))
    rng = np.random.default_rng(2026)
    for idx_m, vals_m in enumerate(metrics_b, start=1):
        for v, grp in zip(vals_m, t1["Condition"]):
            ax_b.scatter(idx_m + rng.uniform(-0.09, 0.09), v, s=18, color=PALETTE_80_20[grp], edgecolor="white", lw=0.35, zorder=4)
    ax_b.axhline(80.0, color="#94A3B8", ls=":", lw=0.8)
    ax_b.text(1.95, 81.5, "Q30 ≥ 80%", fontsize=6.2, color="#64748B", ha="center")
    ax_b.set_xticks(pos_b)
    ax_b.set_xticklabels(["Q20", "Q30", "GC"])
    ax_b.set_ylim(40.0, 105.0)
    ax_b.set_ylabel("Percentage (%)")
    ax_b.set_title("Base quality and GC content")

    # Panel c: Total mapped, Uniquely mapped, Properly paired raincloud + paired lines
    ax_c = fig.add_subplot(top_gs[2])
    panel_tag(ax_c, "c", cfg)
    m_tot = t1["Total_Mapped_Pct"].values
    m_uni = t1["Uniquely_Mapped_Pct"].values
    m_prp = t1["Properly_Paired_Pct"].values
    pos_c = [1, 2, 3]
    vp_c = ax_c.violinplot([m_tot, m_uni, m_prp], positions=pos_c, widths=0.52, showmeans=False, showextrema=False)
    for body in vp_c["bodies"]:
        body.set_facecolor("#0072B2")
        body.set_alpha(0.22)
    ax_c.boxplot([m_tot, m_uni, m_prp], positions=pos_c, widths=0.22, showfliers=False, medianprops=dict(color="#0F172A", lw=1.1))
    for i_lib in range(len(t1)):
        grp = t1.loc[i_lib, "Condition"]
        ax_c.plot(pos_c, [m_tot[i_lib], m_uni[i_lib], m_prp[i_lib]], color=PALETTE_80_20[grp], alpha=0.35, lw=0.65)
        ax_c.scatter(pos_c, [m_tot[i_lib], m_uni[i_lib], m_prp[i_lib]], s=17, color=PALETTE_80_20[grp], edgecolor="white", lw=0.3, zorder=4)
    ax_c.set_xticks(pos_c)
    ax_c.set_xticklabels(["Total", "Unique", "Proper pair"])
    ax_c.set_ylim(88.5, 100.8)
    ax_c.set_ylabel("Clean reads aligned (%)")
    ax_c.set_title("GRCm38.p6 alignment rates")

    # Panel d: Genomic origin of mapped reads (horizontal stacked barh + exonic midpoint markers)
    ax_d = fig.add_subplot(bot_gs[0])
    panel_tag(ax_d, "d", cfg, x=-0.16)
    y_pos = np.arange(len(sample_ids))[::-1]
    ex_v = t1["Exonic_Pct"].values
    in_v = t1["Intronic_Pct"].values
    ig_v = t1["Intergenic_Pct"].values
    ax_d.barh(y_pos, ex_v, height=0.68, color="#0072B2", alpha=0.85, label="Exonic")
    ax_d.barh(y_pos, in_v, left=ex_v, height=0.68, color="#E69F00", alpha=0.85, label="Intronic")
    ax_d.barh(y_pos, ig_v, left=ex_v + in_v, height=0.68, color="#94A3B8", alpha=0.85, label="Intergenic")
    ax_d.scatter(ex_v, y_pos, s=10, color="white", edgecolor="#0F172A", lw=0.45, zorder=4)
    ax_d.set_yticks(y_pos)
    ax_d.set_yticklabels(sample_ids, fontsize=6.5)
    ax_d.set_xlim(0, 103.0)
    ax_d.set_ylim(-0.8, len(sample_ids) + 1.4)
    ax_d.set_xlabel("Mapped read distribution (%)")
    ax_d.set_title("Exonic enrichment across libraries")
    ax_d.legend(loc="upper right", frameon=False, ncol=3, columnspacing=0.7, handletextpad=0.3)

    # Panel e: Continuous expression threshold tau -> cumulative detected genes (genuine continuous X!)
    ax_e = fig.add_subplot(bot_gs[1])
    panel_tag(ax_e, "e", cfg)
    taus = np.linspace(0.0, 10.0, 60)
    mat_l2 = l2cpm[sample_ids].values
    for grp in GROUPS:
        g_cols = [i for i, g in enumerate(t1["Condition"]) if g == grp]
        curves = np.array([[np.sum(mat_l2[:, c] > tau) / 1000.0 for tau in taus] for c in g_cols])
        mu = curves.mean(axis=0)
        sd = curves.std(axis=0, ddof=1)
        ax_e.fill_between(taus, mu - sd, mu + sd, color=PALETTE_80_20[grp], alpha=0.18)
        ax_e.plot(taus, mu, color=PALETTE_80_20[grp], lw=1.25, label=GROUP_DISPLAY[grp])
    ax_e.axvline(1.0, color="#64748B", ls="--", lw=0.8)
    ax_e.text(1.25, 22.5, "CPM > 1\n(16,742 genes)", fontsize=6.3, color="#334155")
    ax_e.set_xlim(0.0, 10.0)
    ax_e.set_ylim(0.0, 31.5)
    ax_e.set_xlabel("Expression threshold log2(CPM + 1)")
    ax_e.set_ylabel("Detected genes (×10³)")
    ax_e.set_title("Cumulative transcriptome coverage")
    ax_e.legend(loc="upper right", frameon=False, handlelength=1.4)

    save_publication_figure(fig, FIG_DIR, "Fig2_sequencing_and_alignment_qc")


def build_fig3(cfg: dict) -> None:
    """Figure 3 (4 panels: a-d): Unadjusted vs choroid-plexus-adjusted PCA, CPE marker heatmap, and quality weights."""
    pca_u = pd.read_csv(os.path.join(TARGET_ROOT, "results", "plot_cache", "fig3_pca_unadjusted.tsv"), sep="\t")
    pca_a = pd.read_csv(os.path.join(TARGET_ROOT, "results", "plot_cache", "fig3_pca_cpe_adjusted.tsv"), sep="\t")
    pvar = pd.read_csv(os.path.join(TARGET_ROOT, "results", "p2_pca_variance_explained.tsv"), sep="\t")
    voom_df = pd.read_csv(os.path.join(TARGET_ROOT, "results", "p2_voom_quality_weights_and_carryover.tsv"), sep="\t")

    fig = plt.figure(figsize=(mm_to_in(cfg["double_mm"]), mm_to_in(128.0)))
    gs = fig.add_gridspec(2, 2, width_ratios=[1.22, 1.0], height_ratios=[1.0, 1.05], wspace=0.42, hspace=0.50)

    for idx_p, (ax_p, df_p, row_v, p_let, title_str) in enumerate(
        [
            (fig.add_subplot(gs[0, 0]), pca_u, pvar.iloc[0], "a", "Unadjusted transcriptome PCA"),
            (fig.add_subplot(gs[1, 0]), pca_a, pvar.iloc[1], "b", "Choroid-plexus-adjusted PCA"),
        ]
    ):
        panel_tag(ax_p, p_let, cfg)
        xs = df_p["PC1"].values
        ys = df_p["PC2"].values
        x_pad = 0.28 * (xs.max() - xs.min())
        y_pad = 0.34 * (ys.max() - ys.min())
        xx, yy = np.meshgrid(
            np.linspace(xs.min() - x_pad, xs.max() + x_pad, 60),
            np.linspace(ys.min() - y_pad, ys.max() + y_pad, 60),
        )
        kde = gaussian_kde(np.vstack([xs, ys]), bw_method=0.65)
        zz = kde(np.vstack([xx.ravel(), yy.ravel()])).reshape(xx.shape)
        ax_p.contourf(xx, yy, zz, levels=5, cmap="Greys", alpha=0.14)
        for grp in GROUPS:
            sub = df_p[df_p["group"] == grp]
            _draw_group_ellipse(ax_p, sub["PC1"].values, sub["PC2"].values, PALETTE_80_20[grp])
            ax_p.scatter(
                sub["PC1"],
                sub["PC2"],
                s=42,
                color=PALETTE_80_20[grp],
                edgecolor="white",
                lw=0.6,
                label=GROUP_DISPLAY[grp],
                zorder=4,
            )
        x_span_p = xs.max() - xs.min()
        y_span_p = ys.max() - ys.min()
        pts_sorted = df_p.sort_values("PC1").reset_index(drop=True)
        for j_idx, r in pts_sorted.iterrows():
            rep_num = r["sample_id"].split("_")[-1]
            short_lbl = f"{r['group'].replace('PR8_', '')}-{rep_num}" if "PR8_" in r["group"] else f"{r['group'][:3]}-{rep_num}"
            sid_cur = r["sample_id"]
            if idx_p == 0:
                custom_map = {
                    "Vehicle_3": (-0.028, 0.055, "right"),
                    "PR8_1": (-0.028, -0.068, "right"),
                    "PR8_VGX_3": (0.026, 0.048, "left"),
                    "PR8_2": (0.026, 0.048, "left"),
                    "Vehicle_1": (-0.026, 0.068, "right"),
                    "PR8_3": (-0.028, -0.068, "right"),
                    "PR8_VGX_1": (0.028, -0.065, "left"),
                }
            else:
                custom_map = {
                    "PR8_1": (-0.028, -0.065, "right"),
                    "PR8_2": (-0.028, 0.065, "right"),
                    "PR8_VGX_3": (0.026, -0.062, "left"),
                    "Vehicle_1": (-0.026, -0.075, "right"),
                    "PR8_3": (-0.024, 0.072, "right"),
                    "PR8_VGX_1": (0.028, -0.055, "left"),
                }
            if sid_cur in custom_map:
                dx_f, dy_f, ha_f = custom_map[sid_cur]
            else:
                dx_f = 0.026
                dy_f = 0.052 if (j_idx % 2 == 0) else -0.058
                ha_f = "left"
            ax_p.text(
                r["PC1"] + dx_f * x_span_p,
                r["PC2"] + dy_f * y_span_p,
                short_lbl,
                fontsize=5.5,
                ha=ha_f,
                color="#334155",
            )
        ax_p.set_xlim(xs.min() - x_pad * 1.12, xs.max() + x_pad)
        ax_p.set_ylim(ys.min() - y_pad * 1.05, ys.max() + y_pad * 1.30)
        ax_p.set_xlabel(f"PC1 ({float(row_v['PC1_pct']) + 1e-6:.1f}% variance)")
        ax_p.set_ylabel(f"PC2 ({float(row_v['PC2_pct']) + 1e-6:.1f}% variance)")
        ax_p.set_title(title_str)
        if idx_p == 0:
            ax_p.legend(loc="upper left", frameon=False, ncol=2, columnspacing=0.6, handletextpad=0.25, fontsize=5.9)

    # Panel c: 5-gene Choroid Plexus Carryover Marker Heatmap (log2(CPM + 1))
    ax_c = fig.add_subplot(gs[0, 1])
    panel_tag(ax_c, "c", cfg, x=-0.18)
    cpe_cols = ["Ttr_cpm", "Folr1_cpm", "Prlr_cpm", "Kl_cpm", "Sostdc1_cpm"]
    cpe_names = ["Ttr", "Folr1", "Prlr", "Kl", "Sostdc1"]
    cpe_mat = np.log2(voom_df[cpe_cols].values.T + 1.0)
    hm_c = ax_c.imshow(cpe_mat, aspect="auto", cmap="YlOrRd", vmin=0.0, vmax=14.5)
    ax_c.set_yticks(range(len(cpe_names)))
    ax_c.set_yticklabels(cpe_names, fontstyle="italic", fontsize=7.0)
    ax_c.set_xticks(range(len(voom_df)))
    ax_c.set_xticklabels(voom_df["sample_id"], rotation=45, ha="right", fontsize=6.0)
    ax_c.set_title("Ventricular choroid plexus markers")
    cbar_c = fig.colorbar(hm_c, ax=ax_c, fraction=0.042, pad=0.03)
    cbar_c.set_label("log2(CPM + 1)", fontsize=6.8)
    cbar_c.ax.tick_params(labelsize=6.2)

    # Panel d: Continuous Choroid Plexus Z-score vs Unadjusted PC1 / Sample Quality Weights
    ax_d = fig.add_subplot(gs[1, 1])
    panel_tag(ax_d, "d", cfg, x=-0.18)
    x_cpe = pca_u["choroid_plexus_z_score"].values
    y_pc1 = np.abs(pca_u["PC1"].values)
    sl_d, in_d = np.polyfit(x_cpe, y_pc1, 1)
    xg_d = np.linspace(x_cpe.min() - 0.25, x_cpe.max() + 0.35, 80)
    yg_d = sl_d * xg_d + in_d
    sd_d = float(np.std(y_pc1 - (sl_d * x_cpe + in_d), ddof=1))
    ax_d.fill_between(xg_d, yg_d - 1.96 * sd_d, yg_d + 1.96 * sd_d, color="#FDE8E8", alpha=0.55)
    ax_d.plot(xg_d, yg_d, color="#D55E00", lw=1.1, ls="--")
    w_sizes = 22.0 + 38.0 * voom_df["voom_quality_weight"].values
    for i_s, r in pca_u.iterrows():
        grp = r["group"]
        ax_d.scatter(
            r["choroid_plexus_z_score"],
            abs(r["PC1"]),
            s=w_sizes[i_s],
            color=PALETTE_80_20[grp],
            edgecolor="#0F172A",
            lw=0.5,
            zorder=4,
        )
        cpe_offsets = {
            "PR8_Sham_3": (-0.18, 4.5, "right"),
            "PR8_2": (-0.22, 8.5, "right"),
            "PR8_Sham_1": (-0.22, -8.5, "right"),
            "PR8_VGX_2": (-0.05, 9.5, "right"),
        }
        if r["sample_id"] in cpe_offsets:
            dx_o, dy_o, ha_o = cpe_offsets[r["sample_id"]]
            ax_d.annotate(
                r["sample_id"],
                xy=(r["choroid_plexus_z_score"], abs(r["PC1"])),
                xytext=(r["choroid_plexus_z_score"] + dx_o, abs(r["PC1"]) + dy_o),
                fontsize=5.7,
                ha=ha_o,
                va="center",
                color="#0F172A",
                arrowprops=dict(arrowstyle="-", lw=0.45, color="#64748B", shrinkA=0, shrinkB=3),
            )
    r_cpe = float(np.corrcoef(x_cpe, y_pc1)[0, 1])
    ax_d.text(0.05, 0.92, f"r = {r_cpe:.3f} (size scaled by voom weight)", transform=ax_d.transAxes, fontsize=6.4, va="top", color="#1E293B")
    ax_d.set_xlim(xg_d.min(), xg_d.max())
    ax_d.set_ylim(0.0, y_pc1.max() * 1.28)
    ax_d.set_xlabel("Choroid plexus carryover index (Z)")
    ax_d.set_ylabel("Unadjusted |PC1| displacement")
    ax_d.set_title("Carryover impact and quality weights")

    save_publication_figure(fig, FIG_DIR, "Fig3_pca_and_carryover_diagnostics")


def build_fig4(cfg: dict) -> None:
    """Figure 4 (5 panels: a-e): Spearman correlation, male sex markers, regional identity, PR8 viral screen, and density."""
    sp_df = pd.read_csv(os.path.join(TARGET_ROOT, "results", "plot_cache", "fig4_spearman_unadjusted.tsv"), sep="\t", index_col=0)
    id_df = pd.read_csv(os.path.join(TARGET_ROOT, "results", "plot_cache", "fig4_identity_markers_log2cpm.tsv"), sep="\t")
    t3_df = pd.read_csv(os.path.join(TARGET_ROOT, "tables", "Table3_sample_identity_purity_weights.csv"))
    l2cpm = pd.read_csv(
        os.path.join(TARGET_ROOT, "geo_submission", "processed_files", "PR8_VGX_KA_gene_log2cpm_54532x12.tsv"),
        sep="\t",
    )
    sample_ids = list(t3_df["Sample_ID"])

    fig = plt.figure(figsize=(mm_to_in(cfg["double_mm"]), mm_to_in(138.0)))
    gs = fig.add_gridspec(2, 1, height_ratios=[1.08, 1.0], hspace=0.54)
    top_gs = gs[0].subgridspec(1, 2, width_ratios=[1.12, 1.28], wspace=0.42)
    bot_gs = gs[1].subgridspec(1, 3, width_ratios=[1.05, 1.05, 1.1], wspace=0.52)

    # Panel a (Hero): 12x12 Pairwise Spearman correlation matrix
    ax_a = fig.add_subplot(top_gs[0])
    panel_tag(ax_a, "a", cfg, x=-0.20)
    corr_mat = sp_df.loc[sample_ids, sample_ids].values
    vmin_c = max(0.92, float(np.floor(corr_mat.min() * 100) / 100.0 - 0.01))
    hm_a = ax_a.imshow(corr_mat, cmap="Blues", vmin=vmin_c, vmax=1.0, aspect="equal")
    ax_a.set_xticks(range(12))
    ax_a.set_yticks(range(12))
    ax_a.set_xticklabels(sample_ids, rotation=45, ha="right", fontsize=5.8)
    ax_a.set_yticklabels(sample_ids, fontsize=5.8)
    ax_a.set_title("Pairwise Spearman correlation")
    cbar_a = fig.colorbar(hm_a, ax=ax_a, fraction=0.045, pad=0.03)
    cbar_a.set_label("Spearman ρ", fontsize=6.6)
    cbar_a.ax.tick_params(labelsize=6.0)

    # Panel c (Top Right): Hippocampal vs Striatal/Hypothalamic regional specificity heatmap
    ax_c = fig.add_subplot(top_gs[1])
    panel_tag(ax_c, "b", cfg, x=-0.16)
    reg_sub = id_df[id_df["marker_class"].isin(["Hippocampus", "Striatum", "Hypothalamus"])].copy()
    reg_mat = reg_sub[sample_ids].values
    hm_c = ax_c.imshow(reg_mat, aspect="auto", cmap="viridis", vmin=0.0, vmax=11.0)
    ax_c.set_yticks(range(len(reg_sub)))
    ax_c.set_yticklabels(reg_sub["gene_name"], fontstyle="italic", fontsize=6.4)
    ax_c.set_xticks(range(12))
    ax_c.set_xticklabels(sample_ids, rotation=45, ha="right", fontsize=5.8)
    ax_c.axhline(4.5, color="white", lw=1.0, ls="--")
    ax_c.set_title("Hippocampal vs adjacent region markers")
    cbar_c = fig.colorbar(hm_c, ax=ax_c, fraction=0.04, pad=0.03)
    cbar_c.set_label("log2(CPM + 1)", fontsize=6.6)
    cbar_c.ax.tick_params(labelsize=6.0)

    # Panel b (Bottom Left, tagged c): Male Y-chromosome markers vs Female Xist raincloud
    ax_b = fig.add_subplot(bot_gs[0])
    panel_tag(ax_b, "c", cfg)
    sex_genes = ["Ddx3y", "Eif2s3y", "Uty", "Kdm5d", "Xist"]
    sex_data = [id_df[id_df["gene_name"] == g][sample_ids].values.ravel() for g in sex_genes]
    pos_s = np.arange(1, len(sex_genes) + 1)
    vp_s = ax_b.violinplot(sex_data, positions=pos_s, widths=0.58, showmeans=False, showextrema=False)
    for idx_v, body in enumerate(vp_s["bodies"]):
        body.set_facecolor("#0072B2" if idx_v < 4 else "#CC79A7")
        body.set_alpha(0.30)
    ax_b.boxplot(sex_data, positions=pos_s, widths=0.24, showfliers=False, medianprops=dict(color="#0F172A", lw=1.0))
    rng = np.random.default_rng(42)
    for idx_g, vals_g in enumerate(sex_data, start=1):
        ax_b.scatter(idx_g + rng.uniform(-0.1, 0.1, size=len(vals_g)), vals_g, s=13, color="#1E293B", alpha=0.75, zorder=4)
    ax_b.set_xticks(pos_s)
    ax_b.set_xticklabels(sex_genes, fontstyle="italic", rotation=25, ha="right", fontsize=6.5)
    ax_b.set_ylim(-0.3, 8.2)
    ax_b.set_ylabel("log2(CPM + 1)")
    ax_b.set_title("Sex marker specificity")

    # Panel d: Direct 8-segment PR8 H1N1 viral read alignment (RPM) & host 8-ISG baseline across groups
    ax_d = fig.add_subplot(bot_gs[1])
    panel_tag(ax_d, "d", cfg)
    grp_pos = [1, 2, 3, 4]
    isg_by_grp = [t3_df[t3_df["Condition"] == g]["Host_Antiviral_8ISG_Mean_CPM"].values for g in GROUPS]
    pr8_rpm_all = t3_df["PR8_Viral_RPM"].values
    ax_d.boxplot(isg_by_grp, positions=grp_pos, widths=0.38, showfliers=False, medianprops=dict(color="#0F172A", lw=1.1))
    for i_g, g in enumerate(GROUPS, start=1):
        sub_g = t3_df[t3_df["Condition"] == g]
        ax_d.scatter(
            np.repeat(i_g, len(sub_g)) + np.linspace(-0.08, 0.08, len(sub_g)),
            sub_g["Host_Antiviral_8ISG_Mean_CPM"],
            s=28,
            color=PALETTE_80_20[g],
            edgecolor="white",
            lw=0.45,
            label="Host 8-ISG mean" if i_g == 1 else None,
            zorder=4,
        )
        ax_d.scatter(
            np.repeat(i_g, len(sub_g)) + np.linspace(-0.08, 0.08, len(sub_g)),
            sub_g["PR8_Viral_RPM"],
            s=30,
            marker="D",
            color="#D55E00",
            edgecolor="#0F172A",
            lw=0.45,
            label="PR8 viral RPM" if i_g == 1 else None,
            zorder=5,
        )
    tot_viral = int(t3_df["PR8_Viral_Mapped_Read_Pairs"].sum())
    ax_d.text(0.04, 0.94, f"PR8 viral: {tot_viral} pairs ({pr8_rpm_all.max():.3f} RPM)", transform=ax_d.transAxes, fontsize=5.8, va="top", color="#1E293B")
    ax_d.set_xticks(grp_pos)
    ax_d.set_xticklabels(["Veh", "PR8", "Sham", "VGX"], fontsize=6.5)
    ax_d.set_ylim(-2.0, max(float(t3_df["Host_Antiviral_8ISG_Mean_CPM"].max()) * 1.52, 25.0))
    ax_d.set_ylabel("Abundance (CPM or viral RPM)")
    ax_d.set_title("PR8 viral screen & ISGs")
    ax_d.legend(loc="upper right", bbox_to_anchor=(1.0, 0.80), frameon=False, fontsize=5.7, handletextpad=0.25)

    # Panel e: Transcriptome-wide log2(CPM+1) kernel density curves across all 12 libraries (continuous X!)
    ax_e = fig.add_subplot(bot_gs[2])
    panel_tag(ax_e, "e", cfg)
    expr_sub = l2cpm[l2cpm[sample_ids].max(axis=1) > 0.5][sample_ids]
    xg_e = np.linspace(0.0, 12.5, 120)
    dens_all = []
    for sid in sample_ids:
        grp = t3_df.set_index("Sample_ID").loc[sid, "Condition"]
        kd = gaussian_kde(expr_sub[sid].values, bw_method=0.22)(xg_e)
        dens_all.append(kd)
        ax_e.plot(xg_e, kd, color=PALETTE_80_20[grp], lw=0.85, alpha=0.72)
    dens_arr = np.array(dens_all)
    ax_e.fill_between(xg_e, dens_arr.min(axis=0), dens_arr.max(axis=0), color="#CBD5E1", alpha=0.35)
    ax_e.set_xlim(0.0, 12.5)
    ax_e.set_ylim(0.0, float(dens_arr.max()) * 1.22)
    ax_e.set_xlabel("Expression level log2(CPM + 1)")
    ax_e.set_ylabel("Transcript density")
    ax_e.set_title("Expression distributions")

    save_publication_figure(fig, FIG_DIR, "Fig4_correlation_and_identity_purity")


def main():
    cfg = apply_journal_style(os.path.join(TARGET_ROOT, "manuscript", "MANUSCRIPT_STATE.json"))
    build_fig1(cfg)
    build_fig2(cfg)
    build_fig3(cfg)
    build_fig4(cfg)


if __name__ == "__main__":
    main()
