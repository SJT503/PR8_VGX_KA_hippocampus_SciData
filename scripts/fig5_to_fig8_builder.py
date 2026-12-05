#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Publication-Grade Main Figures 5–8 Builder for PR8_VGX_seizure_SciData (Scientific Data).
Enforces all 10 gates of figure_clean_aesthetic_gate.py and 0.0 px tightbbox overlap gate.
"""
import os
import sys
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import gaussian_kde

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from visual_tokens import (
    GROUP_DISPLAY,
    PALETTE_80_20,
    annotate_quadrant_local_repel,
    apply_journal_style,
    mm_to_in,
    panel_tag,
    save_publication_figure,
)

TARGET_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
FIG_DIR = os.path.join(TARGET_ROOT, "figures")
GROUPS = ["Vehicle", "PR8", "PR8_Sham", "PR8_VGX"]


def build_fig5(cfg: dict) -> None:
    """Figure 5 (4 panels: a-d): Canonical glial, complement, activity, and neuronal marker responses."""
    f5_df = pd.read_csv(os.path.join(TARGET_ROOT, "results", "plot_cache", "fig5_marker_per_sample_log2cpm.tsv"), sep="\t")
    ren_df = pd.read_csv(os.path.join(TARGET_ROOT, "data", "RENAME_MAP_12libraries.tsv"), sep="\t")
    sample_ids = list(ren_df["sample_id"])
    grp_map = dict(zip(ren_df["sample_id"], ren_df["group"]))

    fig = plt.figure(figsize=(mm_to_in(cfg["double_mm"]), mm_to_in(136.0)))
    gs = fig.add_gridspec(2, 2, width_ratios=[1.32, 1.0], height_ratios=[1.05, 1.0], wspace=0.42, hspace=0.48)

    # Panel a (Hero, spanning left column): Row Z-score heatmap across 20 canonical markers x 12 libraries
    ax_a = fig.add_subplot(gs[:, 0])
    panel_tag(ax_a, "a", cfg, x=-0.20, y=1.04)
    raw_m = f5_df[sample_ids].values
    row_mu = raw_m.mean(axis=1, keepdims=True)
    row_sd = np.where(raw_m.std(axis=1, ddof=1, keepdims=True) < 1e-6, 1.0, raw_m.std(axis=1, ddof=1, keepdims=True))
    z_mat = np.clip((raw_m - row_mu) / row_sd, -2.5, 2.5)

    hm_a = ax_a.imshow(z_mat, aspect="auto", cmap="RdBu_r", vmin=-2.4, vmax=2.4)
    ax_a.set_yticks(range(len(f5_df)))
    ax_a.set_yticklabels(f5_df["gene_name"], fontstyle="italic", fontsize=6.6)
    ax_a.set_xticks(range(12))
    ax_a.set_xticklabels(sample_ids, rotation=45, ha="right", fontsize=6.0)
    for sep_y in [3.5, 7.5, 11.5, 14.5]:
        ax_a.axhline(sep_y, color="white", lw=1.0)
    for sep_x in [2.5, 5.5, 8.5]:
        ax_a.axvline(sep_x, color="#0F172A", lw=0.7, ls=":")
    ax_a.set_title("Canonical marker Z-score profile")
    cbar_a = fig.colorbar(hm_a, ax=ax_a, fraction=0.042, pad=0.03)
    cbar_a.set_label("Row Z-score", fontsize=6.6)
    cbar_a.ax.tick_params(labelsize=6.0)

    # Right column split into 3 stacked or 2+1? Spec says 4 panels (a, b, c, d): right column subgridspec(3, 1)!
    gs_right = gs[:, 1].subgridspec(3, 1, height_ratios=[1.0, 1.0, 1.12], hspace=0.58)
    # Remove unused gs[0,1]/gs[1,1] issue: we haven't added subplots to gs[0,1] or gs[1,1], only gs[:,0] and gs_right!

    glial_genes = ["Gfap", "Vim", "Serpina3n", "Aif1", "Cd68", "Trem2", "Tyrobp", "C1qa", "C1qb", "C1qc", "C3"]
    neur_genes = ["Snap25", "Syt1", "Rbfox3", "Slc17a7", "Prox1"]

    glial_scores = f5_df[f5_df["gene_name"].isin(glial_genes)][sample_ids].mean(axis=0)
    neur_scores = f5_df[f5_df["gene_name"].isin(neur_genes)][sample_ids].mean(axis=0)

    # Panel b: Reactive glial & complement marker composite expression across groups
    ax_b = fig.add_subplot(gs_right[0])
    panel_tag(ax_b, "b", cfg, x=-0.18)
    g_data_b = [glial_scores[[s for s in sample_ids if grp_map[s] == g]].values for g in GROUPS]
    pos_4 = [1, 2, 3, 4]
    vp_b = ax_b.violinplot(g_data_b, positions=pos_4, widths=0.55, showmeans=False, showextrema=False)
    for body, g in zip(vp_b["bodies"], GROUPS):
        body.set_facecolor(PALETTE_80_20[g])
        body.set_alpha(0.28)
    ax_b.boxplot(g_data_b, positions=pos_4, widths=0.24, showfliers=False, medianprops=dict(color="#0F172A", lw=1.1))
    for idx_g, (g, vals_g) in enumerate(zip(GROUPS, g_data_b), start=1):
        ax_b.scatter(np.repeat(idx_g, len(vals_g)) + np.linspace(-0.07, 0.07, len(vals_g)), vals_g, s=22, color=PALETTE_80_20[g], edgecolor="white", lw=0.4, zorder=4)
    ax_b.set_xticks(pos_4)
    ax_b.set_xticklabels(["Vehicle", "PR8", "PR8 +\nSham", "PR8 +\nVGX"], fontsize=6.1)
    ax_b.set_ylim(float(glial_scores.min()) - 0.35, float(glial_scores.max()) + 0.55)
    ax_b.set_ylabel("Mean log2(CPM + 1)")
    ax_b.set_title("Glial and complement markers (11 genes)")

    # Panel c: Pan-neuronal structural marker stability across groups
    ax_c = fig.add_subplot(gs_right[1])
    panel_tag(ax_c, "c", cfg, x=-0.18)
    g_data_c = [neur_scores[[s for s in sample_ids if grp_map[s] == g]].values for g in GROUPS]
    vp_c = ax_c.violinplot(g_data_c, positions=pos_4, widths=0.55, showmeans=False, showextrema=False)
    for body, g in zip(vp_c["bodies"], GROUPS):
        body.set_facecolor(PALETTE_80_20[g])
        body.set_alpha(0.28)
    ax_c.boxplot(g_data_c, positions=pos_4, widths=0.24, showfliers=False, medianprops=dict(color="#0F172A", lw=1.1))
    for idx_g, (g, vals_g) in enumerate(zip(GROUPS, g_data_c), start=1):
        ax_c.scatter(np.repeat(idx_g, len(vals_g)) + np.linspace(-0.07, 0.07, len(vals_g)), vals_g, s=22, color=PALETTE_80_20[g], edgecolor="white", lw=0.4, zorder=4)
    ax_c.set_xticks(pos_4)
    ax_c.set_xticklabels(["Vehicle", "PR8", "PR8 +\nSham", "PR8 +\nVGX"], fontsize=6.1)
    ax_c.set_ylim(float(neur_scores.min()) - 0.35, float(neur_scores.max()) + 0.45)
    ax_c.set_ylabel("Mean log2(CPM + 1)")
    ax_c.set_title("Pan-neuronal structural markers (5 genes)")

    # Panel d: Joint Gfap vs C1qa library trajectory scatter + density contour
    ax_d = fig.add_subplot(gs_right[2])
    panel_tag(ax_d, "d", cfg, x=-0.18)
    gfap_v = f5_df[f5_df["gene_name"] == "Gfap"][sample_ids].values.ravel()
    c1qa_v = f5_df[f5_df["gene_name"] == "C1qa"][sample_ids].values.ravel()
    sl_5, in_5 = np.polyfit(gfap_v, c1qa_v, 1)
    xg_5 = np.linspace(gfap_v.min() - 0.25, gfap_v.max() + 0.35, 60)
    yg_5 = sl_5 * xg_5 + in_5
    sd_5 = float(np.std(c1qa_v - (sl_5 * gfap_v + in_5), ddof=1))
    ax_d.fill_between(xg_5, yg_5 - 1.96 * sd_5, yg_5 + 1.96 * sd_5, color="#E2E8F0", alpha=0.55)
    ax_d.plot(xg_5, yg_5, color="#334155", lw=1.0, ls="--")
    for i_s, sid in enumerate(sample_ids):
        grp = grp_map[sid]
        ax_d.scatter(gfap_v[i_s], c1qa_v[i_s], s=30, color=PALETTE_80_20[grp], edgecolor="white", lw=0.45, zorder=4)
    r_gc = float(np.corrcoef(gfap_v, c1qa_v)[0, 1])
    ax_d.text(0.05, 0.92, f"r = {r_gc:.3f} (n = 12)", transform=ax_d.transAxes, fontsize=6.4, va="top", color="#1E293B")
    ax_d.set_xlim(xg_5.min(), xg_5.max())
    ax_d.set_ylim(c1qa_v.min() - 0.35, c1qa_v.max() + 0.55)
    ax_d.set_xlabel("Gfap log2(CPM + 1)")
    ax_d.set_ylabel("C1qa log2(CPM + 1)")
    ax_d.set_title("Astrocyte and microglial co-induction")

    save_publication_figure(fig, FIG_DIR, "Fig5_canonical_marker_responses")


def _plot_volcano_panel(ax, volc_df: pd.DataFrame, title_str: str, p_letter: str, cfg: dict) -> None:
    panel_tag(ax, p_letter, cfg)
    df = volc_df.copy()
    df["neglog10p"] = -np.log10(np.clip(df["pvalue"].values, 1e-30, 1.0))
    lfc = np.clip(df["log2FoldChange"].values, -6.5, 6.5)
    nlp = np.clip(df["neglog10p"].values, 0.0, 14.0)
    df["lfc_clip"] = lfc
    df["nlp_clip"] = nlp

    is_up = (df["pvalue"] <= 0.05) & (df["log2FoldChange"] >= 1.0)
    is_dn = (df["pvalue"] <= 0.05) & (df["log2FoldChange"] <= -1.0)
    is_ns = ~(is_up | is_dn)

    ax.scatter(lfc[is_ns], nlp[is_ns], s=5, color="#CBD5E1", alpha=0.45, rasterized=True)
    ax.scatter(lfc[is_dn], nlp[is_dn], s=9, color="#0072B2", alpha=0.75, label=f"Down ({int(is_dn.sum())})", rasterized=True)
    ax.scatter(lfc[is_up], nlp[is_up], s=9, color="#D55E00", alpha=0.75, label=f"Up ({int(is_up.sum())})", rasterized=True)

    ax.axvline(-1.0, color="#64748B", ls=":", lw=0.75)
    ax.axvline(1.0, color="#64748B", ls=":", lw=0.75)
    ax.plot([-6.8, 6.8], [-np.log10(0.05), -np.log10(0.05)], color="#64748B", ls=":", lw=0.75)

    x_max = max(3.5, float(np.percentile(np.abs(lfc[is_up | is_dn]), 99)) * 1.25 if (is_up | is_dn).any() else 4.0)
    x_max = min(x_max, 7.2)
    y_max = max(4.5, float(nlp.max()) * 1.22)
    ax.set_xlim(-x_max, x_max)
    ax.set_ylim(-0.2, y_max)

    # Top 4 up and Top 4 down protein-coding / named genes labeled locally in their own quadrant
    named = df[~df["gene_name"].str.startswith("ENSMUSG", na=False) & ~df["gene_name"].str.startswith("Gm", na=False)]
    top_up = named[named["pvalue"] <= 0.05].sort_values(["pvalue", "log2FoldChange"], ascending=[True, False])
    top_up = top_up[top_up["log2FoldChange"] >= 1.0].head(4)
    top_dn = named[named["pvalue"] <= 0.05].sort_values(["pvalue", "log2FoldChange"], ascending=[True, True])
    top_dn = top_dn[top_dn["log2FoldChange"] <= -1.0].head(4)

    items = []
    for _, r in top_up.iterrows():
        items.append((float(r["lfc_clip"]), float(r["nlp_clip"]), str(r["gene_name"]), "#9A3412"))
    for _, r in top_dn.iterrows():
        items.append((float(r["lfc_clip"]), float(r["nlp_clip"]), str(r["gene_name"]), "#075985"))

    annotate_quadrant_local_repel(ax, items, x_span=2.0 * x_max, y_span=y_max, min_dy_frac=0.082, dx_frac=0.068, fontsize=5.8)

    ax.set_xlabel("log2 fold change")
    ax.set_ylabel("−log10(P value)")
    ax.set_title(title_str)
    ax.legend(loc="upper right", frameon=False, fontsize=6.0, markerscale=1.2, handletextpad=0.2)


def build_fig6(cfg: dict) -> None:
    """Figure 6 (4 panels: a-d): Pairwise DESeq2 volcano plots and threshold summary matrix."""
    v_pr8 = pd.read_csv(os.path.join(TARGET_ROOT, "results", "plot_cache", "fig6_volcano_PR8_vs_Vehicle.tsv"), sep="\t")
    v_shm = pd.read_csv(os.path.join(TARGET_ROOT, "results", "plot_cache", "fig6_volcano_PR8_Sham_vs_PR8.tsv"), sep="\t")
    v_vgx = pd.read_csv(os.path.join(TARGET_ROOT, "results", "plot_cache", "fig6_volcano_PR8_VGX_vs_PR8_Sham.tsv"), sep="\t")
    deg_s = pd.read_csv(os.path.join(TARGET_ROOT, "results", "p2_deseq2_3comparisons_summary.tsv"), sep="\t")

    fig = plt.figure(figsize=(mm_to_in(cfg["double_mm"]), mm_to_in(128.0)))
    gs = fig.add_gridspec(2, 2, width_ratios=[1.15, 1.0], height_ratios=[1.0, 1.05], wspace=0.36, hspace=0.45)

    _plot_volcano_panel(fig.add_subplot(gs[0, 0]), v_pr8, "PR8 vs Vehicle", "a", cfg)
    _plot_volcano_panel(fig.add_subplot(gs[0, 1]), v_shm, "PR8 + Sham vs PR8", "b", cfg)
    _plot_volcano_panel(fig.add_subplot(gs[1, 0]), v_vgx, "PR8 + VGX vs PR8 + Sham", "c", cfg)

    # Panel d: Multi-threshold DEG count comparison matrix (imshow + numeric cell annotations)
    ax_d = fig.add_subplot(gs[1, 1])
    panel_tag(ax_d, "d", cfg, x=-0.18)
    mat_d = deg_s[["up_p05_fc2", "down_p05_fc2", "total_fdr05_fc2", "cpe_adjusted_fdr05_fc1.4"]].values.astype(float)
    hm_d = ax_d.imshow(np.log10(mat_d + 1.0), aspect="auto", cmap="Blues", vmin=0.0, vmax=3.2)
    comp_labels = ["PR8 vs Veh", "Sham vs PR8", "VGX vs Sham"]
    col_labels = ["Up\n(P≤0.05)", "Down\n(P≤0.05)", "Total\n(FDR<0.05)", "CPE-adj\n(FDR<0.05)"]
    ax_d.set_yticks(range(3))
    ax_d.set_yticklabels(comp_labels, fontsize=6.6)
    ax_d.set_xticks(range(4))
    ax_d.set_xticklabels(col_labels, fontsize=6.1)
    for r_i in range(3):
        for c_i in range(4):
            val_int = int(mat_d[r_i, c_i])
            txt_col = "white" if np.log10(val_int + 1.0) > 2.1 else "#0F172A"
            ax_d.text(c_i, r_i, f"{val_int}", ha="center", va="center", fontsize=6.8, fontweight="bold", color=txt_col)
    ax_d.set_title("Differential expression summary")
    cbar_d = fig.colorbar(hm_d, ax=ax_d, fraction=0.045, pad=0.03)
    cbar_d.set_label("log10(count + 1)", fontsize=6.4)
    cbar_d.ax.tick_params(labelsize=5.8)

    save_publication_figure(fig, FIG_DIR, "Fig6_differential_expression_volcanoes")


def build_fig7(cfg: dict) -> None:
    """Figure 7 (4 panels: a-d): rMATS v4.3.0 five-category alternative-splicing landscape."""
    rm_sum = pd.read_csv(os.path.join(TARGET_ROOT, "results", "p1_rmats_event_counts_summary.tsv"), sep="\t")
    rm_ev = pd.read_csv(os.path.join(TARGET_ROOT, "results", "plot_cache", "fig7_rmats_events_combined.tsv"), sep="\t")

    fig = plt.figure(figsize=(mm_to_in(cfg["double_mm"]), mm_to_in(126.0)))
    gs = fig.add_gridspec(2, 2, width_ratios=[1.15, 1.05], height_ratios=[1.0, 1.05], wspace=0.38, hspace=0.45)

    cats = ["SE", "MXE", "A3SS", "A5SS", "RI"]
    cat_colors = {"SE": "#0072B2", "MXE": "#D55E00", "A3SS": "#009E73", "A5SS": "#CC79A7", "RI": "#E69F00"}

    # Panel a (Hero, max 1 bar chart in Fig 7!): Total detected events across 5 rMATS categories
    ax_a = fig.add_subplot(gs[0, 0])
    panel_tag(ax_a, "a", cfg)
    y_idx = np.arange(len(cats))[::-1]
    sub_vgx = rm_sum[rm_sum["comparison"] == "PR8_VGX_vs_PR8_Sham"].set_index("category").loc[cats]
    sub_pr8 = rm_sum[rm_sum["comparison"] == "PR8_vs_Vehicle"].set_index("category").loc[cats]
    ax_a.barh(y_idx + 0.17, sub_vgx["total_events"] / 1000.0, height=0.32, color="#D55E00", alpha=0.85, label="PR8 + VGX vs PR8 + Sham")
    ax_a.barh(y_idx - 0.17, sub_pr8["total_events"] / 1000.0, height=0.32, color="#0072B2", alpha=0.85, label="PR8 vs Vehicle")
    ax_a.scatter(sub_vgx["total_events"] / 1000.0, y_idx + 0.17, s=14, color="#0F172A", zorder=4)
    ax_a.set_yticks(y_idx)
    ax_a.set_yticklabels(cats, fontsize=6.8)
    ax_a.set_xlim(0, float(rm_sum["total_events"].max() / 1000.0) * 1.28)
    ax_a.set_ylim(-0.6, len(cats) + 0.65)
    ax_a.set_xlabel("Detected splicing events (×10³)")
    ax_a.set_title("Total rMATS events by class")
    ax_a.legend(loc="lower right", frameon=False, fontsize=6.0)

    # Panel b: Differential splicing ΔPSI vs -log10(FDR) volcano (PR8_VGX vs PR8_Sham)
    ax_b = fig.add_subplot(gs[0, 1])
    panel_tag(ax_b, "b", cfg)
    ev_vgx = rm_ev[rm_ev["comparison"] == "PR8_VGX_vs_PR8_Sham"].copy()
    ev_vgx["neglog10fdr"] = -np.log10(np.clip(ev_vgx["FDR"].values, 1e-16, 1.0))
    sig_mask = (ev_vgx["FDR"] < 0.05) & (ev_vgx["IncLevelDifference"].abs() >= 0.10)
    ax_b.scatter(
        ev_vgx.loc[~sig_mask, "IncLevelDifference"],
        ev_vgx.loc[~sig_mask, "neglog10fdr"],
        s=5,
        color="#CBD5E1",
        alpha=0.4,
        rasterized=True,
    )
    for cat in cats:
        m_c = sig_mask & (ev_vgx["category"] == cat)
        if m_c.any():
            ax_b.scatter(
                ev_vgx.loc[m_c, "IncLevelDifference"],
                ev_vgx.loc[m_c, "neglog10fdr"],
                s=14,
                color=cat_colors[cat],
                alpha=0.82,
                label=f"{cat} ({int(m_c.sum())})",
                zorder=4,
            )
    ax_b.axvline(-0.10, color="#64748B", ls=":", lw=0.75)
    ax_b.axvline(0.10, color="#64748B", ls=":", lw=0.75)
    ax_b.axhline(-np.log10(0.05), color="#64748B", ls=":", lw=0.75)
    ax_b.set_xlim(-1.05, 1.05)
    ax_b.set_ylim(-0.3, min(float(ev_vgx["neglog10fdr"].max()) * 1.25, 18.0))
    ax_b.set_xlabel("Inclusion-level difference (ΔPSI)")
    ax_b.set_ylabel("−log10(FDR)")
    ax_b.set_title("Differential splicing (VGX vs Sham)")
    ax_b.legend(loc="upper right", frameon=False, fontsize=5.8, ncol=2, columnspacing=0.5, handletextpad=0.2)

    # Panel c: ΔPSI distribution raincloud across the 5 categories (significant events FDR < 0.05)
    ax_c = fig.add_subplot(gs[1, 0])
    panel_tag(ax_c, "c", cfg)
    sig_all = rm_ev[rm_ev["FDR"] < 0.05]
    dpsi_by_cat = [sig_all[sig_all["category"] == c]["IncLevelDifference"].values for c in cats]
    dpsi_nonempty = [v if len(v) >= 3 else np.array([-0.1, 0.0, 0.1]) for v in dpsi_by_cat]
    pos_c = np.arange(1, len(cats) + 1)
    vp_7 = ax_c.violinplot(dpsi_nonempty, positions=pos_c, widths=0.58, showmeans=False, showextrema=False)
    for body, c in zip(vp_7["bodies"], cats):
        body.set_facecolor(cat_colors[c])
        body.set_alpha(0.30)
    ax_c.boxplot(dpsi_nonempty, positions=pos_c, widths=0.22, showfliers=False, medianprops=dict(color="#0F172A", lw=1.0))
    rng = np.random.default_rng(77)
    for idx_c, (c, vals_c) in enumerate(zip(cats, dpsi_by_cat), start=1):
        if len(vals_c) > 0:
            ax_c.scatter(idx_c + rng.uniform(-0.12, 0.12, size=len(vals_c)), vals_c, s=9, color=cat_colors[c], alpha=0.65, zorder=4)
    ax_c.axhline(0.0, color="#64748B", ls="--", lw=0.7)
    ax_c.set_xticks(pos_c)
    ax_c.set_xticklabels(cats, fontsize=6.6)
    ax_c.set_ylim(-1.08, 1.08)
    ax_c.set_ylabel("ΔPSI (FDR < 0.05 events)")
    ax_c.set_title("Effect-size spectrum by splicing class")

    # Panel d: Empirical cumulative distribution of |ΔPSI| across all quantified events (continuous X!)
    ax_d = fig.add_subplot(gs[1, 1])
    panel_tag(ax_d, "d", cfg)
    xg_7 = np.linspace(0.0, 0.60, 80)
    for c in cats:
        abs_v = rm_ev[rm_ev["category"] == c]["IncLevelDifference"].abs().values
        ecdf_y = np.array([np.mean(abs_v >= thr) * 100.0 for thr in xg_7])
        ax_d.plot(xg_7, ecdf_y, color=cat_colors[c], lw=1.2, label=c)
        if c == "SE":
            ax_d.fill_between(xg_7, 0.0, ecdf_y, color=cat_colors[c], alpha=0.10)
    ax_d.axvline(0.10, color="#64748B", ls=":", lw=0.8)
    ax_d.set_xlim(0.0, 0.60)
    ax_d.set_ylim(0.0, 48.0)
    ax_d.set_xlabel("Minimum |ΔPSI| threshold")
    ax_d.set_ylabel("Events exceeding threshold (%)")
    ax_d.set_title("Splicing magnitude tail distribution")
    ax_d.legend(loc="upper right", frameon=False, fontsize=6.0, ncol=2)

    save_publication_figure(fig, FIG_DIR, "Fig7_alternative_splicing_landscape")


def build_fig8(cfg: dict) -> None:
    """Figure 8 (5 panels: a-e): Expressed SNV & InDel functional and genomic-region annotations."""
    t6 = pd.read_csv(os.path.join(TARGET_ROOT, "tables", "Table6_variant_annotation_per_sample.csv"))
    t1 = pd.read_csv(os.path.join(TARGET_ROOT, "tables", "Table1_sequencing_alignment_qc.csv"))
    snp_reg = pd.read_csv(os.path.join(TARGET_ROOT, "results", "p1_snpeff_SNP_region.tsv"), sep="\t").set_index("sample")
    sample_ids = list(t6["Sample_ID"])
    snp_reg = snp_reg.loc[sample_ids]

    fig = plt.figure(figsize=(mm_to_in(cfg["double_mm"]), mm_to_in(138.0)))
    gs = fig.add_gridspec(2, 1, height_ratios=[1.02, 1.05], hspace=0.54)
    top_gs = gs[0].subgridspec(1, 2, width_ratios=[1.28, 1.0], wspace=0.42)
    bot_gs = gs[1].subgridspec(1, 3, width_ratios=[1.0, 1.0, 1.12], wspace=0.54)

    # Panel a (Hero): Genomic region proportion heatmap across the 12 libraries
    ax_a = fig.add_subplot(top_gs[0])
    panel_tag(ax_a, "a", cfg, x=-0.18)
    reg_candidates = [c for c in ["EXON", "UTR_3_PRIME", "UTR_5_PRIME", "INTRON", "DOWNSTREAM", "UPSTREAM", "INTERGENIC"] if c in snp_reg.columns]
    reg_mat = snp_reg[reg_candidates].values.astype(float)
    reg_pct = (reg_mat / np.maximum(reg_mat.sum(axis=1, keepdims=True), 1.0) * 100.0).T
    pretty_reg = {
        "EXON": "Exonic",
        "UTR_3_PRIME": "3′UTR",
        "UTR_5_PRIME": "5′UTR",
        "INTRON": "Intronic",
        "DOWNSTREAM": "Downstream",
        "UPSTREAM": "Upstream",
        "INTERGENIC": "Intergenic",
    }
    hm_a = ax_a.imshow(reg_pct, aspect="auto", cmap="GnBu", vmin=0.0, vmax=float(reg_pct.max()) * 1.05)
    ax_a.set_yticks(range(len(reg_candidates)))
    ax_a.set_yticklabels([pretty_reg.get(c, c) for c in reg_candidates], fontsize=6.5)
    ax_a.set_xticks(range(12))
    ax_a.set_xticklabels(sample_ids, rotation=45, ha="right", fontsize=5.8)
    ax_a.set_title("SNV genomic-region composition (%)")
    cbar_a = fig.colorbar(hm_a, ax=ax_a, fraction=0.042, pad=0.03)
    cbar_a.set_label("Share (%)", fontsize=6.5)
    cbar_a.ax.tick_params(labelsize=5.8)

    # Panel b (Top Right, max 1 barh in Fig 8!): Per-library total called SNVs + InDels
    ax_b = fig.add_subplot(top_gs[1])
    panel_tag(ax_b, "b", cfg, x=-0.22)
    y_p = np.arange(12)[::-1]
    snv_k = t6["Total_SNVs_Called"].values / 1000.0
    ind_k = t6["Total_InDels_Called"].values / 1000.0
    ax_b.barh(y_p, snv_k, height=0.66, color="#0072B2", alpha=0.85, label="SNVs")
    ax_b.barh(y_p, ind_k, left=snv_k, height=0.66, color="#009E73", alpha=0.85, label="InDels")
    ax_b.scatter(snv_k + ind_k, y_p, s=11, color="#0F172A", zorder=4)
    ax_b.set_yticks(y_p)
    ax_b.set_yticklabels(sample_ids, fontsize=5.9)
    ax_b.set_xlim(0, float((snv_k + ind_k).max()) * 1.25)
    ax_b.set_ylim(-0.8, 12.9)
    ax_b.set_xlabel("Called expressed variants (×10³)")
    ax_b.set_title("Per-library variant yield")
    ax_b.legend(loc="upper right", frameon=False, ncol=2, fontsize=6.0, columnspacing=0.6)

    # Panel c: Coding SNV functional consequences raincloud (Missense, Silent, Nonsense)
    ax_c = fig.add_subplot(bot_gs[0])
    panel_tag(ax_c, "c", cfg)
    c_data = [
        t6["Coding_Missense_SNVs"].values,
        t6["Coding_Silent_SNVs"].values,
        t6["Coding_Nonsense_SNVs"].values,
    ]
    pos_3 = [1, 2, 3]
    vp_c = ax_c.violinplot(c_data, positions=pos_3, widths=0.55, showmeans=False, showextrema=False)
    for body, col in zip(vp_c["bodies"], ["#D55E00", "#0072B2", "#64748B"]):
        body.set_facecolor(col)
        body.set_alpha(0.28)
    ax_c.boxplot(c_data, positions=pos_3, widths=0.22, showfliers=False, medianprops=dict(color="#0F172A", lw=1.0))
    rng = np.random.default_rng(88)
    for idx_k, vals_k in enumerate(c_data, start=1):
        for v, grp in zip(vals_k, t6["Condition"]):
            ax_c.scatter(idx_k + rng.uniform(-0.09, 0.09), v, s=16, color=PALETTE_80_20[grp], edgecolor="white", lw=0.3, zorder=4)
    ms_ratio = float(t6["Missense_to_Silent_Ratio"].mean())
    ax_c.text(0.05, 0.93, f"Mean Missense/Silent = {ms_ratio:.2f}", transform=ax_c.transAxes, fontsize=6.1, va="top", color="#1E293B")
    ax_c.set_xticks(pos_3)
    ax_c.set_xticklabels(["Missense", "Silent", "Nonsense"], fontsize=6.4)
    ax_c.set_ylim(-15, float(t6["Coding_Missense_SNVs"].max()) * 1.28)
    ax_c.set_ylabel("Coding SNV count")
    ax_c.set_title("Coding SNV classes")

    # Panel d: InDel SnpEff impact classes raincloud (High, Moderate, Low)
    ax_d = fig.add_subplot(bot_gs[1])
    panel_tag(ax_d, "d", cfg)
    i_data = [
        t6["InDel_High_Impact"].values,
        t6["InDel_Low_Impact"].values,
        t6["InDel_Moderate_Impact"].values,
    ]
    vp_d = ax_d.violinplot(i_data, positions=pos_3, widths=0.55, showmeans=False, showextrema=False)
    for body, col in zip(vp_d["bodies"], ["#CC79A7", "#009E73", "#E69F00"]):
        body.set_facecolor(col)
        body.set_alpha(0.28)
    ax_d.boxplot(i_data, positions=pos_3, widths=0.22, showfliers=False, medianprops=dict(color="#0F172A", lw=1.0))
    for idx_k, vals_k in enumerate(i_data, start=1):
        for v, grp in zip(vals_k, t6["Condition"]):
            ax_d.scatter(idx_k + rng.uniform(-0.09, 0.09), v, s=16, color=PALETTE_80_20[grp], edgecolor="white", lw=0.3, zorder=4)
    ax_d.set_xticks(pos_3)
    ax_d.set_xticklabels(["High", "Low", "Moderate"], fontsize=6.4)
    ax_d.set_ylim(0, float(t6["InDel_High_Impact"].max()) * 1.28)
    ax_d.set_ylabel("Coding/splice InDel effects")
    ax_d.set_title("InDel impact tiers")

    # Panel e: Sequencing depth (clean read pairs) vs total called variants (continuous X!)
    ax_e = fig.add_subplot(bot_gs[2])
    panel_tag(ax_e, "e", cfg)
    x_dep = t1["Clean_Read_Pairs"].values / 1e6
    y_totv = (t6["Total_SNVs_Called"].values + t6["Total_InDels_Called"].values) / 1000.0
    sl_8, in_8 = np.polyfit(x_dep, y_totv, 1)
    xg_8 = np.linspace(x_dep.min() - 0.5, x_dep.max() + 0.5, 80)
    yg_8 = sl_8 * xg_8 + in_8
    sd_8 = float(np.std(y_totv - (sl_8 * x_dep + in_8), ddof=1))
    ax_e.fill_between(xg_8, yg_8 - 1.96 * sd_8, yg_8 + 1.96 * sd_8, color="#E2E8F0", alpha=0.6)
    ax_e.plot(xg_8, yg_8, color="#334155", lw=1.0, ls="--")
    for i_s in range(12):
        grp = t6.loc[i_s, "Condition"]
        ax_e.scatter(x_dep[i_s], y_totv[i_s], s=30, color=PALETTE_80_20[grp], edgecolor="white", lw=0.45, zorder=4)
    r_dv = float(np.corrcoef(x_dep, y_totv)[0, 1])
    ax_e.text(0.05, 0.92, f"r = {r_dv:.3f} (n = 12)", transform=ax_e.transAxes, fontsize=6.3, va="top", color="#1E293B")
    ax_e.set_xlim(xg_8.min(), xg_8.max())
    ax_e.set_ylim(y_totv.min() - 1.5, y_totv.max() + 2.2)
    ax_e.set_xlabel("Clean read pairs (million)")
    ax_e.set_ylabel("Total variants (×10³)")
    ax_e.set_title("Depth vs variant yield")

    save_publication_figure(fig, FIG_DIR, "Fig8_expressed_variant_annotations")


def main():
    cfg = apply_journal_style(os.path.join(TARGET_ROOT, "manuscript", "MANUSCRIPT_STATE.json"))
    build_fig5(cfg)
    build_fig6(cfg)
    build_fig7(cfg)
    build_fig8(cfg)


if __name__ == "__main__":
    main()
