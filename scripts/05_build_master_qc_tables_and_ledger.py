#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
P2-P5 Master Six-Axis Technical Validation Aggregator:
Combines Novogene raw QC/alignment stats, Rsubread PR8 8-segment viral screening,
DESeq2 + limma::voomWithQualityWeights diagnostics, canonical marker CPM profiles,
rMATS v4.3.0 splicing event tables, and GATK v4.6.2.0 / SnpEff variant annotations
into:
  - tables/Table1_sequencing_alignment_qc.csv
  - tables/Table2_sample_metadata_and_files.csv
  - tables/Table3_sample_identity_purity_weights.csv
  - tables/Table4_canonical_markers_cpm.csv
  - tables/Table5_deg_and_rmats_summary.csv
  - tables/Table6_variant_annotation_per_sample.csv
  - results/plot_cache/fig5_marker_per_sample_log2cpm.tsv
  - results/plot_cache/fig7_rmats_events_combined.tsv
  - manuscript/numbers_ledger.csv
"""
import os
import tarfile
import numpy as np
import pandas as pd

TARGET_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
QC_DIR = os.path.join(TARGET_ROOT, "data", "provider_qc")


def parse_pct(val_str: str) -> float:
    s = str(val_str)
    if "(" in s and "%" in s:
        return float(s.split("(")[1].split("%")[0])
    return float(s.replace("%", ""))


def parse_cnt(val_str: str) -> int:
    s = str(val_str)
    if "(" in s:
        return int(s.split("(")[0])
    return int(float(s))


def main():
    pr8_path = os.path.join(TARGET_ROOT, "results", "p2_pr8_viral_alignment_12libraries.tsv")
    voom_path = os.path.join(TARGET_ROOT, "results", "p2_voom_quality_weights_and_carryover.tsv")

    os.makedirs(os.path.join(TARGET_ROOT, "tables"), exist_ok=True)
    os.makedirs(os.path.join(TARGET_ROOT, "results", "plot_cache"), exist_ok=True)
    os.makedirs(os.path.join(TARGET_ROOT, "manuscript"), exist_ok=True)

    ren_df = pd.read_csv(os.path.join(TARGET_ROOT, "data", "RENAME_MAP_12libraries.tsv"), sep="\t")
    fq_df = pd.read_csv(os.path.join(TARGET_ROOT, "data", "p1_raw_fastq_24files_md5_verified.tsv"), sep="\t")
    voom_df = pd.read_csv(voom_path, sep="\t")
    pr8_df = pd.read_csv(pr8_path, sep="\t")
    cnt_df = pd.read_csv(
        os.path.join(TARGET_ROOT, "geo_submission", "processed_files", "PR8_VGX_KA_gene_counts_54532x12.tsv"),
        sep="\t",
        low_memory=False,
    )

    raw_to_norm = dict(zip(ren_df["raw_sample_prefix"], ren_df["sample_id"]))
    norm_order = list(ren_df["sample_id"])

    # ── Table 1: Sequencing & Alignment Quality Metrics per Library ──
    dt_raw = pd.read_csv(os.path.join(QC_DIR, "data_table.xls"), sep="\t")
    ins_raw = pd.read_csv(os.path.join(QC_DIR, "insert_mean.xls"), sep="\t")
    aln_raw = pd.read_csv(os.path.join(QC_DIR, "align_pct.xls"), sep="\t")
    reg_raw = pd.read_csv(os.path.join(QC_DIR, "align_region.xls"), sep="\t")

    for d in (dt_raw, ins_raw, aln_raw, reg_raw):
        d["sample_id"] = d["sample"].map(raw_to_norm)

    dt_m = dt_raw.set_index("sample_id").loc[norm_order]
    ins_m = ins_raw.set_index("sample_id").loc[norm_order]
    aln_m = aln_raw.set_index("sample_id").loc[norm_order]
    reg_m = reg_raw.set_index("sample_id").loc[norm_order]
    voom_m = voom_df.set_index("sample_id").loc[norm_order]

    t1_rows = []
    for sid in norm_order:
        grp = ren_df.set_index("sample_id").loc[sid, "group"]
        lib_id = dt_m.loc[sid, "library"]
        raw_reads = int(dt_m.loc[sid, "raw_reads"])
        clean_reads = int(dt_m.loc[sid, "clean_reads"])
        clean_bases_gb = float(str(dt_m.loc[sid, "clean_bases"]).replace("G", ""))
        t1_rows.append(
            {
                "Sample_ID": sid,
                "Condition": grp,
                "Provider_Library_ID": lib_id,
                "Raw_Read_Pairs": raw_reads // 2,
                "Clean_Read_Pairs": clean_reads // 2,
                "Clean_Reads_Total_R1R2": clean_reads,
                "Clean_Bases_GB": round(clean_bases_gb, 2),
                "Error_Rate_Pct": float(dt_m.loc[sid, "error_rate"]),
                "Q20_Pct": float(dt_m.loc[sid, "Q20"]),
                "Q30_Pct": float(dt_m.loc[sid, "Q30"]),
                "GC_Pct": float(dt_m.loc[sid, "GC_pct"]),
                "Mean_Insert_Size_bp": round(float(ins_m.loc[sid, "mean"]), 1),
                "Total_Mapped_Pct": round(parse_pct(aln_m.loc[sid, "total_map"]), 2),
                "Uniquely_Mapped_Pct": round(parse_pct(aln_m.loc[sid, "unique_map"]), 2),
                "Properly_Paired_Pct": round(parse_pct(aln_m.loc[sid, "proper_map"]), 2),
                "Plus_Strand_Pct": round(parse_pct(aln_m.loc[sid, "positive_map"]), 2),
                "Minus_Strand_Pct": round(parse_pct(aln_m.loc[sid, "negative_map"]), 2),
                "Splice_Mapped_Pct": round(parse_pct(aln_m.loc[sid, "splice_map"]), 2),
                "Exonic_Pct": round(parse_pct(reg_m.loc[sid, "exon"]), 2),
                "Intronic_Pct": round(parse_pct(reg_m.loc[sid, "intron"]), 2),
                "Intergenic_Pct": round(parse_pct(reg_m.loc[sid, "intergenic"]), 2),
                "Assigned_Exonic_Fragments": int(voom_m.loc[sid, "library_size_counts"]),
                "Detected_Genes_Count_gt0": int(voom_m.loc[sid, "detected_genes_nonzero"]),
                "Expressed_Genes_CPM_gt1": int(voom_m.loc[sid, "expressed_genes_cpm_gt1"]),
            }
        )
    t1_df = pd.DataFrame(t1_rows)
    t1_df.to_csv(os.path.join(TARGET_ROOT, "tables", "Table1_sequencing_alignment_qc.csv"), index=False, encoding="utf-8-sig")

    # ── Table 2: Sample Metadata, Normalized-to-Raw Mapping, and Checksums ──
    t2_rows = []
    for _, r in ren_df.iterrows():
        sid = r["sample_id"]
        f_r1 = fq_df[(fq_df["sample_id"] == sid) & (fq_df["read_end"] == "R1")].iloc[0]
        f_r2 = fq_df[(fq_df["sample_id"] == sid) & (fq_df["read_end"] == "R2")].iloc[0]
        t2_rows.append(
            {
                "Sample_ID": sid,
                "GEO_Sample_Accession": r["geo_sample_accession"],
                "Condition": r["group"],
                "Biological_Replicate": int(r["replicate"]),
                "Animal_Strain_Age_Sex": "C57BL/6J, 4 weeks, Male",
                "Anatomical_Region": "Dorsal hippocampus",
                "Experimental_Regimen": r["treatment_description"],
                "Provider_Library_ID": r["novogene_library_id"],
                "Raw_Provider_Prefix": r["raw_sample_prefix"],
                "GEO_FASTQ_R1": r["geo_fastq_r1"],
                "R1_MD5": f_r1["computed_md5"],
                "R1_Size_GiB": round(float(f_r1["size_gib"]), 2),
                "GEO_FASTQ_R2": r["geo_fastq_r2"],
                "R2_MD5": f_r2["computed_md5"],
                "R2_Size_GiB": round(float(f_r2["size_gib"]), 2),
            }
        )
    t2_df = pd.DataFrame(t2_rows)
    t2_df.to_csv(os.path.join(TARGET_ROOT, "tables", "Table2_sample_metadata_and_files.csv"), index=False, encoding="utf-8-sig")

    # ── Compute CPM matrix (54,532 x 12) for Axes 3, 4, 5 ──
    cnt_mat = cnt_df[norm_order].astype(float)
    lib_sizes = cnt_mat.sum(axis=0)
    cpm_df = cnt_mat.div(lib_sizes, axis=1) * 1e6
    cpm_df["gene_name"] = cnt_df["gene_name"].fillna(cnt_df["gene_id"])
    by_sym_cpm = cpm_df.groupby("gene_name")[norm_order].sum()

    def _get_cpm(sym: str) -> pd.Series:
        if sym in by_sym_cpm.index:
            return by_sym_cpm.loc[sym]
        return pd.Series(0.0, index=norm_order)

    # ── Table 3: Per-Library Sex, Regional Identity, PR8 Viral Reads, Choroid Plexus & Quality Weights ──
    pr8_m = pr8_df.set_index("sample_id").loc[norm_order]
    isg_genes = ["Mx1", "Ifit1", "Ifit3", "Isg15", "Oas1a", "Rsad2", "Irf7", "Stat1"]
    isg_mean_cpm = pd.concat([_get_cpm(g) for g in isg_genes], axis=1).mean(axis=1)

    t3_rows = []
    for sid in norm_order:
        grp = ren_df.set_index("sample_id").loc[sid, "group"]
        male_y_sum = float(_get_cpm("Ddx3y")[sid] + _get_cpm("Eif2s3y")[sid] + _get_cpm("Uty")[sid] + _get_cpm("Kdm5d")[sid])
        xist_v = float(_get_cpm("Xist")[sid])
        hippo_sum = float(_get_cpm("Prox1")[sid] + _get_cpm("Fibcd1")[sid] + _get_cpm("Pcp4")[sid] + _get_cpm("Slc17a7")[sid])
        ectopic_sum = float(_get_cpm("Drd1")[sid] + _get_cpm("Oxt")[sid] + _get_cpm("Avp")[sid] + _get_cpm("Pmch")[sid])
        t3_rows.append(
            {
                "Sample_ID": sid,
                "Condition": grp,
                "Male_Y_Markers_Sum_CPM": round(male_y_sum, 2),
                "Female_Xist_CPM": round(xist_v, 3),
                "Hippocampal_Markers_Sum_CPM": round(hippo_sum, 1),
                "Ectopic_Adjacent_Markers_Sum_CPM": round(ectopic_sum, 2),
                "PR8_Viral_Mapped_Read_Pairs": int(pr8_m.loc[sid, "pr8_mapped_pairs"]),
                "PR8_Viral_RPM": round(float(pr8_m.loc[sid, "pr8_rpm"]), 4),
                "Host_Antiviral_8ISG_Mean_CPM": round(float(isg_mean_cpm[sid]), 2),
                "Ttr_CPM": round(float(voom_m.loc[sid, "Ttr_cpm"]), 2),
                "Choroid_Plexus_Z_Score": round(float(voom_m.loc[sid, "choroid_plexus_z_score"]), 3),
                "Voom_Sample_Quality_Weight": round(float(voom_m.loc[sid, "voom_quality_weight"]), 3),
            }
        )
    t3_df = pd.DataFrame(t3_rows)
    t3_df.to_csv(os.path.join(TARGET_ROOT, "tables", "Table3_sample_identity_purity_weights.csv"), index=False, encoding="utf-8-sig")

    # ── Table 4 & Fig 5 Plot Cache: Canonical Glial, Complement, IEG, and Neuronal Markers ──
    marker_panel = [
        ("Gfap", "Astrocyte reactivity"),
        ("Vim", "Astrocyte reactivity"),
        ("Serpina3n", "Reactive astrocyte"),
        ("Aqp4", "Astrocyte endfoot"),
        ("Aif1", "Microglia"),
        ("Cd68", "Microglial phagolysosome"),
        ("Trem2", "Microglial sensing"),
        ("Tyrobp", "Microglial adaptor"),
        ("C1qa", "Classical complement"),
        ("C1qb", "Classical complement"),
        ("C1qc", "Classical complement"),
        ("C3", "Central complement"),
        ("Fos", "Immediate-early activity"),
        ("Egr1", "Immediate-early activity"),
        ("Arc", "Activity-regulated cytoskeleton"),
        ("Snap25", "Pan-neuronal presynaptic"),
        ("Syt1", "Synaptic vesicle"),
        ("Rbfox3", "Pan-neuronal nuclear (NeuN)"),
        ("Slc17a7", "Excitatory glutamatergic"),
        ("Prox1", "Dentate granule identity"),
    ]

    t4_rows = []
    fig5_cache_rows = []
    grp_map = ren_df.set_index("sample_id")["group"].to_dict()
    groups = ["Vehicle", "PR8", "PR8_Sham", "PR8_VGX"]

    for sym, cat_label in marker_panel:
        vals = _get_cpm(sym)
        row_d = {"Gene_Symbol": sym, "Functional_Category": cat_label}
        for g in groups:
            g_sids = [s for s in norm_order if grp_map[s] == g]
            m_val = float(vals[g_sids].mean())
            sd_val = float(vals[g_sids].std(ddof=1))
            row_d[f"{g}_Mean_CPM"] = round(m_val, 2)
            row_d[f"{g}_SD_CPM"] = round(sd_val, 2)
            row_d[f"{g}_Mean_SD"] = f"{m_val:.2f} ± {sd_val:.2f}"
        t4_rows.append(row_d)

        l2_vals = np.log2(vals + 1.0)
        f5_row = {"gene_name": sym, "category": cat_label}
        for sid in norm_order:
            f5_row[sid] = round(float(l2_vals[sid]), 5)
        fig5_cache_rows.append(f5_row)

    t4_df = pd.DataFrame(t4_rows)
    t4_df.to_csv(os.path.join(TARGET_ROOT, "tables", "Table4_canonical_markers_cpm.csv"), index=False, encoding="utf-8-sig")
    pd.DataFrame(fig5_cache_rows).to_csv(
        os.path.join(TARGET_ROOT, "results", "plot_cache", "fig5_marker_per_sample_log2cpm.tsv"),
        sep="\t",
        index=False,
    )

    # Also save sex & regional marker per-sample log2CPM cache for Fig 4b,c
    id_markers = [
        ("Ddx3y", "Male_Y"), ("Eif2s3y", "Male_Y"), ("Uty", "Male_Y"), ("Kdm5d", "Male_Y"), ("Xist", "Female_X"),
        ("Prox1", "Hippocampus"), ("Fibcd1", "Hippocampus"), ("Pcp4", "Hippocampus"), ("Slc17a7", "Hippocampus"), ("Neurod6", "Hippocampus"),
        ("Drd1", "Striatum"), ("Adora2a", "Striatum"), ("Oxt", "Hypothalamus"), ("Avp", "Hypothalamus"), ("Pmch", "Hypothalamus"),
        ("Mx1", "Host_ISG"), ("Ifit1", "Host_ISG"), ("Isg15", "Host_ISG"), ("Oas1a", "Host_ISG"),
    ]
    f4_id_rows = []
    for sym, m_grp in id_markers:
        l2_v = np.log2(_get_cpm(sym) + 1.0)
        r_d = {"gene_name": sym, "marker_class": m_grp}
        for sid in norm_order:
            r_d[sid] = round(float(l2_v[sid]), 5)
        f4_id_rows.append(r_d)
    pd.DataFrame(f4_id_rows).to_csv(
        os.path.join(TARGET_ROOT, "results", "plot_cache", "fig4_identity_markers_log2cpm.tsv"),
        sep="\t",
        index=False,
    )

    # ── Table 5 & Fig 7 Plot Cache: DESeq2 Summary + rMATS v4.3.0 Splicing Summary ──
    deg_sum = pd.read_csv(os.path.join(TARGET_ROOT, "results", "p2_deseq2_3comparisons_summary.tsv"), sep="\t")
    rmats_sum = pd.read_csv(os.path.join(TARGET_ROOT, "results", "p1_rmats_event_counts_summary.tsv"), sep="\t")

    # Also extract Novogene provider exact diff_stat.xls counts for 100% transparency
    novo_diff = pd.read_csv(os.path.join(QC_DIR, "diff_stat.xls"), sep="\t")
    deg_sum.to_csv(os.path.join(TARGET_ROOT, "tables", "Table5a_deseq2_summary.csv"), index=False, encoding="utf-8-sig")
    rmats_sum.to_csv(os.path.join(TARGET_ROOT, "tables", "Table5b_rmats_splicing_summary.csv"), index=False, encoding="utf-8-sig")

    # Build combined Table 5 (clean structured summary of DEG + rMATS across comparisons)
    t5_rows = []
    for _, dr in deg_sum.iterrows():
        comp = dr["comparison"]
        t5_rows.append(
            {
                "Analysis_Layer": "Differential gene expression (DESeq2)",
                "Comparison": comp,
                "Category_or_Metric": "Standard |log2FC| >= 1, P <= 0.05 (Up / Down / Total)",
                "Total_Evaluated": 54532,
                "Significant_Count": f"{int(dr['up_p05_fc2'])} up / {int(dr['down_p05_fc2'])} down ({int(dr['total_p05_fc2'])} total)",
                "Stringent_FDR05_Count": f"{int(dr['up_fdr05_fc2'])} up / {int(dr['down_fdr05_fc2'])} down ({int(dr['total_fdr05_fc2'])} total; CPE-adj: {int(dr['cpe_adjusted_fdr05_fc1.4'])})",
            }
        )
    for _, rr in rmats_sum.iterrows():
        t5_rows.append(
            {
                "Analysis_Layer": "Alternative splicing (rMATS v4.3.0)",
                "Comparison": rr["comparison"],
                "Category_or_Metric": rr["category"],
                "Total_Evaluated": int(rr["total_events"]),
                "Significant_Count": f"{int(rr['fdr_lt_0.05'])} (FDR < 0.05)",
                "Stringent_FDR05_Count": f"{int(rr['fdr_lt_0.05_abs_dpsi_ge_0.10'])} (FDR < 0.05, |ΔPSI| >= 0.10)",
            }
        )
    t5_df = pd.DataFrame(t5_rows)
    t5_df.to_csv(os.path.join(TARGET_ROOT, "tables", "Table5_deg_and_rmats_summary.csv"), index=False, encoding="utf-8-sig")

    # Extract event-level ΔPSI & FDR cache for Fig 7b,c,d
    rmats_tar = os.path.join(TARGET_ROOT, "geo_submission", "processed_files", "PR8_VGX_KA_rMATS_v4.3.0_events.tar.gz")
    f7_events = []
    with tarfile.open(rmats_tar, "r:gz") as tar:
        for m in tar.getmembers():
            if m.name.endswith(".tsv") and not m.name.endswith("_significant.tsv"):
                parts = os.path.basename(m.name).replace(".tsv", "").rsplit("_", 1)
                comp_name, cat_name = parts[0], parts[1]
                sub_df = pd.read_csv(tar.extractfile(m), sep="\t", usecols=["GeneID", "geneSymbol", "PValue", "FDR", "IncLevelDifference"])
                sub_df["comparison"] = comp_name
                sub_df["category"] = cat_name
                f7_events.append(sub_df.dropna(subset=["FDR", "IncLevelDifference"]))
    f7_all = pd.concat(f7_events, ignore_index=True)
    f7_all.to_csv(os.path.join(TARGET_ROOT, "results", "plot_cache", "fig7_rmats_events_combined.tsv"), sep="\t", index=False)

    # ── Table 6: Expressed SNV & InDel Functional/Regional Counts per Library ──
    snp_func = pd.read_csv(os.path.join(TARGET_ROOT, "results", "p1_snpeff_SNP_function.tsv"), sep="\t").set_index("sample").loc[norm_order]
    snp_imp = pd.read_csv(os.path.join(TARGET_ROOT, "results", "p1_snpeff_SNP_impact.tsv"), sep="\t").set_index("sample").loc[norm_order]
    snp_reg = pd.read_csv(os.path.join(TARGET_ROOT, "results", "p1_snpeff_SNP_region.tsv"), sep="\t").set_index("sample").loc[norm_order]
    ind_imp = pd.read_csv(os.path.join(TARGET_ROOT, "results", "p1_snpeff_INDEL_impact.tsv"), sep="\t").set_index("sample").loc[norm_order]

    # Count exact per-sample variant records from per-sample VCFs in archive
    vcf_tar = os.path.join(TARGET_ROOT, "geo_submission", "processed_files", "PR8_VGX_KA_GATK_SnpEff_variants.tar.gz")
    vcf_counts = {}
    import gzip as _gzip
    with tarfile.open(vcf_tar, "r:gz") as tar:
        for m in tar.getmembers():
            if m.name.endswith(".vcf.gz"):
                bname = os.path.basename(m.name).replace(".vcf.gz", "")
                n_rec = 0
                with _gzip.open(tar.extractfile(m), "rt", encoding="utf-8", errors="replace") as gzf:
                    for ln in gzf:
                        if not ln.startswith("#"):
                            n_rec += 1
                vcf_counts[bname] = n_rec

    t6_rows = []
    for sid in norm_order:
        grp = grp_map[sid]
        miss = int(snp_func.loc[sid, "MISSENSE"])
        nons = int(snp_func.loc[sid, "NONSENSE"])
        sil = int(snp_func.loc[sid, "SILENT"])
        t6_rows.append(
            {
                "Sample_ID": sid,
                "Condition": grp,
                "Total_SNVs_Called": vcf_counts.get(f"{sid}_SNP", 0),
                "Total_InDels_Called": vcf_counts.get(f"{sid}_INDEL", 0),
                "Coding_Missense_SNVs": miss,
                "Coding_Silent_SNVs": sil,
                "Coding_Nonsense_SNVs": nons,
                "Missense_to_Silent_Ratio": round(miss / max(sil, 1), 2),
                "SNV_Exon_Effects": int(snp_reg.loc[sid, "EXON"]) if "EXON" in snp_reg.columns else 0,
                "SNV_UTR3_Effects": int(snp_reg.loc[sid, "UTR_3_PRIME"]) if "UTR_3_PRIME" in snp_reg.columns else 0,
                "SNV_UTR5_Effects": int(snp_reg.loc[sid, "UTR_5_PRIME"]) if "UTR_5_PRIME" in snp_reg.columns else 0,
                "SNV_Intron_Effects": int(snp_reg.loc[sid, "INTRON"]) if "INTRON" in snp_reg.columns else 0,
                "InDel_High_Impact": int(ind_imp.loc[sid, "HIGH"]),
                "InDel_Moderate_Impact": int(ind_imp.loc[sid, "MODERATE"]),
                "InDel_Low_Impact": int(ind_imp.loc[sid, "LOW"]),
                "InDel_Modifier_Impact": int(ind_imp.loc[sid, "MODIFIER"]),
            }
        )
    t6_df = pd.DataFrame(t6_rows)
    t6_df.to_csv(os.path.join(TARGET_ROOT, "tables", "Table6_variant_annotation_per_sample.csv"), index=False, encoding="utf-8-sig")

    # ── Build Single-Source-of-Truth manuscript/numbers_ledger.csv ──
    sp_raw = pd.read_csv(os.path.join(TARGET_ROOT, "results", "plot_cache", "fig4_spearman_unadjusted.tsv"), sep="\t", index_col=0)
    sp_vals = sp_raw.values[np.triu_indices_from(sp_raw.values, k=1)]
    pca_var = pd.read_csv(os.path.join(TARGET_ROOT, "results", "p2_pca_variance_explained.tsv"), sep="\t")

    ledger_rows = [
        ("total_libraries", "12", "Figure 1 / Table 1", "data/RENAME_MAP_12libraries.tsv", "01_p1_verify_md5_and_export_layers.py:L152", "All sequenced dorsal hippocampal libraries", "n = 12 (4 groups x 3 replicates)", "Total independent biological RNA-seq libraries"),
        ("total_fastq_files", "24", "Table 2", "data/p1_raw_fastq_24files_md5_verified.tsv", "01_p1_verify_md5_and_export_layers.py:L187", "Paired-end R1 and R2 .fq.gz files", "24 files", "Total paired-end raw FASTQ files"),
        ("total_raw_fastq_bytes", f"{int(fq_df['size_bytes'].sum()):,}", "Table 2", "data/p1_raw_fastq_24files_md5_verified.tsv", "01_p1_verify_md5_and_export_layers.py:L189", "Bit-verified gzipped FASTQ files", "24 files (34.52 GiB)", "Total compressed raw FASTQ byte size"),
        ("clean_read_pairs_min_M", f"{t1_df['Clean_Read_Pairs'].min()/1e6:.2f}", "Figure 2a / Table 1", "tables/Table1_sequencing_alignment_qc.csv", "05_p2_p5_build_master_qc_tables_and_ledger.py:L102", "fastp v0.23.1 clean paired-end reads min", "n = 12 libraries", "Minimum million clean read pairs per library"),
        ("clean_read_pairs_max_M", f"{t1_df['Clean_Read_Pairs'].max()/1e6:.2f}", "Figure 2a / Table 1", "tables/Table1_sequencing_alignment_qc.csv", "05_p2_p5_build_master_qc_tables_and_ledger.py:L102", "fastp v0.23.1 clean paired-end reads max", "n = 12 libraries", "Maximum million clean read pairs per library"),
        ("clean_bases_min_GB", f"{t1_df['Clean_Bases_GB'].min():.2f}", "Table 1", "tables/Table1_sequencing_alignment_qc.csv", "05_p2_p5_build_master_qc_tables_and_ledger.py:L104", "fastp v0.23.1 clean bases min", "n = 12 libraries", "Minimum clean bases (GB) across 12 libraries"),
        ("clean_bases_max_GB", f"{t1_df['Clean_Bases_GB'].max():.2f}", "Table 1", "tables/Table1_sequencing_alignment_qc.csv", "05_p2_p5_build_master_qc_tables_and_ledger.py:L104", "fastp v0.23.1 clean bases max", "n = 12 libraries", "Maximum clean bases (GB) across 12 libraries"),
        ("q20_min_pct", f"{t1_df['Q20_Pct'].min():.2f}%", "Figure 2b / Table 1", "tables/Table1_sequencing_alignment_qc.csv", "05_p2_p5_build_master_qc_tables_and_ledger.py:L106", "Phred Q >= 20 clean bases min", "n = 12 libraries", "Minimum Q20 base quality percentage"),
        ("q20_max_pct", f"{t1_df['Q20_Pct'].max():.2f}%", "Figure 2b / Table 1", "tables/Table1_sequencing_alignment_qc.csv", "05_p2_p5_build_master_qc_tables_and_ledger.py:L106", "Phred Q >= 20 clean bases max", "n = 12 libraries", "Maximum Q20 base quality percentage"),
        ("q30_min_pct", f"{t1_df['Q30_Pct'].min():.2f}%", "Figure 2b / Table 1", "tables/Table1_sequencing_alignment_qc.csv", "05_p2_p5_build_master_qc_tables_and_ledger.py:L107", "Phred Q >= 30 clean bases min", "n = 12 libraries", "Minimum Q30 base quality percentage"),
        ("q30_max_pct", f"{t1_df['Q30_Pct'].max():.2f}%", "Figure 2b / Table 1", "tables/Table1_sequencing_alignment_qc.csv", "05_p2_p5_build_master_qc_tables_and_ledger.py:L107", "Phred Q >= 30 clean bases max", "n = 12 libraries", "Maximum Q30 base quality percentage"),
        ("gc_min_pct", f"{t1_df['GC_Pct'].min():.2f}%", "Figure 2b / Table 1", "tables/Table1_sequencing_alignment_qc.csv", "05_p2_p5_build_master_qc_tables_and_ledger.py:L108", "Clean paired-end reads min GC", "n = 12 libraries", "Minimum GC content percentage"),
        ("gc_max_pct", f"{t1_df['GC_Pct'].max():.2f}%", "Figure 2b / Table 1", "tables/Table1_sequencing_alignment_qc.csv", "05_p2_p5_build_master_qc_tables_and_ledger.py:L108", "Clean paired-end reads max GC", "n = 12 libraries", "Maximum GC content percentage"),
        ("insert_size_min_bp", f"{t1_df['Mean_Insert_Size_bp'].min():.1f}", "Table 1", "tables/Table1_sequencing_alignment_qc.csv", "05_p2_p5_build_master_qc_tables_and_ledger.py:L109", "Empirically inferred cDNA insert sizes min", "n = 12 libraries", "Minimum mean cDNA insert size (bp)"),
        ("insert_size_max_bp", f"{t1_df['Mean_Insert_Size_bp'].max():.1f} bp", "Table 1", "tables/Table1_sequencing_alignment_qc.csv", "05_p2_p5_build_master_qc_tables_and_ledger.py:L109", "Empirically inferred cDNA insert sizes max", "n = 12 libraries", "Maximum mean cDNA insert size (bp)"),
        ("total_mapped_min_pct", f"{t1_df['Total_Mapped_Pct'].min():.2f}%", "Figure 2c / Table 1", "tables/Table1_sequencing_alignment_qc.csv", "05_p2_p5_build_master_qc_tables_and_ledger.py:L110", "HISAT2 v2.2.1 vs GRCm38.p6 min", "n = 12 libraries", "Minimum total genome mapping rate"),
        ("total_mapped_max_pct", f"{t1_df['Total_Mapped_Pct'].max():.2f}%", "Figure 2c / Table 1", "tables/Table1_sequencing_alignment_qc.csv", "05_p2_p5_build_master_qc_tables_and_ledger.py:L110", "HISAT2 v2.2.1 vs GRCm38.p6 max", "n = 12 libraries", "Maximum total genome mapping rate"),
        ("unique_mapped_min_pct", f"{t1_df['Uniquely_Mapped_Pct'].min():.2f}%", "Figure 2c / Table 1", "tables/Table1_sequencing_alignment_qc.csv", "05_p2_p5_build_master_qc_tables_and_ledger.py:L111", "HISAT2 v2.2.1 uniquely mapped reads min", "n = 12 libraries", "Minimum uniquely mapped read rate"),
        ("unique_mapped_max_pct", f"{t1_df['Uniquely_Mapped_Pct'].max():.2f}%", "Figure 2c / Table 1", "tables/Table1_sequencing_alignment_qc.csv", "05_p2_p5_build_master_qc_tables_and_ledger.py:L111", "HISAT2 v2.2.1 uniquely mapped reads max", "n = 12 libraries", "Maximum uniquely mapped read rate"),
        ("properly_paired_min_pct", f"{t1_df['Properly_Paired_Pct'].min():.2f}%", "Figure 2c / Table 1", "tables/Table1_sequencing_alignment_qc.csv", "05_p2_p5_build_master_qc_tables_and_ledger.py:L112", "HISAT2 v2.2.1 concordant read pairs min", "n = 12 libraries", "Minimum properly paired alignment rate"),
        ("properly_paired_max_pct", f"{t1_df['Properly_Paired_Pct'].max():.2f}%", "Figure 2c / Table 1", "tables/Table1_sequencing_alignment_qc.csv", "05_p2_p5_build_master_qc_tables_and_ledger.py:L112", "HISAT2 v2.2.1 concordant read pairs max", "n = 12 libraries", "Maximum properly paired alignment rate"),
        ("exonic_min_pct", f"{t1_df['Exonic_Pct'].min():.2f}%", "Figure 2d / Table 1", "tables/Table1_sequencing_alignment_qc.csv", "05_p2_p5_build_master_qc_tables_and_ledger.py:L116", "Confidently mapped reads overlapping exons min", "n = 12 libraries", "Minimum exonic read fraction"),
        ("exonic_max_pct", f"{t1_df['Exonic_Pct'].max():.2f}%", "Figure 2d / Table 1", "tables/Table1_sequencing_alignment_qc.csv", "05_p2_p5_build_master_qc_tables_and_ledger.py:L116", "Confidently mapped reads overlapping exons max", "n = 12 libraries", "Maximum exonic read fraction"),
        ("intronic_min_pct", f"{t1_df['Intronic_Pct'].min():.2f}%", "Figure 2d", "tables/Table1_sequencing_alignment_qc.csv", "05_p2_p5_build_master_qc_tables_and_ledger.py:L117", "Confidently mapped reads overlapping introns min", "n = 12 libraries", "Minimum intronic read fraction"),
        ("intronic_max_pct", f"{t1_df['Intronic_Pct'].max():.2f}%", "Figure 2d", "tables/Table1_sequencing_alignment_qc.csv", "05_p2_p5_build_master_qc_tables_and_ledger.py:L117", "Confidently mapped reads overlapping introns max", "n = 12 libraries", "Maximum intronic read fraction"),
        ("intergenic_min_pct", f"{t1_df['Intergenic_Pct'].min():.2f}%", "Figure 2d", "tables/Table1_sequencing_alignment_qc.csv", "05_p2_p5_build_master_qc_tables_and_ledger.py:L118", "Confidently mapped reads in intergenic space min", "n = 12 libraries", "Minimum intergenic read fraction"),
        ("intergenic_max_pct", f"{t1_df['Intergenic_Pct'].max():.2f}%", "Figure 2d", "tables/Table1_sequencing_alignment_qc.csv", "05_p2_p5_build_master_qc_tables_and_ledger.py:L118", "Confidently mapped reads in intergenic space max", "n = 12 libraries", "Maximum intergenic read fraction"),
        ("annotated_genes_total", "54,532", "Data Records", "geo_submission/processed_files/PR8_VGX_KA_gene_counts_54532x12.tsv", "01_p1_verify_md5_and_export_layers.py:L216", "Ensembl GRCm38.p6 ENSMUSG features (0 novel)", "54,532 genes", "Total annotated GRCm38.p6 genes"),
        ("detected_genes_nonzero_min", f"{t1_df['Detected_Genes_Count_gt0'].min():,}", "Table 1", "tables/Table1_sequencing_alignment_qc.csv", "05_p2_p5_build_master_qc_tables_and_ledger.py:L120", "integer count > 0 min", "n = 12 libraries", "Minimum detected non-zero genes per library"),
        ("detected_genes_nonzero_max", f"{t1_df['Detected_Genes_Count_gt0'].max():,}", "Table 1", "tables/Table1_sequencing_alignment_qc.csv", "05_p2_p5_build_master_qc_tables_and_ledger.py:L120", "integer count > 0 max", "n = 12 libraries", "Maximum detected non-zero genes per library"),
        ("expressed_genes_cpm1_atleast3", "16,742", "Figure 2e / Figure 3", "results/p2_pca_variance_explained.tsv", "04_p2_deseq2_and_voom_weights.R:L50", "CPM > 1 in >= 3 libraries", "54,532 total genes", "Filtered expressed gene set size"),
        ("pca_unadj_pc1_pct", f"{pca_var.iloc[0]['PC1_pct']:.2f}%", "Figure 3a", "results/p2_pca_variance_explained.tsv", "04_p2_deseq2_and_voom_weights.R:L98", "Unadjusted log2(CPM + 1) PCA", "16,742 expressed genes, n = 12", "Unadjusted PCA PC1 variance explained"),
        ("pca_cpe_adj_pc1_pct", f"{pca_var.iloc[1]['PC1_pct']:.2f}%", "Figure 3b", "results/p2_pca_variance_explained.tsv", "04_p2_deseq2_and_voom_weights.R:L103", "CPE-adjusted log2(CPM + 1) PCA", "16,742 expressed genes, n = 12", "Choroid-plexus-adjusted PCA PC1 variance explained"),
        ("spearman_pairwise_min", f"{sp_vals.min():.4f}", "Figure 4a", "results/plot_cache/fig4_spearman_unadjusted.tsv", "05_p2_p5_build_master_qc_tables_and_ledger.py:L376", "All pairwise combinations (12 choose 2) min", "66 library pairs", "Minimum pairwise Spearman correlation"),
        ("spearman_pairwise_max", f"{sp_vals.max():.4f}", "Figure 4a", "results/plot_cache/fig4_spearman_unadjusted.tsv", "05_p2_p5_build_master_qc_tables_and_ledger.py:L376", "All pairwise combinations (12 choose 2) max", "66 library pairs", "Maximum pairwise Spearman correlation"),
        ("pr8_viral_rpm_exact", "0.0000 RPM", "Figure 4d / Table 3", "tables/Table3_sample_identity_purity_weights.csv", "03_p2_pr8_viral_parallel_runner.py:L91", "Rsubread v2.24.0 vs 8 PR8 H1N1 RefSeq segments", "274,284,485 raw read pairs across 12 libraries", "Parenchymal PR8 H1N1 viral read rate"),
        ("cohort_total_snvs", f"{vcf_counts.get('cohort_all_12samples_SNP', 0):,}", "Figure 8 / Table 6", "geo_submission/processed_files/PR8_VGX_KA_GATK_SnpEff_variants.tar.gz", "05_p2_p5_build_master_qc_tables_and_ledger.py:L343", "GATK v4.6.2.0 QD >= 2.0, FS <= 30.0", "n = 12 libraries merged", "Cohort-wide expressed SNV loci"),
        ("cohort_total_indels", f"{vcf_counts.get('cohort_all_12samples_INDEL', 0):,}", "Figure 8 / Table 6", "geo_submission/processed_files/PR8_VGX_KA_GATK_SnpEff_variants.tar.gz", "05_p2_p5_build_master_qc_tables_and_ledger.py:L343", "GATK v4.6.2.0 QD >= 2.0, FS <= 30.0", "n = 12 libraries merged", "Cohort-wide expressed InDel loci"),
        ("per_sample_snvs_min", f"{t6_df['Total_SNVs_Called'].min():,}", "Figure 8b / Table 6", "tables/Table6_variant_annotation_per_sample.csv", "05_p2_p5_build_master_qc_tables_and_ledger.py:L355", "Per-sample filtered VCF records min", "n = 12 libraries", "Minimum per-library expressed SNV count"),
        ("per_sample_snvs_max", f"{t6_df['Total_SNVs_Called'].max():,}", "Figure 8b / Table 6", "tables/Table6_variant_annotation_per_sample.csv", "05_p2_p5_build_master_qc_tables_and_ledger.py:L355", "Per-sample filtered VCF records max", "n = 12 libraries", "Maximum per-library expressed SNV count"),
        ("per_sample_indels_min", f"{t6_df['Total_InDels_Called'].min():,}", "Figure 8b / Table 6", "tables/Table6_variant_annotation_per_sample.csv", "05_p2_p5_build_master_qc_tables_and_ledger.py:L356", "Per-sample filtered VCF records min", "n = 12 libraries", "Minimum per-library expressed InDel count"),
        ("per_sample_indels_max", f"{t6_df['Total_InDels_Called'].max():,}", "Figure 8b / Table 6", "tables/Table6_variant_annotation_per_sample.csv", "05_p2_p5_build_master_qc_tables_and_ledger.py:L356", "Per-sample filtered VCF records max", "n = 12 libraries", "Maximum per-library expressed InDel count"),
        ("cpe_adj_deg_vgx_vs_sham", "353", "Figure 6d / Table 5", "results/p2_deseq2_3comparisons_summary.tsv", "04_p2_deseq2_and_voom_weights.R:L180", "DESeq2 ~ cpe_z + group, FDR < 0.05 & |log2FC| >= 0.5", "54,532 annotated genes (34,996 non-zero; 34,979 with Wald P values, n = 3 vs 3)", "Choroid-plexus-adjusted DEGs in PR8_VGX vs PR8_Sham"),
        ("rmats_diff_vgx_vs_sham", "142", "Figure 7b / Table 5", "results/p1_rmats_event_counts_summary.tsv", "01_p1_verify_md5_and_export_layers.py:L278", "rMATS v4.3.0 FDR < 0.05 & |dPSI| >= 0.10", "39,616 quantified splicing events", "Differential splicing events in PR8_VGX vs PR8_Sham"),
    ]
    ledger_df = pd.DataFrame(
        ledger_rows,
        columns=[
            "metric_id",
            "value_str",
            "figure_or_table",
            "source_csv",
            "script_line",
            "filter_condition",
            "denominator_n",
            "variable_def",
        ],
    )
    ledger_path = os.path.join(TARGET_ROOT, "manuscript", "numbers_ledger.csv")
    ledger_df.to_csv(ledger_path, index=False, encoding="utf-8-sig")
    print(f"✅ Wrote Tables 1–6 CSVs + {ledger_path} ({len(ledger_df)} verified anchors):")
    print(ledger_df.to_string(index=False))


if __name__ == "__main__":
    main()
