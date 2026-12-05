#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""
P6/P7 Standalone Three-Line Word Tables (Table_1.docx .. Table_6.docx)
and Supplementary_Table_S1.xlsx Builder.
Enforces manuscript-submission-docx-format & sci-data-descriptor-pipeline Lesson 10:
  - One standalone .docx per main table (Table 1..6)
  - Heading 2 title, Times New Roman, clean academic three-line borders (top 1.5pt, header 0.75pt, bottom 1.5pt, no vertical lines)
  - Zero raw Markdown/LaTeX garble ($ \ { } ^ * #)
"""
import os
import re
import docx
from docx import Document
from docx.enum.section import WD_ORIENT
from docx.enum.table import WD_TABLE_ALIGNMENT, WD_ALIGN_VERTICAL
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.shared import Inches, Pt, RGBColor
import pandas as pd

TARGET_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
TABLES_DIR = os.path.join(TARGET_ROOT, "tables")


def set_cell_border(cell, **kwargs):
    tc = cell._tc
    tcPr = tc.get_or_add_tcPr()
    tcBorders = tcPr.first_child_found_in("w:tcBorders")
    if tcBorders is None:
        tcBorders = OxmlElement("w:tcBorders")
        tcPr.append(tcBorders)
    for edge in ("top", "left", "bottom", "right", "insideH", "insideV"):
        edge_data = kwargs.get(edge)
        if edge_data:
            tag = f"w:{edge}"
            element = tcBorders.find(qn(tag))
            if element is None:
                element = OxmlElement(tag)
                tcBorders.append(element)
            for key in ["val", "sz", "space", "color"]:
                if key in edge_data:
                    element.set(qn(f"w:{key}"), str(edge_data[key]))


def format_run_tnr(run, size_pt=9.0, bold=False, italic=False):
    run.font.name = "Times New Roman"
    run.font.size = Pt(size_pt)
    run.bold = bold
    run.italic = italic
    run.font.color.rgb = RGBColor(0x0F, 0x17, 0x2A)


def add_rich_cell_text(cell, text_str: str, size_pt=8.5, bold=False, align=WD_ALIGN_PARAGRAPH.CENTER, italic_whole=False):
    cell.text = ""
    cell.vertical_alignment = WD_ALIGN_VERTICAL.CENTER
    p = cell.paragraphs[0]
    p.alignment = align
    p.paragraph_format.space_before = Pt(2)
    p.paragraph_format.space_after = Pt(2)
    p.paragraph_format.line_spacing = 1.15
    r = p.add_run(str(text_str))
    format_run_tnr(r, size_pt=size_pt, bold=bold, italic=italic_whole)


def build_three_line_table_docx(
    out_docx: str,
    table_title: str,
    headers: list,
    rows: list,
    footnote: str,
    landscape: bool = True,
    italic_col_indices: set = frozenset(),
    left_align_cols: set = frozenset({0}),
):
    doc = Document()
    sec = doc.sections[0]
    if landscape:
        sec.orientation = WD_ORIENT.LANDSCAPE
        sec.page_width = Inches(11.69)
        sec.page_height = Inches(8.27)
    else:
        sec.page_width = Inches(8.27)
        sec.page_height = Inches(11.69)
    sec.left_margin = Inches(0.65)
    sec.right_margin = Inches(0.65)
    sec.top_margin = Inches(0.65)
    sec.bottom_margin = Inches(0.65)

    # Heading 2 title
    h2 = doc.add_paragraph(style="Heading 2")
    h2.paragraph_format.line_spacing = 1.5
    h2.paragraph_format.space_after = Pt(6)
    rh = h2.add_run(table_title)
    format_run_tnr(rh, size_pt=12.0, bold=True)

    tbl = doc.add_table(rows=len(rows) + 1, cols=len(headers))
    tbl.alignment = WD_TABLE_ALIGNMENT.CENTER
    tbl.autofit = True

    none_b = {"val": "none"}
    top_thick = {"val": "single", "sz": "12", "space": "0", "color": "0F172A"}   # 1.5 pt
    mid_thin = {"val": "single", "sz": "6", "space": "0", "color": "0F172A"}     # 0.75 pt
    bot_thick = {"val": "single", "sz": "12", "space": "0", "color": "0F172A"}   # 1.5 pt

    # Header row
    for c_idx, h_txt in enumerate(headers):
        cell = tbl.cell(0, c_idx)
        al = WD_ALIGN_PARAGRAPH.LEFT if c_idx in left_align_cols else WD_ALIGN_PARAGRAPH.CENTER
        add_rich_cell_text(cell, h_txt, size_pt=8.5, bold=True, align=al)
        set_cell_border(cell, top=top_thick, bottom=mid_thin, left=none_b, right=none_b)

    # Data rows
    n_r = len(rows)
    for r_idx, r_vals in enumerate(rows):
        is_last = r_idx == (n_r - 1)
        for c_idx, val in enumerate(r_vals):
            cell = tbl.cell(r_idx + 1, c_idx)
            al = WD_ALIGN_PARAGRAPH.LEFT if c_idx in left_align_cols else WD_ALIGN_PARAGRAPH.CENTER
            is_it = c_idx in italic_col_indices
            add_rich_cell_text(cell, val, size_pt=8.2, bold=False, align=al, italic_whole=is_it)
            set_cell_border(
                cell,
                top=none_b,
                bottom=(bot_thick if is_last else none_b),
                left=none_b,
                right=none_b,
            )

    if footnote:
        fp = doc.add_paragraph()
        fp.paragraph_format.space_before = Pt(6)
        fp.paragraph_format.line_spacing = 1.35
        fp.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY
        rf = fp.add_run(footnote)
        format_run_tnr(rf, size_pt=8.5, bold=False)

    doc.save(out_docx)

    # Zero-garble pre-delivery gate (manuscript-submission-docx-format Section 9 & Layer 3)
    d_chk = Document(out_docx)
    full_txt = "\n".join(
        [p.text for p in d_chk.paragraphs] + [c.text for t in d_chk.tables for r in t.rows for c in r.cells]
    )
    assert "$" not in full_txt, f"Raw '$' leaked in {out_docx}"
    assert not re.findall(r"\\[a-zA-Z\*]+", full_txt), f"Raw backslash command leaked in {out_docx}"
    assert not re.findall(r"[\{\}\^`]", full_txt), f"Raw braces/caret/backtick leaked in {out_docx}"
    assert "*" not in full_txt, f"Unrendered '*' leaked in {out_docx}"
    print(f"✅ Built & zero-garble verified: {out_docx}")


def main():
    t1_csv = os.path.join(TABLES_DIR, "Table1_sequencing_alignment_qc.csv")

    t1 = pd.read_csv(t1_csv)
    t2 = pd.read_csv(os.path.join(TABLES_DIR, "Table2_sample_metadata_and_files.csv"))
    t3 = pd.read_csv(os.path.join(TABLES_DIR, "Table3_sample_identity_purity_weights.csv"))
    t4 = pd.read_csv(os.path.join(TABLES_DIR, "Table4_canonical_markers_cpm.csv"))
    t5 = pd.read_csv(os.path.join(TABLES_DIR, "Table5_deg_and_rmats_summary.csv"))
    t6 = pd.read_csv(os.path.join(TABLES_DIR, "Table6_variant_annotation_per_sample.csv"))

    # Table 1
    build_three_line_table_docx(
        os.path.join(TABLES_DIR, "Table_1.docx"),
        "Table 1. Sequencing output, base-calling quality, and GRCm38.p6 alignment metrics per library.",
        [
            "Sample ID", "Condition", "Clean read pairs (M)", "Clean bases (GB)",
            "Q20 (%)", "Q30 (%)", "GC (%)", "Insert size (bp)",
            "Total mapped (%)", "Uniquely mapped (%)", "Exonic (%)", "Detected genes (count > 0)"
        ],
        [
            [
                r["Sample_ID"], r["Condition"],
                f"{r['Clean_Read_Pairs']/1e6:.2f}", f"{r['Clean_Bases_GB']:.2f}",
                f"{r['Q20_Pct']:.2f}", f"{r['Q30_Pct']:.2f}", f"{r['GC_Pct']:.2f}",
                f"{r['Mean_Insert_Size_bp']:.1f}", f"{r['Total_Mapped_Pct']:.2f}",
                f"{r['Uniquely_Mapped_Pct']:.2f}", f"{r['Exonic_Pct']:.2f}",
                f"{int(r['Detected_Genes_Count_gt0']):,}"
            ]
            for _, r in t1.iterrows()
        ],
        "Notes: Libraries were sequenced as 2 × 150 bp paired-end reads on an MGI DNBSEQ-T7 instrument (Novogene batch X101SC26072116-Z01-J001). Per-base sequencing error rate was 0.01% across all 12 libraries. Clean read pairs equal half of total R1 + R2 clean reads after fastp (v0.23.1) filtering. Alignment was performed against Mus musculus GRCm38.p6 (GCA_000001635.8) using HISAT2 (v2.2.1).",
        landscape=True,
        left_align_cols={0, 1},
    )

    # Table 2
    build_three_line_table_docx(
        os.path.join(TABLES_DIR, "Table_2.docx"),
        "Table 2. Sample metadata, GEO sample accessions, normalised-to-raw filename mapping, and MD5 checksums.",
        [
            "Sample ID", "GEO sample", "Condition", "Provider library ID", "Raw provider prefix",
            "Deposited FASTQ R1", "R1 MD5 checksum", "Deposited FASTQ R2", "R2 MD5 checksum"
        ],
        [
            [
                r["Sample_ID"], r["GEO_Sample_Accession"], r["Condition"], r["Provider_Library_ID"], r["Raw_Provider_Prefix"],
                r["GEO_FASTQ_R1"], r["R1_MD5"], r["GEO_FASTQ_R2"], r["R2_MD5"]
            ]
            for _, r in t2.iterrows()
        ],
        "Notes: Each library derives from the dorsal hippocampus of one independent 4-week-old male C57BL/6J mouse (no sample pooling; IACUC approval SUMC2022-485). All samples belong to GEO Series GSE358464. All four groups received stereotaxic right intracerebroventricular kainic acid (2 μg in 1.0 μL sterile PBS) on Day 10 and were collected 72 h later (Day 13). Original provider delivery prefixes containing the spelling 'VihicleA1–A3' were standardised to 'Vehicle_1–3' across all deposited matrices and FASTQ filenames.",
        landscape=True,
        left_align_cols={0, 1, 2, 5, 7},
    )

    # Table 3
    build_three_line_table_docx(
        os.path.join(TABLES_DIR, "Table_3.docx"),
        "Table 3. Orthogonal verification of biological sex, regional hippocampal identity, exogenous PR8 viral screening, and choroid plexus carryover diagnostics.",
        [
            "Sample ID", "Condition", "Male Y-marker sum (CPM)", "Xist (CPM)",
            "Hippocampal markers (CPM)", "Ectopic markers (CPM)",
            "PR8 mapped pairs", "PR8 viral RPM", "Host 8-ISG mean (CPM)",
            "Ttr (CPM)", "Choroid plexus Z-score", "Voom sample weight"
        ],
        [
            [
                r["Sample_ID"], r["Condition"],
                f"{r['Male_Y_Markers_Sum_CPM']:.2f}", f"{r['Female_Xist_CPM']:.3f}",
                f"{r['Hippocampal_Markers_Sum_CPM']:.1f}", f"{r['Ectopic_Adjacent_Markers_Sum_CPM']:.2f}",
                f"{int(r['PR8_Viral_Mapped_Read_Pairs'])}", f"{r['PR8_Viral_RPM']:.4f}",
                f"{r['Host_Antiviral_8ISG_Mean_CPM']:.2f}", f"{r['Ttr_CPM']:.2f}",
                f"{r['Choroid_Plexus_Z_Score']:+.3f}", f"{r['Voom_Sample_Quality_Weight']:.3f}"
            ]
            for _, r in t3.iterrows()
        ],
        "Notes: Male Y-chromosome marker sum comprises Ddx3y, Eif2s3y, Uty, and Kdm5d; hippocampal regional marker sum comprises Prox1, Fibcd1, Pcp4, and Slc17a7; ectopic adjacent-region marker sum comprises striatal/hypothalamic Drd1, Oxt, Avp, and Pmch. Exogenous PR8 viral read pairs were quantified by aligning all raw paired-end FASTQ reads directly against the complete eight-segment A/Puerto Rico/8/1934 (H1N1) RefSeq genome (NC_002016.1–NC_002023.1) using Rsubread (v2.24.0). Choroid plexus Z-scores were computed across Ttr, Folr1, Prlr, Kl, and Sostdc1; empirical sample quality weights were estimated via limma::voomWithQualityWeights.",
        landscape=True,
        left_align_cols={0, 1},
    )

    # Table 4
    build_three_line_table_docx(
        os.path.join(TABLES_DIR, "Table_4.docx"),
        "Table 4. Expression of canonical glial, complement, immediate-early, and neuronal marker genes across conditions (mean ± s.d. CPM, n = 3 per group).",
        [
            "Gene symbol", "Functional category",
            "Vehicle (CPM)", "PR8 (CPM)", "PR8_Sham (CPM)", "PR8_VGX (CPM)"
        ],
        [
            [
                r["Gene_Symbol"], r["Functional_Category"],
                r["Vehicle_Mean_SD"], r["PR8_Mean_SD"],
                r["PR8_Sham_Mean_SD"], r["PR8_VGX_Mean_SD"]
            ]
            for _, r in t4.iterrows()
        ],
        "Notes: Counts per million (CPM) were calculated from raw featureCounts (v2.1.1) integer counts normalised to total library counts across all 54,532 annotated GRCm38.p6 genes. Values denote group mean ± standard deviation across three independent biological replicates per condition.",
        landscape=False,
        italic_col_indices={0},
        left_align_cols={0, 1},
    )

    # Table 5
    build_three_line_table_docx(
        os.path.join(TABLES_DIR, "Table_5.docx"),
        "Table 5. Summary of pairwise differential gene expression (DESeq2) and alternative-splicing events (rMATS v4.3.0).",
        [
            "Analysis layer", "Pairwise comparison", "Category / threshold",
            "Total evaluated", "Primary threshold count", "Stringent / covariate-adjusted count"
        ],
        [
            [
                r["Analysis_Layer"], r["Comparison"], r["Category_or_Metric"],
                f"{int(r['Total_Evaluated']):,}", r["Significant_Count"], r["Stringent_FDR05_Count"]
            ]
            for _, r in t5.iterrows()
        ],
        "Notes: Differential expression was evaluated with DESeq2 across all 12 libraries (54,532 annotated GRCm38.p6 loci, of which 34,996 were non-zero and 34,979 received Wald P values after Cook's-distance outlier flagging, under unadjusted ~ group and choroid-plexus-adjusted ~ cpe_z + group designs). Alternative splicing was quantified by rMATS (v4.3.0, junction-plus-exon-body JCEC model) across skipped exon (SE), mutually exclusive exons (MXE), alternative 5′ and 3′ splice sites (A5SS, A3SS), and retained intron (RI) categories; ΔPSI denotes inclusion-level difference, and all events passing FDR < 0.05 in this n = 3 per group design exhibited |ΔPSI| >= 0.135, yielding identical counts at the |ΔPSI| >= 0.10 threshold.",
        landscape=True,
        left_align_cols={0, 1, 2},
    )

    # Table 6
    build_three_line_table_docx(
        os.path.join(TABLES_DIR, "Table_6.docx"),
        "Table 6. Per-library expressed single-nucleotide variant (SNV) and indel annotations (GATK v4.6.2.0 and SnpEff).",
        [
            "Sample ID", "Condition", "Total SNVs", "Total InDels",
            "Missense SNVs", "Silent SNVs", "Nonsense SNVs", "Missense / Silent",
            "Exonic SNV effects", "3′UTR SNV effects", "5′UTR SNV effects", "High-impact InDels"
        ],
        [
            [
                r["Sample_ID"], r["Condition"],
                f"{int(r['Total_SNVs_Called']):,}", f"{int(r['Total_InDels_Called']):,}",
                f"{int(r['Coding_Missense_SNVs'])}", f"{int(r['Coding_Silent_SNVs'])}",
                f"{int(r['Coding_Nonsense_SNVs'])}", f"{r['Missense_to_Silent_Ratio']:.2f}",
                f"{int(r['SNV_Exon_Effects']):,}", f"{int(r['SNV_UTR3_Effects']):,}",
                f"{int(r['SNV_UTR5_Effects']):,}", f"{int(r['InDel_High_Impact'])}"
            ]
            for _, r in t6.iterrows()
        ],
        "Notes: Expressed variants were called from split-cigar RNA-seq BAM alignments using GATK HaplotypeCaller (v4.6.2.0) and functionally annotated against Mus musculus GRCm38.p6 with SnpEff. Note that a single genomic variant overlapping multiple transcript isoforms may contribute multiple SnpEff region/effect entries.",
        landscape=True,
        left_align_cols={0, 1},
    )

    # Supplementary Table S1 (.xlsx workbook with README + 3 comparisons)
    s1_csv = os.path.join(TABLES_DIR, "Supplementary_Table_S1_DEG_full_lists.csv")
    s1_df = pd.read_csv(s1_csv)
    s1_xlsx = os.path.join(TABLES_DIR, "Supplementary_Table_S1.xlsx")
    with pd.ExcelWriter(s1_xlsx, engine="openpyxl") as writer:
        readme_s1 = pd.DataFrame(
            [
                ("Dataset", "Juvenile male C57BL/6J mouse dorsal hippocampal bulk RNA-seq (DNBSEQ-T7, 4 groups x 3 replicates)"),
                ("Reference genome", "Mus musculus GRCm38.p6 (NCBI GCA_000001635.8, Ensembl genebuild 2018-06, 54,532 genes)"),
                ("Inclusion criteria", "Genes satisfying |log2FoldChange| >= 1.0 & P <= 0.05, standard padj < 0.05, or choroid-plexus-adjusted cpe_adj_padj < 0.05 & |cpe_adj_log2FoldChange| >= 0.5 in any pairwise comparison"),
                ("Columns", "comparison, gene_id, gene_name, gene_biotype, baseMean, log2FoldChange, lfcSE, stat, pvalue, padj, cpe_adj_log2FoldChange, cpe_adj_pvalue, cpe_adj_padj"),
            ],
            columns=["Field", "Description"],
        )
        readme_s1.to_excel(writer, sheet_name="README", index=False)
        for comp in ["PR8_vs_Vehicle", "PR8_Sham_vs_PR8", "PR8_VGX_vs_PR8_Sham"]:
            sub = s1_df[s1_df["comparison"] == comp].copy()
            sub.to_excel(writer, sheet_name=comp, index=False)
    print(f"✅ Built multi-sheet workbook: {s1_xlsx} ({len(s1_df)} total DEG rows)")


if __name__ == "__main__":
    main()
