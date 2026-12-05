# Hippocampal Bulk RNA-seq Dataset of Influenza-Associated Seizures After Cervical Vagotomy in Juvenile Mice — Reproducibility Code

Reproduces every technical-validation analysis, main figure (`Figures 1–8`), main table (`Tables 1–6`), and supplementary table (`Supplementary Table S1`) reported in the *Scientific Data* Data Descriptor:

> **"Hippocampal bulk RNA-seq dataset of influenza-associated seizures after cervical vagotomy in juvenile mice"** (*Scientific Data*).

---

## 1. Overview of the Dataset

Juvenile male C57BL/6J mice (`4 weeks` old, `16–18 g`) were profiled across four experimental groups (`n = 3` independent biological replicates per group; `12` dorsal hippocampal poly(A) mRNA-seq libraries sequenced on an MGI `DNBSEQ-T7` platform at `2 × 150 bp` paired-end):

| Group ID | Day 0 Cervical Procedure | Day 7 Intranasal Challenge | Day 10 Right i.c.v. Challenge | Sequenced Libraries (`Day 13`) |
|---|---|---|---|---|
| `Vehicle` | Unoperated | Sterile PBS (`50 μL`) | Kainic acid (`2 μg` in `1.0 μL`) | `Vehicle_1`, `Vehicle_2`, `Vehicle_3` |
| `PR8` | Unoperated | Influenza A/PR/8/34 (`H1N1`, `500 PFU / 50 μL`) | Kainic acid (`2 μg` in `1.0 μL`) | `PR8_1`, `PR8_2`, `PR8_3` |
| `PR8_Sham` | Right carotid-sheath sham exposure | Influenza A/PR/8/34 (`H1N1`, `500 PFU / 50 μL`) | Kainic acid (`2 μg` in `1.0 μL`) | `PR8_Sham_1`, `PR8_Sham_2`, `PR8_Sham_3` |
| `PR8_VGX` | Right cervical vagotomy (`1-cm` excision) | Influenza A/PR/8/34 (`H1N1`, `500 PFU / 50 μL`) | Kainic acid (`2 μg` in `1.0 μL`) | `PR8_VGX_1`, `PR8_VGX_2`, `PR8_VGX_3` |

Four complementary data layers are released in NCBI GEO (`GSE358464`, Platform `GPL28330`, Samples `GSM10263715`–`GSM10263726`) and linked to NCBI SRA via BioProject `PRJNA1573591`:
1. **Raw paired-end reads** (`24` `.fq.gz` files, `34.52 GiB` total) in NCBI SRA.
2. **Gene-level expression matrices** (`54,532` `ENSMUSG*` genes × `12` samples: integer `featureCounts` matrix, `FPKM` matrix, and `log2(CPM + 1)` matrix) aligned to `Mus musculus` `GRCm38.p6` (`GCA_000001635.8`).
3. **Alternative-splicing event tables** across five canonical categories (`SE`, `MXE`, `A3SS`, `A5SS`, `RI`) quantified by `rMATS v4.3.0`.
4. **Expressed SNV and InDel callsets** (`GATK v4.6.2.0` + `SnpEff`) per library and across the 12-library cohort.

---

## 2. Software Environment

```bash
conda env create -f environment.yml
conda activate pr8-vgx-ka-hippocampus-scidata
```

Core dependencies (validated on Python 3.12 / R 4.5.3):
- **Python ≥ 3.11**: `numpy`, `pandas`, `scipy`, `matplotlib`, `Pillow`, `openpyxl`, `python-docx`
- **R ≥ 4.4**: `DESeq2` (validated `1.50.2`), `limma` (`voomWithQualityWeights`, validated `3.66.0`), `edgeR` (validated `4.8.2`), `Rsubread` (validated `2.24.0`)

---

## 3. Directory Layout & Data Placement

Download the supplementary processed files from NCBI GEO into `geo_submission/processed_files/` (and, if re-running raw viral read screening from scratch, place the 24 paired-end FASTQ files from NCBI SRA under `data/fastq/`):

```text
.
├── CITATION.cff
├── LICENSE
├── README.md
├── environment.yml
├── run_all.sh
├── docs/
│   └── figure_table_map.md
├── data/
│   ├── RENAME_MAP_12libraries.tsv
│   ├── p1_raw_fastq_24files_md5_verified.tsv
│   ├── provider_qc/          # Provider sequencing & mapping summary tables
│   └── ref_PR8_H1N1/PR8_H1N1_8segments_RefSeq.fasta
├── geo_submission/
│   ├── p1_processed_files_manifest_checksums.tsv
│   └── processed_files/      # Place the 5 GEO supplementary files here
├── results/                  # Pre-computed & script-regenerated summary TSVs
├── scripts/                  # Modular R and Python technical-validation & figure builders
├── figures/                  # Regenerated Figures 1–8 (600 DPI PNG + vector PDF)
└── tables/                   # Regenerated Tables 1–6 (.csv + .docx) & Supplementary Table S1 (.xlsx)
```

Verify processed file checksums prior to execution:

```bash
python -c "
import hashlib, pandas as pd
m = pd.read_csv('geo_submission/p1_processed_files_manifest_checksums.tsv', sep='\t')
for _, r in m.iterrows():
    h = hashlib.md5(open('geo_submission/processed_files/' + r['filename'], 'rb').read()).hexdigest()
    assert h == r['md5'], f'Mismatch: {r[\"filename\"]}'
print('All 5 processed files verified OK.')
"
```

---

## 4. Reproduce All Analyses, Figures, and Tables

All scripts resolve paths relative to the repository root (`REPO_ROOT`) and contain zero machine-specific paths:

```bash
bash run_all.sh
```

See [`docs/figure_table_map.md`](docs/figure_table_map.md) for the exact script-to-figure/table mapping.

---

## 5. Key Reuse Notes

1. **Filename normalisation**: Provider raw deliverables carried a spelling variant (`VihicleA1..3`) and compact group prefixes (`PR8A1..3`, `PR8ShamA1..3`, `PR8VGXA1..3`). All deposited matrices, archives, and scripts use standardised identifiers (`Vehicle_1..3`, `PR8_1..3`, `PR8_Sham_1..3`, `PR8_VGX_1..3`); `data/RENAME_MAP_12libraries.tsv` provides the exact 1-to-1 lookup.
2. **Ventricular choroid plexus carryover adjustment**: Four libraries (`PR8_2`, `PR8_Sham_1`, `PR8_Sham_3`, `PR8_VGX_2`) exhibit trace co-dissection of adjacent lateral-ventricular choroid plexus (`Ttr`, `Folr1`, `Prlr`, `Kl`, `Sostdc1`). `scripts/04_deseq2_and_voom_weights.R` provides both standard (`~ group`) and choroid-plexus-covariate-adjusted (`~ cpe_z + group`) `DESeq2` models plus `limma::voomWithQualityWeights` sample weights so downstream users can control for anatomical carryover directly.
3. **License & Contact**: Released under the MIT License (`LICENSE`). Correspondence: Jiangtao Sheng (`jtsheng@stu.edu.cn`) and Weiqiang Chen (`wqchen@stu.edu.cn`).
