# ==============================================================================
# Portable PR8 H1N1 Eight-Segment Direct Read Alignment (Rsubread v2.24.0)
# Modes:
#   1) Full 12-library mode (default, run from repository root):
#        Rscript scripts/03_pr8_viral_alignment.R [fastq_dir]
#      Expects paired FASTQs (<Sample_ID>_R1.fq.gz / _R2.fq.gz) in data/fastq/
#      (or custom fastq_dir), builds the Rsubread index automatically if absent,
#      aligns all 12 libraries, and writes:
#        - results/p2_pr8_viral_alignment_12libraries.tsv
#        - results/p2_pr8_viral_per_segment_counts.tsv
#   2) Single-library worker mode (4 positional arguments):
#        Rscript scripts/03_pr8_viral_alignment.R <sid> <group> <r1.fq.gz> <r2.fq.gz>
# ==============================================================================
suppressPackageStartupMessages(library(Rsubread))

args <- commandArgs(trailingOnly = TRUE)
out_dir <- "results/pr8_viral_screen"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create("results", recursive = TRUE, showWarnings = FALSE)

fa_path <- "data/ref_PR8_H1N1/PR8_H1N1_8segments_RefSeq.fasta"
if (!file.exists(fa_path)) {
  stop("Missing reference FASTA: ", fa_path, " (run from repository root).")
}

idx_base <- file.path(out_dir, "pr8_h1n1_refseq_idx")
if (!file.exists(paste0(idx_base, ".00.b.tab"))) {
  buildindex(
    basename = idx_base,
    reference = fa_path,
    gappedIndex = FALSE,
    indexSplit = FALSE,
    memory = 500
  )
}

fa_lines <- readLines(fa_path)
hdr_idx <- grep("^>", fa_lines)
seg_ids <- sub("^>(\\S+).*", "\\1", fa_lines[hdr_idx])
seg_lens <- integer(length(hdr_idx))
for (k in seq_along(hdr_idx)) {
  s_line <- hdr_idx[k] + 1L
  e_line <- if (k < length(hdr_idx)) hdr_idx[k + 1L] - 1L else length(fa_lines)
  seg_lens[k] <- sum(nchar(trimws(fa_lines[s_line:e_line])))
}
saf_df <- data.frame(
  GeneID = seg_ids,
  Chr = seg_ids,
  Start = 1L,
  End = seg_lens,
  Strand = "+",
  stringsAsFactors = FALSE
)

align_one_library <- function(sid, grp, r1, r2) {
  if (!file.exists(r1) || !file.exists(r2)) {
    stop(sprintf("FASTQ files not found for %s: %s / %s", sid, r1, r2))
  }
  tmp_bam <- file.path(out_dir, paste0(sid, "_vs_PR8.bam"))
  t0 <- proc.time()[3]
  aln_stat <- align(
    index = idx_base,
    readfile1 = r1,
    readfile2 = r2,
    type = "rna",
    input_format = "gzFASTQ",
    output_format = "BAM",
    output_file = tmp_bam,
    nthreads = 2,
    maxMismatches = 3,
    unique = FALSE,
    nBestLocations = 1
  )
  dt <- proc.time()[3] - t0

  tot_frags  <- as.numeric(aln_stat["Total_fragments", 1])
  map_frags  <- as.numeric(aln_stat["Mapped_fragments", 1])
  uniq_frags <- as.numeric(aln_stat["Uniquely_mapped_fragments", 1])

  if (map_frags > 0) {
    fc <- featureCounts(
      files = tmp_bam,
      annot.ext = saf_df,
      isGTFAnnotationFile = FALSE,
      isPairedEnd = TRUE,
      countReadPairs = TRUE,
      allowMultiOverlap = TRUE,
      nthreads = 2
    )
    seg_counts <- as.integer(fc$counts[, 1])
  } else {
    seg_counts <- rep(0L, nrow(saf_df))
  }
  names(seg_counts) <- saf_df$GeneID

  for (ext in c("", ".indel.vcf", ".summary")) {
    f_rm <- paste0(tmp_bam, ext)
    if (file.exists(f_rm)) file.remove(f_rm)
  }

  rpm <- map_frags / (tot_frags / 1e6)
  out_row <- data.frame(
    sample_id = sid,
    group = grp,
    total_read_pairs = as.integer(tot_frags),
    pr8_mapped_pairs = as.integer(map_frags),
    pr8_uniquely_mapped_pairs = as.integer(uniq_frags),
    pr8_assigned_segment_pairs = sum(seg_counts),
    pr8_mapped_pct = round(100.0 * map_frags / tot_frags, 6),
    pr8_rpm = round(rpm, 4),
    elapsed_sec = round(dt, 1),
    t(seg_counts),
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
  write.table(out_row, file.path(out_dir, paste0("res_", sid, ".tsv")),
              sep = "\t", row.names = FALSE, quote = FALSE)
  cat(sprintf("DONE %s: mapped=%d / %d (%.4f RPM) in %.1fs\n",
              sid, as.integer(map_frags), as.integer(tot_frags), rpm, dt))
  return(out_row)
}

if (length(args) == 4L) {
  invisible(align_one_library(args[1], args[2], args[3], args[4]))
} else {
  fastq_dir <- if (length(args) >= 1L) args[1] else "data/fastq"
  ren_df <- read.delim("data/RENAME_MAP_12libraries.tsv", stringsAsFactors = FALSE)
  rows <- vector("list", nrow(ren_df))
  for (i in seq_len(nrow(ren_df))) {
    sid <- ren_df$sample_id[i]
    grp <- ren_df$group[i]
    r1 <- file.path(fastq_dir, ren_df$geo_fastq_r1[i])
    r2 <- file.path(fastq_dir, ren_df$geo_fastq_r2[i])
    rows[[i]] <- align_one_library(sid, grp, r1, r2)
  }
  full_df <- do.call(rbind, rows)
  summary_cols <- c("sample_id", "group", "total_read_pairs", "pr8_mapped_pairs",
                    "pr8_uniquely_mapped_pairs", "pr8_assigned_segment_pairs",
                    "pr8_mapped_pct", "pr8_rpm")
  write.table(full_df[, summary_cols], "results/p2_pr8_viral_alignment_12libraries.tsv",
              sep = "\t", row.names = FALSE, quote = FALSE)
  write.table(full_df[, c("sample_id", "group", seg_ids)], "results/p2_pr8_viral_per_segment_counts.tsv",
              sep = "\t", row.names = FALSE, quote = FALSE)
  cat(sprintf("✅ Completed 12-library PR8 H1N1 viral screen: %d / %d mapped pairs\n",
              sum(full_df$pr8_mapped_pairs), sum(full_df$total_read_pairs)))
}
