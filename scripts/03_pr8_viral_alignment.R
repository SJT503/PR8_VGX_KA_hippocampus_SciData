# Worker script invoked per library by 03_p2_pr8_viral_parallel_runner.py
suppressPackageStartupMessages(library(Rsubread))
args <- commandArgs(trailingOnly = TRUE)
sid <- args[1]
grp <- args[2]
r1  <- args[3]
r2  <- args[4]

# Run from repository root (see run_all.sh)
out_dir <- "results/pr8_viral_screen"
idx_base <- file.path(out_dir, "pr8_h1n1_refseq_idx")

fa_lines <- readLines("data/ref_PR8_H1N1/PR8_H1N1_8segments_RefSeq.fasta")
hdr_idx <- grep("^>", fa_lines)
seg_ids <- sub("^>(\\S+).*", "\\1", fa_lines[hdr_idx])
seg_lens <- integer(length(hdr_idx))
for (k in seq_along(hdr_idx)) {
  s_line <- hdr_idx[k] + 1
  e_line <- if (k < length(hdr_idx)) hdr_idx[k + 1] - 1 else length(fa_lines)
  seg_lens[k] <- sum(nchar(trimws(fa_lines[s_line:e_line])))
}
saf_df <- data.frame(GeneID = seg_ids, Chr = seg_ids, Start = 1L, End = seg_lens, Strand = "+", stringsAsFactors = FALSE)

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
  total_read_pairs = tot_frags,
  pr8_mapped_pairs = map_frags,
  pr8_uniquely_mapped_pairs = uniq_frags,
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
cat(sprintf("DONE %s: mapped=%d / %d (%.4f RPM) in %.1fs\n", sid, as.integer(map_frags), as.integer(tot_frags), rpm, dt))
