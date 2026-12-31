#!/usr/bin/env Rscript

# Usage:
#   Rscript gwas_plotter.R <input_file> <output_dir> [title]
# Example:
#   Rscript gwas_plotter.R example/diagram_t2d_summary_statistics.tsv.gz output "DIAGRAM T2D"

suppressPackageStartupMessages({
  library(data.table)
  library(qqman)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) {
  stop("Usage: Rscript gwas_plotter.R <input_file> <output_dir> [title]", call. = FALSE)
}

input_file <- args[1]
output_dir <- args[2]
plot_title <- if (length(args) >= 3) args[3] else "GWAS Results"

if (!file.exists(input_file)) stop(paste("Input file not found:", input_file), call. = FALSE)
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

cat("Reading:", input_file, "\n")
dt <- fread(input_file)
total_raw <- nrow(dt)

# --- 1. Standardize column names ---
setnames(dt, sub("^#", "", toupper(trimws(names(dt)))))

rename_first_match <- function(d, target, candidates) {
  if (!target %in% names(d)) {
    hit <- intersect(candidates, names(d))
    if (length(hit) > 0) setnames(d, hit[1], target)
  }
}

rename_first_match(dt, "CHR", c("CHROM", "CHROMOSOME"))
rename_first_match(dt, "BP",  c("POS", "POSITION", "BASE_PAIR_LOCATION"))
rename_first_match(dt, "SNP", c("ID", "RSID", "MARKERNAME", "VARIANT_ID"))
rename_first_match(dt, "P",   c("PVAL", "P_VALUE", "PVALUE", "P.VALUE"))

if (anyDuplicated(names(dt))) {
  dups <- unique(names(dt)[duplicated(names(dt))])
  stop(paste("Duplicate column names after standardization:", paste(dups, collapse = ", ")), call. = FALSE)
}

missing_cols <- setdiff(c("CHR", "BP", "SNP", "P"), names(dt))
if (length(missing_cols) > 0) {
  stop(paste("Missing required columns:", paste(missing_cols, collapse = ", "),
             "\nFound:", paste(names(dt), collapse = ", ")), call. = FALSE)
}

# --- 2. Filter PLINK 2 additive tests & clean fields ---
n_non_add <- 0L
if ("TEST" %in% names(dt)) {
  is_add <- !is.na(dt$TEST) & trimws(toupper(as.character(dt$TEST))) == "ADD"
  n_non_add <- sum(!is_add)
  dt <- dt[is_add]
}
n_after_test <- nrow(dt)

# PLINK human coding: 23 = X, 24 = Y, 25 = XY (pseudoautosomal), 26 = MT
chr_clean <- sub("^CHR", "", toupper(trimws(as.character(dt$CHR))))
chr_clean[chr_clean == "X"] <- "23"
chr_clean[chr_clean == "Y"] <- "24"
chr_clean[chr_clean %in% c("XY", "PAR1", "PAR2")] <- "25"
chr_clean[chr_clean %in% c("MT", "M")] <- "26"

dt[, `:=`(
  CHR = suppressWarnings(as.numeric(chr_clean)),
  BP  = suppressWarnings(as.numeric(BP)),
  P   = suppressWarnings(as.numeric(P)),
  SNP = as.character(SNP)
)]

valid_mask <- !is.na(dt$CHR) & !is.na(dt$BP) & dt$BP > 0 & !is.na(dt$P) & dt$P >= 0 & dt$P <= 1
n_invalid <- sum(!valid_mask)
dt_valid <- dt[valid_mask]
n_valid <- nrow(dt_valid)
if (n_valid == 0) stop("No valid rows remaining after cleaning CHR/BP/P.", call. = FALSE)

n_unique_snp <- uniqueN(dt_valid$SNP)
n_non_human_chr <- sum(!(dt_valid$CHR %in% 1:26))
if (n_non_human_chr > 0) {
  warning(
    sprintf("Found %d rows with chromosome values outside the standard human coding (1-26).", n_non_human_chr),
    call. = FALSE
  )
}

n_zero_p <- sum(dt_valid$P == 0)
# Zeros must never plot below the smallest nonzero P
p_floor <- min(1e-300, dt_valid$P[dt_valid$P > 0])
dt_plot <- dt_valid[, .(CHR, BP, SNP, P = ifelse(P == 0, p_floor, P))]

# --- 3. Thresholds, lambda_GC, and hit export ---
bonf_thresh <- 0.05 / n_valid
sugg_thresh <- 1e-5

p_pos <- dt_valid$P[dt_valid$P > 0]
lambda_gc <- if (length(p_pos) > 0) {
  suppressWarnings(median(qchisq(p_pos, df = 1, lower.tail = FALSE), na.rm = TRUE) / qchisq(0.5, df = 1))
} else {
  NA_real_
}

sig_snps <- dt[valid_mask & P <= bonf_thresh][order(P)]

# --- 4. Plots ---
save_plot <- function(path, width, height, expr) {
  png(path, width = width, height = height, res = 120)
  tryCatch(expr, finally = dev.off())
}

# Keep the Bonferroni line visible even when no SNP reaches it
y_max <- ceiling(max(-log10(dt_plot$P), -log10(bonf_thresh))) + 1

save_plot(file.path(output_dir, "manhattan.png"), 1200, 600,
  manhattan(
    as.data.frame(dt_plot),
    chr = "CHR", bp = "BP", snp = "SNP", p = "P",
    main = paste0(plot_title, " — Manhattan Plot"),
    genomewideline = -log10(bonf_thresh),
    suggestiveline = -log10(sugg_thresh),
    ylim = c(0, y_max)
  )
)

save_plot(file.path(output_dir, "qq_plot.png"), 700, 700,
  qq(dt_plot$P, main = paste0(plot_title, " — QQ Plot"))
)

# --- 5. Export ---
fwrite(sig_snps, file.path(output_dir, "significant_snps.csv"))

zero_p_msg <- if (n_zero_p > 0) {
  sprintf("%d (underflowed; floored to %.3g for plots, raw P kept in CSV)", n_zero_p, p_floor)
} else {
  "0"
}

summary_lines <- c(
  paste("Input file:               ", input_file),
  paste("Title:                    ", plot_title),
  paste("Total rows read:          ", total_raw),
  paste("Non-ADD rows excluded:    ", n_non_add),
  paste("Rows after TEST filter:   ", n_after_test),
  paste("Invalid/dropped rows:     ", n_invalid),
  paste("Zero P-values:            ", zero_p_msg),
  paste("Valid SNPs (denominator): ", n_valid),
  paste("Unique SNPs (valid rows): ", n_unique_snp),
  paste("CHR outside 1-26:         ", n_non_human_chr),
  paste("Lambda GC (lower.tail=F): ", ifelse(is.finite(lambda_gc), sprintf("%.3f", lambda_gc), "NA")),
  paste("Bonferroni threshold:     ", formatC(bonf_thresh, format = "e", digits = 3), " (0.05 / n_valid)"),
  paste("Suggestive threshold:     ", formatC(sugg_thresh, format = "e", digits = 2)),
  paste("Significant SNPs:         ", nrow(sig_snps))
)
writeLines(summary_lines, file.path(output_dir, "summary.txt"))

cat("\n--- Done ---\n")
cat(paste(summary_lines, collapse = "\n"), "\n")
cat("Saved to:", output_dir, "\n")
