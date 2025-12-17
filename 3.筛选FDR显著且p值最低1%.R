dat <- read.table(
  "combined_mean_pvalues_MR_bio21.tsv",
  header = TRUE,
  sep = "\t",
  stringsAsFactors = FALSE
)
##去除无用列
dat$position <- NULL
dat$FDR <- p.adjust(dat$mean_pvalue, method = "BH")
p_cutoff_1pct <- quantile(dat$mean_pvalue, 0.01, na.rm = TRUE)
candidate_snps <- subset(
  dat,
  FDR < 0.05 & mean_pvalue <= p_cutoff_1pct
)
write.table(
  candidate_snps,
  file = "MR_Prec_LFMM_FDR_top1pct.tsv",
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)
