# 14-13_callrate_by_group.R - Per-dog genotype call rate by ancestry group and purebred-like vs mixed-like (proxy for imputation confidence), and CSLB score distribution. See README.md.
library(data.table)

base_dir <- "/data/02_ByProject/DogAgingProject"
qc_dir <- file.path(base_dir, "GeneticData/analysis/04_GWAS_2023")
plink2 <- "/data/00_tools/plink2_linux_avx2_20231123/plink2"
final_prefix <- file.path(qc_dir, "03-3_maf0.01_hwe")
out_prefix <- file.path(qc_dir, "14-13")

smiss_final <- paste0(out_prefix, "_final.smiss")
if (!file.exists(smiss_final)) {
  st <- system2(plink2, c("--pfile", final_prefix, "--missing", "sample-only",
                          "--threads", "8", "--out", paste0(out_prefix, "_final")))
  if (st != 0) stop("plink2 --missing 실패")
}
fin <- fread(smiss_final, select = c("IID", "OBS_CT", "F_MISS"))
raw <- fread(file.path(qc_dir, "01-1_raw.smiss"), select = c("IID", "OBS_CT", "F_MISS"))
cat("최종:", nrow(fin), "마리,", fin$OBS_CT[1], "SNP / 원자료:", nrow(raw), "마리,", raw$OBS_CT[1], "SNP\n")

info <- fread(file.path(qc_dir, "00_all_total.csv"), select = c("IID", "Breed_Status", "admix_class", "top_pop"))
info[, GRP := fifelse(admix_class == "single_breed", top_pop, admix_class)]
pure <- fread(file.path(qc_dir, "00_keep_purelike.txt"), header = FALSE)
mix <- fread(file.path(qc_dir, "00_keep_mixlike.txt"), header = FALSE)
info[, genetic_type := fifelse(IID %in% pure[[2]], "purebred-like", fifelse(IID %in% mix[[2]], "mixed-like", NA_character_))]

dogs <- merge(fin[, .(IID, call_final = 1 - F_MISS)], raw[, .(IID, call_raw = 1 - F_MISS)], by = "IID", all.x = TRUE)
dogs <- merge(dogs, info, by = "IID", all.x = TRUE)
stopifnot(nrow(dogs) == 7115, !anyNA(dogs$genetic_type), !anyNA(dogs$admix_class), !anyNA(dogs$call_raw))
fwrite(dogs, paste0(out_prefix, "_callrate_dogs.csv"))

summ <- function(d, by_col, label) {
  d[, .(n = .N,
        final_median = median(call_final), final_q05 = quantile(call_final, 0.05), final_min = min(call_final),
        raw_median = median(call_raw), raw_q05 = quantile(call_raw, 0.05)),
    by = c(group = by_col)][, grouping := label][]
}
tab <- rbind(
  summ(dogs[, all := "all dogs"], "all", "all"),
  summ(dogs, "genetic_type", "genetic (COI)"),
  summ(dogs, "Breed_Status", "owner-reported"),
  summ(dogs, "admix_class", "largest ancestry proportion")
)
setcolorder(tab, c("grouping", "group"))
num <- names(tab)[sapply(tab, is.numeric) & names(tab) != "n"]
tab[, (num) := lapply(.SD, round, 4), .SDcols = num]
print(tab)
fwrite(tab, paste0(out_prefix, "_callrate_summary.csv"))

br <- dogs[admix_class == "single_breed", .(n = .N, final_median = median(call_final), final_min = min(call_final),
                                            raw_median = median(call_raw)), by = GRP][n >= 10][order(final_median)]
cat("품종 집단 수 (≥ 10마리):", nrow(br), "\n")
cat("품종 집단 중앙값 범위 (최종):", round(range(br$final_median), 4), "\n")
cat("품종 집단 중앙값 범위 (원자료):", round(range(br$raw_median), 4), "\n")
print(head(br, 5)); print(tail(br, 5))
fwrite(br, paste0(out_prefix, "_callrate_breeds.csv"))

w <- wilcox.test(call_final ~ genetic_type, data = dogs)
cat("순종형 vs 잡종형 최종 호출률 Wilcoxon p =", signif(w$p.value, 3), "\n")
cat("중앙값 차이 (잡종형 − 순종형):",
    round(median(dogs[genetic_type == "mixed-like", call_final]) - median(dogs[genetic_type == "purebred-like", call_final]), 5), "\n")

ph <- fread(file.path(qc_dir, "00_all_total.csv"), select = c("IID", "cslb_score", "age_cslb"))[IID %in% dogs$IID]
x <- ph$cslb_score
cslb <- data.table(n = length(x), median = median(x), q25 = quantile(x, 0.25), q75 = quantile(x, 0.75),
                   min = min(x), max = max(x), pct_34 = mean(x == 34) * 100, pct_ge50 = mean(x >= 50) * 100,
                   n_ge50 = sum(x >= 50), pct_ge50_age8 = mean(x[ph$age_cslb >= 8] >= 50) * 100,
                   skew = mean((x - mean(x))^3) / sd(x)^3)
print(cslb)
fwrite(cslb, paste0(out_prefix, "_cslb_distribution.csv"))
