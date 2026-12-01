# 14-14_geneset_q_tables.R - Multiple-testing tables for gene sets: q of prespecified sets per model, and top genome-wide sets with q, Bonferroni and permutation family-wise p. See README.md.
library(data.table)

base_dir <- "/data/02_ByProject/DogAgingProject"
qc_dir <- file.path(base_dir, "GeneticData/analysis/04_GWAS_2023")
out_prefix <- file.path(qc_dir, "14-14")

sets <- data.table(
  set = c("KEGG_cfa04713", "GO_0007623", "KEGG_cfa04710", "GO_0042752",
          "GWAS_chronotype_Jones2019", "GWAS_insomnia_Jansen2019", "GWAS_sleepdur_Dashti2019",
          "GWAS_AD_Bellenguez2022", "GWAS_cognition_Davies2018", "AGE_brain_Palmer2021",
          "SPLICE_neuronal_regulators", "GO_0048024", "KEGG_cfa03040", "GO_0000398"),
  name = c("Circadian entrainment (KEGG)", "Circadian rhythm", "Circadian rhythm (KEGG)", "Regulation of circadian rhythm",
           "Chronotype GWAS genes", "Insomnia GWAS genes", "Sleep duration GWAS genes",
           "Alzheimer's disease GWAS genes", "Cognitive ability GWAS genes", "Brain ageing signature",
           "Neuronal splicing regulators", "Regulation of mRNA splicing", "Spliceosome (KEGG)", "mRNA splicing"))
models <- c(main = "All dogs", young8 = "< 8 y", age8 = "≥ 8 y", sex_m = "Males", sex_f = "Females",
            purelike = "Purebred-like", mixlike = "Mixed-like", wt_t1 = "Light", wt_t2 = "Middle", wt_t3 = "Heavy",
            int_age = "SNP × age", bin_age8 = "≥ 8 y, binary")

s1 <- fread(file.path(qc_dir, "06-5_stage1.csv"))[, .(run = "main", set, q)]
s2 <- fread(file.path(qc_dir, "06-5_stage2.csv"))[run == "int_age", .(run, set, q)]
s3 <- fread(file.path(qc_dir, "06-5_stage3.csv"))[kind == "model", .(run, set, q = q_run)]
qq <- rbind(s1, s2, s3)[run %in% names(models)]
stopifnot(nrow(qq) == 14 * length(models), all(qq$set %in% sets$set))
fmt_q <- function(x) ifelse(x < 0.1, as.character(signif(x, 2)), formatC(x, format = "f", digits = 2))
qq[, q_txt := fmt_q(q)]
tc <- dcast(qq, set ~ run, value.var = "q_txt")
tc <- merge(sets, tc, by = "set", sort = FALSE)[match(sets$set, set)]
setcolorder(tc, c("set", "name", names(models)))
setnames(tc, names(models), unname(models))
tc[, set := NULL]
setnames(tc, "name", "Gene set")
print(tc)
cat("q < 0.05:\n"); print(qq[q < 0.05])
fwrite(tc, paste0(out_prefix, "_TableS3c.csv"))

aux <- fread(cmd = paste("zcat", shQuote(file.path(qc_dir, "06-5_aux.csv.gz"))))
info <- fread(file.path(qc_dir, "06-4_aux_info.csv"), select = c("set", "source", "name"))
nul <- fread(file.path(qc_dir, "06-5_aux_null.csv"))
n_sets <- aux[run == "main", .N]
stopifnot(n_sets == 5558, nrow(nul) == 20)

top <- aux[run == "main"][order(P)][1:10, .(set, NGENES, P, q = q_run)]
top[, rank := .I]
top[, p_bonf := pmin(1, P * n_sets)]
top[, p_perm := (1 + sapply(P, function(p) sum(nul$min_p <= p))) / (1 + nrow(nul))]
strat <- dcast(aux[run %in% c("sex_m", "sex_f", "purelike", "mixlike") & set %in% top$set, .(set, run, P)], set ~ run, value.var = "P")
top <- merge(top, strat, by = "set")
top <- merge(top, info, by = "set", all.x = TRUE)[order(rank)]
top[, id := fifelse(grepl("^GO_", set), sub("GO_", "GO:", set), sub("KEGG_", "KEGG ", set))]

gl <- readLines(file.path(qc_dir, "06-4_sets_aux.txt"))
genes_of <- function(s) sort(strsplit(grep(paste0("^", s, "[[:space:]]"), gl, value = TRUE), "[[:space:]]+")[[1]][-1])
g1 <- lapply(top$set[1:5], genes_of)
cat("1–5위 유전자 집합 동일:", all(sapply(g1, identical, g1[[1]])), "\n")

fp <- function(x) ifelse(x < 0.001, formatC(x, format = "e", digits = 1), signif(x, 2))
td <- top[, .(Rank = rank, `Gene set` = paste0(name, " (", id, ")"), Genes = NGENES,
              p = fp(P), q = signif(q, 2), `Bonferroni p` = signif(p_bonf, 2), `Permutation p` = signif(p_perm, 2),
              Males = fp(sex_m), Females = fp(sex_f), `Purebred-like` = fp(purelike), `Mixed-like` = fp(mixlike))]
print(td)
fwrite(td, paste0(out_prefix, "_TableS3d.csv"))
