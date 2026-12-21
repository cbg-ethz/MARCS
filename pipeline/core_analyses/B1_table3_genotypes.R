# Paths resolved relative to MARCS_ROOT (repository root).
MARCS_ROOT <- Sys.getenv("MARCS_ROOT", unset = "")
if (!nzchar(MARCS_ROOT)) {
  wd <- normalizePath(getwd(), mustWork=TRUE)
  while (!file.exists(file.path(wd,"MARCS_REPOSITORY")) && dirname(wd)!=wd) wd <- dirname(wd)
  if (!file.exists(file.path(wd,"MARCS_REPOSITORY"))) stop("Run from code_github or set MARCS_ROOT")
  MARCS_ROOT <- wd
}
MARCS_ROOT <- normalizePath(MARCS_ROOT, mustWork=TRUE)
#!/usr/bin/env Rscript
# B1 — Table 3: therapy-relevant genotypes by MARCS class (n, % of class) + reverse table
# Source: the 44 binary class-learning features of the frozen cohort (no modelling).
source(file.path(MARCS_ROOT, "pipeline/core_analyses/00_setup.R"))
source(file.path(MARCS_ROOT, "pipeline/core_analyses/B0_labels_B.R"))
suppressPackageStartupMessages({ library(ggplot2) })
SCRIPT <- "B1_table3_genotypes.R"

b <- function(x) { x <- as.integer(x); x[is.na(x)] <- 0L; x }
# Composite definitions (stated in the table legend)
master$KMT2A_r  <- as.integer(b(master$t.9.11.) == 1 | b(master$t.v.11.) == 1)     # UNION, not sum
master$CBF      <- as.integer(b(master$inv.16.) == 1 | b(master$t.8.21.) == 1)
RAS_GENES <- c("NRAS","KRAS","PTPN11","CBL","NF1","KIT","JAK2","MPL")
master$RAS_sig  <- as.integer(rowSums(sapply(RAS_GENES, function(g) b(master[[g]]))) > 0)
master$IDH1or2  <- as.integer(b(master$IDH1) == 1 | b(master$IDH2) == 1)
master$IDH_both <- as.integer(b(master$IDH1) == 1 & b(master$IDH2) == 1)

GENO <- c(NPM1 = "NPM1", FLT3 = "FLT3 (ITD/TKD not distinguishable)", IDH1 = "IDH1", IDH2 = "IDH2",
          IDH1or2 = "IDH1 or IDH2", TP53 = "TP53", KMT2A_r = "KMT2A rearrangement (t(9;11) or t(v;11))",
          CBF = "Core-binding factor (inv(16) or t(8;21))",
          RAS_sig = "RAS/signaling composite (NRAS, KRAS, PTPN11, CBL, NF1, KIT, JAK2, MPL)",
          CEBPA = "CEBPA", complex = "Complex karyotype", X.7 = "-7/del(7q)", X.5 = "-5/del(5q)", X.17 = "-17/del(17p)")

# overlap of the two KMT2A features (why union matters)
kmt2a_overlap <- data.frame(t911 = sum(b(master$t.9.11.)), tv11 = sum(b(master$t.v.11.)),
                            both = sum(b(master$t.9.11.) == 1 & b(master$t.v.11.) == 1), union = sum(master$KMT2A_r))
write_tbl(kmt2a_overlap, "B1_kmt2a_feature_overlap.csv")
# t(9;11) and t(v;11) overlap by cohort (coding differs between source cohorts?)
write_tbl(as.data.frame.matrix(table(master$cohort, paste0("t911=", b(master$t.9.11.), "_tv11=", b(master$t.v.11.)))) %>%
            tibble::rownames_to_column("cohort"), "B1_kmt2a_coding_by_cohort.csv")

# ---- long table: class x genotype -------------------------------------------
cls <- c(CLASS_LEVELS, "Total")
long <- do.call(rbind, lapply(names(GENO), function(g) {
  v <- b(master[[g]])
  do.call(rbind, lapply(cls, function(cl) {
    idx <- if (cl == "Total") rep(TRUE, nrow(master)) else master$class == cl
    data.frame(class = cl, genotype = g, genotype_label = GENO[[g]], n_class = sum(idx), n_pos = sum(v[idx]),
               pct_of_class = 100 * sum(v[idx]) / sum(idx), stringsAsFactors = FALSE)
  }))
}))
# reverse: % of all carriers of the genotype that fall in each class
tot <- long %>% filter(class == "Total") %>% select(genotype, n_total_pos = n_pos)
long <- long %>% left_join(tot, by = "genotype") %>% mutate(pct_of_genotype = 100 * n_pos / n_total_pos)
write_tbl(long, "B1_table3_long.csv")

# wide n (%) table
cell <- function(n, p) sprintf("%d (%.1f)", n, p)
wide <- long %>% mutate(cell = cell(n_pos, pct_of_class)) %>%
  select(class, n_class, genotype, cell) %>% pivot_wider(names_from = genotype, values_from = cell) %>%
  mutate(class = factor(class, levels = cls)) %>% arrange(class)
write_tbl(wide, "B1_table3_wide_n_pct.csv")
wide_rev <- long %>% mutate(cell = cell(n_pos, pct_of_genotype)) %>%
  select(genotype_label, n_total_pos, class, cell) %>% filter(class != "Total") %>%
  pivot_wider(names_from = class, values_from = cell)
write_tbl(wide_rev, "B1_table3_reverse_row_pct.csv")

# markdown
md <- c("**Table 3. Therapy-relevant genotypes by MARCS class.** Values are n (% of class). FLT3 is a binary gene-level call (ITD and TKD are not distinguishable in the harmonized data). KMT2A rearrangement = union of the t(9;11) and t(v;11) features. Core-binding factor = inv(16)/t(16;16) or t(8;21). RAS/signaling composite = any of NRAS, KRAS, PTPN11, CBL, NF1, KIT, JAK2, MPL. Cytogenetic lesions are the binary class-learning features (-7/del(7q), -5/del(5q), -17/del(17p), complex karyotype). All 44 features were available for all 7,180 patients (see B1 panel-coverage note).", "",
        paste0("| Class | n | ", paste(GENO, collapse = " | "), " |"),
        paste0("|", paste(rep("---", length(GENO) + 2), collapse = "|"), "|"))
for (i in seq_len(nrow(wide))) md <- c(md, paste0("| ", wide$class[i], " | ", wide$n_class[i], " | ", paste(wide[i, names(GENO)], collapse = " | "), " |"))
md <- c(md, "", "**Reverse table: distribution of each genotype across classes (row %).**", "",
        paste0("| Genotype | n carriers | ", paste(CLASS_LEVELS, collapse = " | "), " |"),
        paste0("|", paste(rep("---", length(CLASS_LEVELS) + 2), collapse = "|"), "|"))
for (i in seq_len(nrow(wide_rev))) md <- c(md, paste0("| ", wide_rev$genotype_label[i], " | ", wide_rev$n_total_pos[i], " | ", paste(wide_rev[i, CLASS_LEVELS], collapse = " | "), " |"))
writeLines(md, file.path(PATHS$tables, "B1_table3.md"))

# ---- heatmap ----------------------------------------------------------------
hm <- long %>% filter(class != "Total") %>%
  mutate(class = factor(class, levels = rev(CLASS_LEVELS)), genotype = factor(genotype, levels = names(GENO)))
p <- ggplot(hm, aes(genotype, class, fill = pct_of_class)) + geom_tile(colour = "white") +
  geom_text(aes(label = sprintf("%.0f", pct_of_class)), size = 3) +
  scale_fill_gradient(low = "#f7f7f7", high = "#9B2226", name = "% of class") +
  scale_x_discrete(labels = c("NPM1","FLT3","IDH1","IDH2","IDH1/2","TP53","KMT2A-r","CBF","RAS/signaling","CEBPA","Complex","-7/7q","-5/5q","-17/17p")) +
  labs(x = NULL, y = NULL, title = "Therapy-relevant genotypes by MARCS class (% of class)") +
  theme_minimal(base_size = 11) + theme(axis.text.x = element_text(angle = 40, hjust = 1), panel.grid = element_blank())
ggsave(file.path(PATHS$figures, "B1_table3_heatmap.png"), p, width = 10, height = 5.5, dpi = 300)
ggsave(file.path(PATHS$figures, "B1_table3_heatmap.pdf"), p, width = 10, height = 5.5)

# ---- panel coverage by cohort -------------------------------------------------
# NA counts per feature per cohort in the master table + zero-frequency features per cohort
cov <- do.call(rbind, lapply(FEAT44, function(f) {
  v <- master[[f]]
  data.frame(feature = f, label = feature_names[[f]],
             n_NA_total = sum(is.na(v)),
             freq_Tazi = mean(v[master$cohort == "Tazi"], na.rm = TRUE), freq_Bernard = mean(v[master$cohort == "Bernard"], na.rm = TRUE),
             freq_Kewan = mean(v[master$cohort == "Kewan"], na.rm = TRUE),
             n_Tazi = sum(v[master$cohort == "Tazi"], na.rm = TRUE), n_Bernard = sum(v[master$cohort == "Bernard"], na.rm = TRUE),
             n_Kewan = sum(v[master$cohort == "Kewan"], na.rm = TRUE), stringsAsFactors = FALSE)
}))
cov$zero_in_cohort <- apply(cov[, c("n_Tazi","n_Bernard","n_Kewan")], 1, function(r) paste(c("Tazi","Bernard","Kewan")[r == 0], collapse = ";"))
write_tbl(cov, "B1_feature_coverage_by_cohort.csv")
mbf <- read.csv(file.path(PATHS$may_tables, "missing_by_feature.csv"))
write_tbl(mbf[mbf$feature %in% c(FEAT44, feature_names), ], "B1_missing_by_feature_subset.csv")

# ---- headline numbers ---------------------------------------------------------
tot_idh <- sum(master$IDH1or2); k_idh <- sum(tapply(master$IDH1or2, master$class, sum) > 0)
top2 <- long %>% filter(genotype == "IDH1or2", class != "Total") %>% arrange(-pct_of_class) %>% head(2)
freeze("B1_IDH_mut_n", tot_idh, n = 7180, subset = "all", script = SCRIPT, note = "IDH1 and/or IDH2 mutated")
freeze("B1_IDH_classes_represented", k_idh, n = 7180, subset = "all", script = SCRIPT)
freeze("B1_IDH_top1_class", top2$class[1], n = top2$n_class[1], subset = "all", script = SCRIPT, note = sprintf("n=%d, %.1f%% of class", top2$n_pos[1], top2$pct_of_class[1]))
freeze("B1_IDH_top2_class", top2$class[2], n = top2$n_class[2], subset = "all", script = SCRIPT, note = sprintf("n=%d, %.1f%% of class", top2$n_pos[2], top2$pct_of_class[2]))
flt3 <- long %>% filter(genotype == "FLT3")
freeze("B1_FLT3_in_NPM1_class", flt3$n_pos[flt3$class == "NPM1-mutant AML"], n = 1145, subset = "NPM1-mutant AML", script = SCRIPT, note = sprintf("%.1f%%", flt3$pct_of_class[flt3$class == "NPM1-mutant AML"]))
freeze("B1_FLT3_in_spliceosome_class", flt3$n_pos[flt3$class == CLASS_LEVELS[3]], n = 913, subset = CLASS_LEVELS[3], script = SCRIPT, note = sprintf("%.1f%%", flt3$pct_of_class[flt3$class == CLASS_LEVELS[3]]))
tp <- long %>% filter(genotype == "TP53")
freeze("B1_TP53mut_total", tp$n_pos[tp$class == "Total"], n = 7180, subset = "all", script = SCRIPT)
freeze("B1_TP53mut_outside_TP53complex", tp$n_pos[tp$class == "Total"] - tp$n_pos[tp$class == "TP53-complex"], n = 7180, subset = "all", script = SCRIPT)
freeze("B1_TP53mut_in_TP53complex", tp$n_pos[tp$class == "TP53-complex"], n = 613, subset = "TP53-complex", script = SCRIPT, note = sprintf("%.1f%% of class", tp$pct_of_class[tp$class == "TP53-complex"]))
freeze("B1_KMT2A_union_n", kmt2a_overlap$union, n = 7180, subset = "all", script = SCRIPT, note = sprintf("t(9;11)=%d, t(v;11)=%d, both=%d", kmt2a_overlap$t911, kmt2a_overlap$tv11, kmt2a_overlap$both))
message("B1 done")
print(wide, width = 300)
print(kmt2a_overlap)
