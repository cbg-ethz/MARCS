# SRSF2-dominant disease: co-mutation pattern by diagnosis (MDS, CMML, MDS/AML, AML) and comparison with
# SRSF2-mutated patients assigned to other MARCS classes. Run from the repository root.
ROOT <- Sys.getenv("MARCS_ROOT", normalizePath("."))
suppressPackageStartupMessages({library(data.table)})
OUT <- file.path(ROOT, "analyses/srsf2_dominant/results"); dir.create(OUT, FALSE, TRUE)
num <- function(x) suppressWarnings(as.numeric(x))
S <- "SRSF2-dominant"

nm <- fread(file.path(ROOT, "docs/class_names.csv"))
m  <- fread(file.path(ROOT, "data/curated/master_v3.csv"))
coh <- rbindlist(lapply(c("iwgpm","kewan","tazi"), function(f) fread(file.path(ROOT, "data/cohorts", paste0(f, ".csv")))), fill = TRUE)
d <- merge(coh, m[, .(ID, ICC22s, WHO22s, iwg_molgroup, mono_abs, IPSSM_score, TG, eln2022_s6, internal = class_display_v3)], by = "ID")
stopifnot(nrow(d) == 7180)

genes <- c("ASXL1","BCOR","CBL","CEBPA","CUX1","DNMT3A","ETV6","EZH2","FLT3","GATA2","GNAS","IDH1","IDH2","JAK2","KIT",
           "KRAS","MPL","NF1","NPM1","NRAS","PHF6","PTPN11","RAD21","RUNX1","SF3B1","SRSF2","STAG2","TET2","TP53","U2AF1","WT1","ZRSR2")
cyto  <- grep("^cyto_", names(d), value = TRUE)
for (g in c(genes, cyto)) d[, (g) := as.integer(num(get(g)) > 0)]
d[, `:=`(RAS = as.integer(NRAS | KRAS | PTPN11 | CBL | NF1), IDH = as.integer(IDH1 | IDH2))]
feat <- c(genes, cyto, "RAS", "IDH")

# Diagnosis groups: CMML and MDS/MPN as recorded; MDS/AML = ICC 10-19% blasts; AML = AML cohorts and genetically defined AML.
d[, dx := fcase(diagnosis_family == "CMML", "CMML",
                diagnosis_family == "MDS/MPN", "MDS/MPN",
                diagnosis_family == "AML", "AML",
                grepl("^MDS/AML", ICC22s), "MDS/AML",
                diagnosis_family == "MDS", "MDS", default = "other")]
d[, inS := as.integer(marcs_class == S)]
fwrite(d[, .(ID, cohort, dx, marcs_class, inS)], file.path(OUT, "C0_patient_groups.csv"))

pct <- function(x) round(100 * mean(x, na.rm = TRUE), 1)
fis <- function(a, b) { t <- table(factor(a, 0:1), factor(b, 0:1)); f <- fisher.test(t); c(OR = unname(f$estimate), p = f$p.value) }

## C1. SRSF2-dominant: frequencies by diagnosis, and contrasts CMML vs MDS, AML vs MDS
s <- d[inS == 1 & dx %in% c("MDS","CMML","MDS/AML","AML")]
c1 <- rbindlist(lapply(feat, function(g) {
  fr <- s[, .(p = pct(get(g))), by = dx]; w <- setNames(fr$p, fr$dx)
  a <- fis(s[dx %in% c("MDS","CMML")]$dx == "CMML", s[dx %in% c("MDS","CMML")][[g]])
  b <- fis(s[dx %in% c("MDS","AML")]$dx == "AML",   s[dx %in% c("MDS","AML")][[g]])
  data.table(feature = g, MDS = w["MDS"], CMML = w["CMML"], MDS_AML = w["MDS/AML"], AML = w["AML"], all = pct(s[[g]]),
             OR_CMML_vs_MDS = a["OR"], p_CMML_vs_MDS = a["p"], OR_AML_vs_MDS = b["OR"], p_AML_vs_MDS = b["p"])
}))
c1[, `:=`(q_CMML_vs_MDS = p.adjust(p_CMML_vs_MDS, "BH"), q_AML_vs_MDS = p.adjust(p_AML_vs_MDS, "BH"))]
c1 <- c1[all >= 3 | MDS >= 5 | CMML >= 5 | AML >= 5][order(-all)]
fwrite(c1, file.path(OUT, "C1_SRSF2dominant_features_by_diagnosis.csv"))
cat("n SRSF2-dominant by diagnosis:\n"); print(table(s$dx)); print(c1[, 1:10], digits = 3)

## C2. All SRSF2-mutated patients: class distribution by diagnosis
sm <- d[SRSF2 == 1]
c2 <- dcast(sm[, .N, by = .(dx, marcs_class)], marcs_class ~ dx, value.var = "N", fill = 0)
fwrite(c2, file.path(OUT, "C2_SRSF2mutated_class_by_diagnosis.csv")); cat("\nSRSF2-mutated (n=", nrow(sm), ") by class and diagnosis:\n"); print(c2)

## C3. SRSF2-mutated: class members versus SRSF2-mutated in other classes (genotype and phenotype), within diagnosis
clin <- function(x) x[, .(n = .N, age = median(age_years, na.rm=TRUE), male = pct(sex == "male"), blasts = median(bm_blasts_pct, na.rm=TRUE),
                          hb = median(hb_g_dl, na.rm=TRUE), plt = median(plt_10e9_l, na.rm=TRUE), wbc = median(wbc_10e9_l, na.rm=TRUE),
                          mono = median(num(mono_abs), na.rm=TRUE), n_mut = median(rowSums(.SD)), ipssm = median(num(IPSSM_score), na.rm=TRUE)),
                      .SDcols = genes]
c3 <- rbind(cbind(dx = "all", sm[, clin(.SD), by = inS]),
            sm[dx %in% c("MDS","CMML","AML"), clin(.SD), by = .(dx, inS)])
fwrite(c3, file.path(OUT, "C3_SRSF2mutated_clinical_class_vs_other.csv")); cat("\nClinical, SRSF2-mutated, class (inS=1) vs other:\n"); print(c3)
c3g <- rbindlist(lapply(setdiff(feat, "SRSF2"), function(g) { f <- fis(sm$inS, sm[[g]])
  data.table(feature = g, in_class = pct(sm[inS==1][[g]]), other_classes = pct(sm[inS==0][[g]]), OR = f["OR"], p = f["p"]) }))
c3g[, q := p.adjust(p, "BH")]; c3g <- c3g[in_class >= 5 | other_classes >= 5][order(p)]
fwrite(c3g, file.path(OUT, "C3b_SRSF2mutated_genotype_class_vs_other.csv")); print(c3g, digits = 3)

## C4. Where SRSF2-mutated CMML goes, and CMML partner genes in class vs TET2-dominant
cm <- sm[dx == "CMML"]
cat("\nSRSF2-mutated CMML by class:\n"); print(cm[, .N, by = marcs_class][order(-N)])
c4 <- rbindlist(lapply(setdiff(feat, "SRSF2"), function(g) data.table(feature = g,
        SRSF2dom = pct(cm[marcs_class == S][[g]]), TET2dom = pct(cm[marcs_class == "TET2-dominant"][[g]]),
        other = pct(cm[!marcs_class %in% c(S, "TET2-dominant")][[g]]))))[pmax(SRSF2dom, TET2dom, other) >= 10]
fwrite(c4, file.path(OUT, "C4_SRSF2mutated_CMML_by_class.csv")); print(c4)

## C5. Correspondence with the IWG-PM and Tazi taxonomies
cat("\nIWG-PM group of SRSF2-dominant IWG-PM members:\n"); print(d[inS==1 & cohort=="IWG-PM", .N, by = iwg_molgroup][order(-N)][, pct := round(100*N/sum(N),1)][])
cat("\nShare of each IWG-PM group in SRSF2-dominant:\n"); print(d[cohort=="IWG-PM", .(n=.N, in_class = pct(inS)), by = iwg_molgroup][order(-in_class)])
tz <- fread(file.path(ROOT, "analyses/taxonomy_comparison/data/tazi_marcs_assignments.csv"))[, .(ID, tazi16)]
x <- merge(d[cohort == "Tazi"], tz, by = "ID", all.x = TRUE)
cat("\nTazi group of SRSF2-dominant Tazi members:\n"); print(x[inS==1, .N, by = tazi16][order(-N)][, pct := round(100*N/sum(N),1)][])
fwrite(rbind(d[inS==1 & cohort=="IWG-PM", .(taxonomy="IWG-PM", group=iwg_molgroup)][, .N, by=.(taxonomy,group)],
             x[inS==1, .(taxonomy="Tazi", group=tazi16)][, .N, by=.(taxonomy,group)]), file.path(OUT, "C5_SRSF2dominant_taxonomy_groups.csv"))
