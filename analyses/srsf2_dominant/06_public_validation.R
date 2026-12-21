# Independent test of the SRSF2 sub-characterisation in two public cohorts (Supplementary Methods S-M17):
#   mds_mskcc_2020 (MSK; MDS, CMML, AML, MPN; diagnosis and variant allele fractions in a subset)
#   aml_ohsu_2022  (Beat AML; AML with variant allele fractions and overall survival)
# Hypotheses from the discovery data: (H1) SRSF2 is the dominant clone and ASXL1, RUNX1, STAG2, BCOR and RAS-pathway
# mutations are subclonal to it, whereas TET2 is often the larger clone; (H2) within SRSF2-mutated disease,
# RAS-pathway, STAG2 and ETV6 mutations shorten survival while IDH2 does not; (H3) RAS-pathway mutations mark
# monocytic (CMML) presentation. Run from the repository root; needs 05_public_validation.py first.
ROOT <- Sys.getenv("MARCS_ROOT", normalizePath("."))
suppressPackageStartupMessages({library(data.table); library(survival); library(splines)})
OUT <- file.path(ROOT, "analyses/srsf2_dominant/results"); V <- file.path(ROOT, "data/public_vaf")
set.seed(20261216)
XG <- c("STAG2","BCOR","BCORL1","ZRSR2","PHF6","KDM6A","SMC1A","ATRX")   # X-linked: VAF halved in men
RASG <- c("NRAS","KRAS","PTPN11","CBL","NF1")

load_study <- function(s) {
  mu <- fread(file.path(V, paste0(s, "_mutations.csv")))
  cl <- fread(file.path(V, paste0(s, "_clinical.csv")))
  mu <- mu[gene != ""]
  list(mu = mu, cl = cl)
}

## ---------------------------------------------------------------- H1: clonal order
clonal <- function(mu, cl, label, sexcol = NULL) {
  m <- copy(mu)[!is.na(vaf) & vaf > 0]
  if (!is.null(sexcol) && sexcol %in% names(cl)) {
    male <- cl[get(sexcol) %in% c("Male","M","male"), sample]
    m[, avaf := fifelse(gene %in% XG & sample %in% male, vaf / 2, vaf)]
  } else m[, avaf := vaf]                       # sex unavailable: X-linked genes reported separately
  top <- m[, .(v = max(avaf)), by = .(sample, gene)]
  sr <- top[gene == "SRSF2", .(sample, vsr = v)]
  x <- merge(top[gene != "SRSF2"], sr, by = "sample")
  x[gene %in% RASG, gene := "RAS pathway"]
  x <- x[, .(v = max(v)), by = .(sample, gene, vsr)]
  res <- x[, .(n = .N,
               partner_smaller = round(100 * mean(v < vsr - 0.05), 1),
               similar = round(100 * mean(abs(v - vsr) <= 0.05), 1),
               partner_larger = round(100 * mean(v > vsr + 0.05), 1),
               median_diff = round(median(v - vsr), 3),
               p_sign = if (.N >= 8) binom.test(sum(v < vsr), sum(v != vsr))$p.value else NA_real_), by = gene]
  res <- res[n >= 8][order(-n)]
  res[, `:=`(cohort = label, x_linked = gene %in% XG, q = p.adjust(p_sign, "BH"))]
  dom <- x[, .(vsr = vsr[1], vmax = max(v)), by = sample][, .(n = .N, pct_SRSF2_dominant = round(100 * mean(vsr >= vmax - 0.05), 1))]
  list(res = res[, .(cohort, gene, n, partner_smaller, similar, partner_larger, median_diff, p_sign, q, x_linked)], dom = dom)
}

a <- load_study("mds_mskcc_2020"); b <- load_study("aml_ohsu_2022")
c1 <- clonal(a$mu, a$cl, "MSK (MDS/CMML/AML)")
c2 <- clonal(b$mu, b$cl, "Beat AML", "SEX")
h1 <- rbind(c1$res, c2$res)
fwrite(h1, file.path(OUT, "E1_public_clonal_order.csv"))
cat("H1. Clonal order of SRSF2 and its partners in the public cohorts\n")
cat("  SRSF2 is the largest clone (within 0.05): MSK", c1$dom$pct_SRSF2_dominant, "% of", c1$dom$n,
    "patients; Beat AML", c2$dom$pct_SRSF2_dominant, "% of", c2$dom$n, "\n")
print(h1, digits = 3)

## ---------------------------------------------------------------- H3: RAS pathway and monocytic presentation (MSK)
cl <- copy(a$cl)
cl[, dx := fcase(grepl("Chronic Myelomonocytic", CANCER_TYPE_DETAILED, TRUE) | DETAILED_CANCER_TYPE == "CMML", "CMML",
                 grepl("^AML|Acute [Mm]yelo", CANCER_TYPE_DETAILED), "AML",
                 grepl("Myelodysplastic|MDS|^R[AC]", CANCER_TYPE_DETAILED) | grepl("^MDS|^R[AC]", DETAILED_CANCER_TYPE), "MDS",
                 default = "other")]
PANEL <- c("SRSF2", RASG, "TET2","ASXL1","RUNX1","STAG2","IDH1","IDH2","SETBP1","JAK2","BCOR","EZH2","DNMT3A",
           "TP53","NPM1","FLT3","ETV6","U2AF1","SF3B1","ZRSR2","CEBPA","WT1","PHF6","CUX1","GATA2","KIT","MPL")
binary <- function(mu) {                      # one row per sample, one 0/1 column per panel gene
  g <- dcast(unique(mu[gene %in% PANEL, .(sample, gene)]), sample ~ gene, fun.aggregate = length, value.var = "gene")
  gn <- setdiff(names(g), "sample")
  for (x in gn) g[, (x) := as.integer(get(x) > 0)]
  g[, RAS := as.integer(Reduce(`|`, lapply(intersect(RASG, gn), function(x) get(x) == 1)))]
  g[]
}
g <- binary(a$mu)
gn <- setdiff(names(g), "sample")
d <- merge(cl[, .(sample, dx)], g, by = "sample")
s <- d[SRSF2 == 1 & dx %in% c("MDS", "CMML", "AML")]
cat("\nH3. SRSF2-mutated patients in MSK by diagnosis:\n"); print(table(s$dx))
feats <- c("RAS", intersect(c("NRAS","KRAS","CBL","PTPN11","NF1","TET2","ASXL1","RUNX1","STAG2","IDH2","IDH1","SETBP1","JAK2","BCOR","EZH2","DNMT3A","TP53","NPM1","FLT3"), gn))
h3 <- rbindlist(lapply(feats, function(x) {
  sub <- s[dx %in% c("MDS", "CMML")]
  if (sum(sub[[x]]) < 3) return(NULL)
  tb <- table(factor(sub$dx == "CMML", c(FALSE, TRUE)), factor(sub[[x]], 0:1)); ft <- fisher.test(tb)
  data.table(feature = x, CMML_pct = round(100 * mean(sub[dx == "CMML"][[x]]), 1), MDS_pct = round(100 * mean(sub[dx == "MDS"][[x]]), 1),
             n_CMML = sum(sub$dx == "CMML"), n_MDS = sum(sub$dx == "MDS"), OR = unname(ft$estimate), lo = ft$conf.int[1], hi = ft$conf.int[2], p = ft$p.value)
}))
h3[, q := p.adjust(p, "BH")]
fwrite(h3[order(p)], file.path(OUT, "E2_public_MSK_CMML_vs_MDS.csv"))
cat("\nH3. Co-mutations in SRSF2-mutated CMML versus MDS (MSK):\n"); print(h3[order(p)], digits = 3)

## ---------------------------------------------------------------- H2: survival within SRSF2-mutated AML (Beat AML)
cb <- copy(b$cl)
gb <- binary(b$mu)
db <- merge(cb, gb, by = "sample")
db[, `:=`(t = suppressWarnings(as.numeric(OS_MONTHS)), e = as.integer(grepl("^1|DECEASED", OS_STATUS)),
          age = suppressWarnings(as.numeric(AGE_AT_DIAGNOSIS)), male = as.integer(SEX %in% c("Male","M")))]
db <- db[SRSF2 == 1 & !is.na(t) & t > 0 & !is.na(e) & !is.na(age)]
db <- db[!duplicated(db$sample)]
cat("\nH2. Beat AML, SRSF2-mutated patients with survival:", nrow(db), " deaths:", sum(db$e), "\n")
cand <- c("RAS", intersect(c("NRAS","KRAS","STAG2","ETV6","ASXL1","RUNX1","IDH2","IDH1","TET2","BCOR","DNMT3A","NPM1","FLT3","SETBP1"), names(db)))
cand <- cand[sapply(cand, function(x) sum(db[[x]]) >= 5)]
h2 <- rbindlist(lapply(cand, function(x) {
  fit <- coxph(as.formula(sprintf("Surv(t, e) ~ %s + age + male", x)), db); s <- summary(fit)$conf.int
  data.table(feature = x, carriers = sum(db[[x]]), n = nrow(db), deaths = fit$nevent,
             HR = s[x, 1], lo = s[x, 3], hi = s[x, 4], p = summary(fit)$coefficients[x, "Pr(>|z|)"])
}))
h2[, q := p.adjust(p, "BH")]
fwrite(h2[order(p)], file.path(OUT, "E3_public_BeatAML_OS.csv"))
cat("\nH2. Overall survival by co-mutation within SRSF2-mutated Beat AML (age, sex):\n"); print(h2[order(p)], digits = 3)
