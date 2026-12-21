# Clonal order of SRSF2 and its partners in the IWG-PM cohort, using variant allele fractions (VAF) of the
# public IWG-PM release (cBioPortal mds_iwg_2022; same sample identifiers). VAF of X-linked genes in males is halved
# so that it estimates the clonal fraction on the same scale as heterozygous autosomal variants.
ROOT <- Sys.getenv("MARCS_ROOT", normalizePath("."))
suppressPackageStartupMessages({library(data.table)})
OUT <- file.path(ROOT, "analyses/srsf2_dominant/results"); S <- "SRSF2-dominant"; TOL <- 0.05
g  <- fread(file.path(OUT, "C0_patient_groups.csv"))
cl <- fread(file.path(ROOT, "data/cohorts/iwgpm.csv"))[, .(ID, sex)]
mu <- fread(file.path(ROOT, "data/public_vaf/mds_iwg_2022_mutations.csv"))[!type %in% c("Intron","5'Flank","3'Flank","Silent","Splice_Region","3'UTR","5'UTR")]
xg <- c("STAG2","BCOR","BCORL1","ZRSR2","PHF6","KDM6A","SMC1A","ATRX")
mu <- merge(mu, cl, by.x = "sample", by.y = "ID")
mu[, avaf := fifelse(gene %in% xg & sex == "male", vaf / 2, vaf)]
top <- mu[, .(vaf = max(avaf)), by = .(ID = sample, gene)]               # largest clone per gene
x <- merge(top, g[cohort == "IWG-PM"], by = "ID")
sr <- x[gene == "SRSF2", .(ID, vsr = vaf)]
x <- merge(x, sr, by = "ID")                                             # SRSF2-mutated patients with SRSF2 VAF
x[, grp := fifelse(inS == 1, S, fifelse(marcs_class == "TET2-dominant", "TET2-dominant", "other classes"))]
pt <- unique(x[, .(ID, grp, dx, vsr)])
cat("SRSF2-mutated IWG-PM patients with VAF:\n"); print(table(pt$grp, pt$dx))

## V1. SRSF2 VAF and whether SRSF2 is the dominant (largest, within tolerance) clone
dom <- x[, .(vsr = vsr[1], vmax_other = if (.N > 1) max(vaf[gene != "SRSF2"]) else NA_real_, n_other = sum(gene != "SRSF2")), by = .(ID, grp, dx)]
dom[, srsf2_dominant_clone := is.na(vmax_other) | vsr >= vmax_other - TOL]
dom[, srsf2_strictly_larger := !is.na(vmax_other) & vsr > vmax_other + TOL]
v1 <- dom[, .(n = .N, SRSF2_VAF_median = median(vsr), q1 = quantile(vsr, .25), q3 = quantile(vsr, .75),
              pct_SRSF2_dominant = round(100 * mean(srsf2_dominant_clone), 1),
              pct_SRSF2_larger_than_all = round(100 * mean(srsf2_strictly_larger), 1)), by = grp]
v1dx <- dom[dx %in% c("MDS","CMML","MDS/AML"), .(n = .N, SRSF2_VAF_median = median(vsr), pct_SRSF2_dominant = round(100*mean(srsf2_dominant_clone),1)), by = .(grp, dx)][order(grp, dx)]
tt <- with(dom[grp != "other classes"], fisher.test(table(grp, srsf2_dominant_clone)))
wt <- with(dom[grp != "other classes"], wilcox.test(vsr ~ grp))
print(v1); print(v1dx); cat(sprintf("SRSF2 dominant clone, class vs TET2-dominant: OR %.2f (%.2f-%.2f), p=%.2g; SRSF2 VAF Wilcoxon p=%.2g\n",
                                   tt$estimate, tt$conf.int[1], tt$conf.int[2], tt$p.value, wt$p.value))

## V2. Pairwise order of SRSF2 with each partner: partner subclonal (VAF < SRSF2 - tol), equal, or larger (> SRSF2 + tol)
partners <- c("ASXL1","STAG2","RUNX1","IDH2","IDH1","TET2","BCOR","EZH2","NRAS","KRAS","CBL","ETV6","DNMT3A","CEBPA","U2AF1","ZRSR2","SETBP1")
v2 <- x[gene %in% partners, .(n = .N, partner_subclonal = round(100 * mean(vaf < vsr - TOL), 1),
                              similar = round(100 * mean(abs(vaf - vsr) <= TOL), 1),
                              partner_larger = round(100 * mean(vaf > vsr + TOL), 1),
                              median_diff = round(median(vaf - vsr), 3),
                              p_sign = if (.N >= 5) binom.test(sum(vaf < vsr), sum(vaf != vsr))$p.value else NA_real_),
         by = .(grp, gene)][n >= 5][order(gene, grp)]
print(v2, digits = 3)
fwrite(v1, file.path(OUT, "V1_SRSF2_VAF_dominance_by_group.csv")); fwrite(v1dx, file.path(OUT, "V1b_SRSF2_VAF_by_group_diagnosis.csv"))
fwrite(v2, file.path(OUT, "V2_SRSF2_partner_clonal_order.csv"))
fwrite(data.table(test = c("SRSF2 dominant clone, class vs TET2-dominant (Fisher)", "SRSF2 VAF, class vs TET2-dominant (Wilcoxon)"),
                  OR = c(tt$estimate, NA), lo = c(tt$conf.int[1], NA), hi = c(tt$conf.int[2], NA), p = c(tt$p.value, wt$p.value)),
       file.path(OUT, "V1c_tests.csv"))

## V3. Patients carrying both SRSF2 and TET2: is TET2 the earlier (larger) clone? Class versus TET2-dominant
tb <- x[gene == "TET2" & grp != "other classes"][, tet2_first := vaf > vsr + TOL]
f <- fisher.test(table(tb$grp, tb$tet2_first))
v3 <- tb[, .(n = .N, pct_TET2_larger = round(100 * mean(tet2_first), 1), median_TET2_minus_SRSF2 = round(median(vaf - vsr), 3)), by = grp]
v3[, `:=`(OR_TET2dom_vs_class = f$estimate, lo = f$conf.int[1], hi = f$conf.int[2], p = f$p.value)]
print(v3); fwrite(v3, file.path(OUT, "V3_TET2_SRSF2_order_class_vs_TET2dominant.csv"))
