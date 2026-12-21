MARCS_ROOT <- Sys.getenv("MARCS_ROOT", "../..")   # run from analyses/sensitivity_flt3_haemoglobin/: Rscript code/<script>.R
source("code/score.R")
m <- read.csv(file.path(MARCS_ROOT, "data/curated/master_v3.csv"), stringsAsFactors = FALSE, na.strings = c("", "NA"))
m <- m[match(rownames(Xtr), m$ID), ]; stopifnot(identical(m$ID, rownames(Xtr)))
for (v in c("HB","HB_raw")) { h <- suppressWarnings(as.numeric(m[[v]])); cat(v, "NA", sum(is.na(h)), " >25:", sum(h > 25, na.rm=TRUE),
  " reproduces input:", sum(as.integer(h > 9.445) == Xtr[, "HB"], na.rm=TRUE), "\n") }
h <- as.numeric(m$HB_raw); if (sum(as.integer(h > 9.445) == Xtr[,"HB"], na.rm=TRUE) < 7180) h <- as.numeric(m$HB)
cat("cohort of >25:"); print(table(m$cohort[h > 25], m$in_Tazi_NCRIUK_AML[h > 25]))
hf <- ifelse(h > 25, h / 10, h)
Xn <- Xtr; Xn[, "HB"] <- as.integer(hf > 9.445)
cat("inputs changed:", sum(Xn[, "HB"] != Xtr[, "HB"]), "\n")
p <- assign_probs(Xn); a <- max.col(p, ties.method = "first")
ch <- which(a != f$clustermembership)
cat("class changed:", length(ch), "\n")
map <- setNames(m$MARCS_class, m$ClusterNum)[!duplicated(m$ClusterNum)]
out <- data.frame(ID = rownames(Xtr)[ch], cohort = m$cohort[ch], HB_recorded = h[ch], HB_corrected = hf[ch],
  from = map[as.character(f$clustermembership[ch])], to = map[as.character(a[ch])], post_to = round(p[cbind(ch, a[ch])], 3),
  WHO22s = m$WHO22s[ch], ELN2022 = m$eln2022_s6[ch], TreatmentGroup = m$TreatmentGroup[ch])
print(out)
dir.create("out", showWarnings = FALSE)
write.csv(out, "results/HB1_class_changes.csv", row.names = FALSE)
corr <- data.frame(ID = rownames(Xtr), HB_corrected = hf, HB_input_published = Xtr[, "HB"], HB_input_corrected = Xn[, "HB"],
  MARCS_class_published = map[as.character(f$clustermembership)], MARCS_class_corrected = map[as.character(a)],
  max_posterior_corrected = round(apply(p, 1, max), 4))
write.csv(corr, "results/HB2_corrected_assignments_7180.csv", row.names = FALSE)
# Table 1 medians after conversion
med <- function(x) sprintf("%.1f (%.1f–%.1f)", median(x, na.rm=TRUE), quantile(x, .25, na.rm=TRUE), quantile(x, .75, na.rm=TRUE))
cat("Hb medians recorded: total", med(h), " corrected total", med(hf), "\n")
for (c in unique(m$cohort)) cat(c, "recorded", med(h[m$cohort == c]), " corrected", med(hf[m$cohort == c]), "\n")
