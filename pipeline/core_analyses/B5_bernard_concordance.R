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
# B5 — Bernard (IWG-PM) molecular-group concordance: reproduce ARI/AMI/reclassification/LRT, then
#      c-index Bernard-alone / MARCS-alone / both on the SAME patients with bootstrap deltas; reverse LRT; Bersanelli check
source(file.path(MARCS_ROOT, "pipeline/core_analyses/00_setup.R"))
source(file.path(MARCS_ROOT, "pipeline/core_analyses/B0_labels_B.R"))
suppressPackageStartupMessages({ library(aricode) })
SCRIPT <- "B5_bernard_concordance.R"

bern <- read.csv(file.path(MARCS_ROOT, "data/source/Bernard_IWG-PM_MDS.csv"), check.names = FALSE, stringsAsFactors = FALSE)
bern <- bern[!duplicated(bern$ID), ]
# Bersanelli check: any column in Bernard file / IPSSM clinical / master resembling a Bersanelli group?
clin <- read.delim(PATHS$ipssm_clin, check.names = FALSE)
bers <- c(grep("ersan|GROUP|group|class|cluster|subtype", names(bern), value = TRUE), grep("ersan|GROUP|group|class|cluster|subtype", names(clin), value = TRUE), grep("ersan|GROUP|group|cluster", names(master), value = TRUE))
write_tbl(data.frame(candidate_columns = if (length(bers)) bers else "none"), "B5_bersanelli_column_search.csv")

mm <- merge(master[, c("ID", "class", "ClusterNum", "AGE", "cohort")], bern[, c("ID", "MOLECULAR_GROUP", "OS_YEARS", "OS_STATUS")], by = "ID")
mm <- mm[!is.na(mm$MOLECULAR_GROUP) & nzchar(mm$MOLECULAR_GROUP), ]
n_overlap <- nrow(mm)
ari <- ARI(as.integer(mm$class), as.integer(factor(mm$MOLECULAR_GROUP))); ami <- AMI(as.integer(mm$class), as.integer(factor(mm$MOLECULAR_GROUP))); nmi <- NMI(as.integer(mm$class), as.integer(factor(mm$MOLECULAR_GROUP)))
ct <- table(MARCS = mm$class, Bernard = mm$MOLECULAR_GROUP)
write_tbl(as.data.frame.matrix(ct) %>% tibble::rownames_to_column("MARCS_class"), "B5_bernard_crosstab.csv")
# compare with 27 Oct crosstab
ref <- read.csv(file.path(PATHS$rev27, "A_bernard_crosstab.csv"), check.names = FALSE, row.names = 1)
same_ct <- all(as.matrix(ref)[rownames(ct), colnames(ct)] == as.matrix(ct))
modal <- apply(ct, 2, function(col) rownames(ct)[which.max(col)])
mm$modal <- modal[mm$MOLECULAR_GROUP]; mm$discordant <- as.character(mm$class) != mm$modal
reclass <- mm %>% group_by(Bernard_group = MOLECULAR_GROUP) %>% summarise(n = n(), modal_MARCS = first(modal), n_discordant = sum(discordant), pct_discordant = 100 * mean(discordant)) %>% arrange(-n)
write_tbl(reclass, "B5_reclassification_table.csv")

# survival models on the identical set (OS from the Bernard file, OS_YEARS > 0 as in the 27 Oct script)
mm$OS_YEARS <- as.numeric(mm$OS_YEARS); mm$OS_STATUS <- as.integer(mm$OS_STATUS)
mc <- mm[!is.na(mm$OS_YEARS) & !is.na(mm$OS_STATUS) & mm$OS_YEARS > 0, ]
mc$MOLECULAR_GROUP <- factor(mc$MOLECULAR_GROUP); mc$class <- droplevels(mc$class)
# also check how many patients differ between Bernard-file OS and master OS
mm$OS_master <- master$OS_YEARS[match(mm$ID, master$ID)]
os_diff <- sum(abs(mm$OS_master - mm$OS_YEARS) > 1e-6, na.rm = TRUE)

fB <- coxph(Surv(OS_YEARS, OS_STATUS) ~ MOLECULAR_GROUP, data = mc, ties = "efron")
fM <- coxph(Surv(OS_YEARS, OS_STATUS) ~ class, data = mc, ties = "efron")
fBM <- coxph(Surv(OS_YEARS, OS_STATUS) ~ MOLECULAR_GROUP + class, data = mc, ties = "efron")
lrt <- function(f0, f1) { chi <- 2 * (f1$loglik[2] - f0$loglik[2]); df <- length(coef(f1)) - length(coef(f0)); c(chisq = chi, df = df, p = pchisq(chi, df, lower.tail = FALSE)) }
l1 <- lrt(fB, fBM); l2 <- lrt(fM, fBM)
lrt_tab <- data.frame(comparison = c("Bernard -> Bernard + MARCS (forward, 27 Oct)", "MARCS -> MARCS + Bernard (reverse)"),
                      n = fBM$n, events = fBM$nevent, chisq = c(l1["chisq"], l2["chisq"]), df = c(l1["df"], l2["df"]), p = c(l1["p"], l2["p"]),
                      c_base = c(concordance(fB)$concordance, concordance(fM)$concordance), c_both = concordance(fBM)$concordance,
                      AIC_base = c(AIC(fB), AIC(fM)), AIC_both = AIC(fBM), delta_AIC = c(AIC(fB) - AIC(fBM), AIC(fM) - AIC(fBM)))
write_tbl(lrt_tab, "B5_lrt_forward_reverse.csv")
# df note: Bernard groups present
ngrp <- nlevels(mc$MOLECULAR_GROUP); ncl <- nlevels(mc$class)

# c-indices on the same patients + bootstrap (B=1000, 2 cores)
set.seed(20261102)
bc <- boot_cindex(mc, c(Bernard = "MOLECULAR_GROUP", MARCS = "class", Both = "MOLECULAR_GROUP + class"), B = 1000)
write_tbl(bc$cindex, "B5_cindex_same_patients.csv"); write_tbl(bc$delta, "B5_cindex_bootstrap_deltas.csv")
# age-adjusted versions
bc2 <- boot_cindex(mc, c(Age = "AGE", Bernard_age = "MOLECULAR_GROUP + AGE", MARCS_age = "class + AGE", Both_age = "MOLECULAR_GROUP + class + AGE"), B = 1000)
write_tbl(bc2$cindex, "B5_cindex_same_patients_age_adjusted.csv"); write_tbl(bc2$delta, "B5_cindex_bootstrap_deltas_age_adjusted.csv")
# cross-validated c-index (10-fold x 5) as an optimism check
cv <- rbind(cv_cindex(mc, "MOLECULAR_GROUP"), cv_cindex(mc, "class"), cv_cindex(mc, "MOLECULAR_GROUP + class"))
cv$model <- c("Bernard", "MARCS", "Both"); write_tbl(cv, "B5_cindex_cv.csv")

summ <- data.frame(n_overlap = n_overlap, n_cox = fBM$n, events = fBM$nevent, ARI = ari, AMI = ami, NMI = nmi, pct_reclassified = 100 * mean(mm$discordant), n_reclassified = sum(mm$discordant),
                   crosstab_identical_to_27oct = same_ct, OS_differs_from_master_n = os_diff, n_bernard_groups = ngrp, n_marcs_classes = ncl)
write_tbl(summ, "B5_summary.csv")

freeze("B5_n_overlap", n_overlap, subset = "master x Bernard MOLECULAR_GROUP", script = SCRIPT)
freeze("B5_ARI", ari, n = n_overlap, subset = "Bernard overlap", script = SCRIPT, note = sprintf("AMI %.4f NMI %.4f", ami, nmi))
freeze("B5_pct_reclassified", 100 * mean(mm$discordant), n = n_overlap, subset = "Bernard overlap", script = SCRIPT, note = sprintf("n=%d", sum(mm$discordant)))
freeze("B5_forward_LRT_chisq", l1["chisq"], n = fBM$n, events = fBM$nevent, subset = "Bernard overlap with OS>0", script = SCRIPT, note = sprintf("df=%d P=%.3g; c %.4f -> %.4f", l1["df"], l1["p"], lrt_tab$c_base[1], lrt_tab$c_both[1]))
freeze("B5_reverse_LRT_chisq", l2["chisq"], n = fBM$n, events = fBM$nevent, subset = "Bernard overlap with OS>0", script = SCRIPT, note = sprintf("df=%d P=%.3g; c %.4f -> %.4f", l2["df"], l2["p"], lrt_tab$c_base[2], lrt_tab$c_both[2]))
for (i in seq_len(nrow(bc$cindex))) freeze(paste0("B5_cindex_", bc$cindex$model[i]), bc$cindex$c_apparent[i], n = bc$cindex$n[i], events = bc$cindex$events[i], subset = "Bernard overlap with OS>0", script = SCRIPT, note = sprintf("bootstrap 95%% CI %.4f-%.4f (B=1000)", bc$cindex$c_boot_lo[i], bc$cindex$c_boot_hi[i]))
for (i in seq_len(nrow(bc$delta))) freeze(paste0("B5_delta_c_", bc$delta$model_b[i], "_minus_", bc$delta$model_a[i]), bc$delta$delta_c_apparent[i], n = bc$delta$n[i], events = bc$delta$events[i], subset = "Bernard overlap with OS>0", script = SCRIPT, note = sprintf("bootstrap 95%% CI %.4f to %.4f; boot P=%.3g", bc$delta$delta_lo[i], bc$delta$delta_hi[i], bc$delta$p_boot_two_sided[i]))
message("B5 done"); print(summ); print(reclass); print(lrt_tab); print(bc$cindex); print(bc$delta); print(bc2$cindex[, 1:7]); print(bc2$delta[, c(1, 2, 5, 6, 7, 9)]); print(cv); print(bers)
