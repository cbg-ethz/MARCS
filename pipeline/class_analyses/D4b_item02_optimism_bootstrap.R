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
# D4b_item02_optimism_bootstrap.R — item 2: 500-resample (Harrell) optimism correction of transformation discrimination
#   Fine-Gray reference (IPSS-M RCS + age RCS + sex) vs extended (+ class), n = 2,200 (D4 data).
#   Metrics: Wolbers C (tau 5 y and untruncated), Blanche td-AUC at 2 and 5 y (AUC_1: controls event-free; AUC_2: controls event-free or competing event).
#   Each resample: refit both models; optimism = metric(boot model, boot data) - metric(boot model, original data). Usage: Rs D4b... [B]
source(file.path(MARCS_ROOT, "pipeline/class_analyses/C0v3_setup_labels.R")); source(file.path(MARCS_ROOT, "pipeline/class_analyses/D_helpers.R"))
args <- commandArgs(TRUE); B <- if (length(args)) as.integer(args[1]) else 500
z <- readRDS(file.path(PATHS$out, "scratch/D4_data.rds")); d <- z$d
X0 <- mmx(d, z$REF); X1 <- mmx(d, z$EXT); t <- d$cr_time; s <- d$cr_status
f0 <- crr(t, s, X0); f1 <- crr(t, s, X1)
app <- rbind(reference = cr_metrics(t, s, drop(X0 %*% f0$coef)), extended = cr_metrics(t, s, drop(X1 %*% f1$coef)))
one <- function(b) { set.seed(20261106 + b); i <- sample.int(nrow(d), replace = TRUE)
  r <- tryCatch({ g0 <- crr(t[i], s[i], X0[i, ]); g1 <- crr(t[i], s[i], X1[i, ])
    b0 <- cr_metrics(t[i], s[i], drop(X0[i, ] %*% g0$coef)); b1 <- cr_metrics(t[i], s[i], drop(X1[i, ] %*% g1$coef))
    o0 <- cr_metrics(t, s, drop(X0 %*% g0$coef)); o1 <- cr_metrics(t, s, drop(X1 %*% g1$coef))
    c(setNames(b0, paste0("boot_ref_", names(b0))), setNames(b1, paste0("boot_ext_", names(b1))), setNames(o0, paste0("orig_ref_", names(o0))), setNames(o1, paste0("orig_ext_", names(o1)))) },
    error = function(e) NULL); r }
t0 <- Sys.time(); res <- parallel::mclapply(seq_len(B), one, mc.cores = 2); res <- do.call(rbind, res[!sapply(res, is.null)])
saveRDS(res, file.path(PATHS$out, "scratch/D4b_boot.rds"))
mets <- colnames(app); out <- list()
for (mo in c("ref", "ext")) for (me in mets) { opt <- mean(res[, paste0("boot_", mo, "_", me)] - res[, paste0("orig_", mo, "_", me)], na.rm = TRUE)
  a <- app[ifelse(mo == "ref", "reference", "extended"), me]; out[[length(out) + 1]] <- data.frame(model = mo, metric = me, apparent = a, optimism = opt, corrected = a - opt) }
O <- bind_rows(out)
dl <- lapply(mets, function(me) { dapp <- app["extended", me] - app["reference", me]
  db <- res[, paste0("boot_ext_", me)] - res[, paste0("boot_ref_", me)]; dor <- res[, paste0("orig_ext_", me)] - res[, paste0("orig_ref_", me)]; opt <- mean(db - dor, na.rm = TRUE)
  data.frame(model = "extended - reference", metric = me, apparent = dapp, optimism = opt, corrected = dapp - opt,
             shifted_pct_lo = quantile(db, 0.025, na.rm = TRUE) - opt, shifted_pct_hi = quantile(db, 0.975, na.rm = TRUE) - opt, B_ok = sum(!is.na(db))) })
O <- bind_rows(O, bind_rows(dl)); O$B <- nrow(res); O$minutes <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
write_tbl(O, "D4b_item02_discrimination_optimism_corrected.csv"); print(O, digits = 4)
for (i in which(O$model == "extended - reference")) freeze(paste0("D4b_item02_delta_", O$metric[i]), O$corrected[i], n = nrow(d), events = sum(s == 1), subset = "IWG-PM 2,200 AML transformation FG", script = "D4b_item02_optimism_bootstrap.R",
  note = sprintf("apparent delta %.4f; optimism %.4f; corrected %.4f (shifted percentile %.4f to %.4f); B=%d", O$apparent[i], O$optimism[i], O$corrected[i], O$shifted_pct_lo[i], O$shifted_pct_hi[i], nrow(res)))
