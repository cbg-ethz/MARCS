#!/usr/bin/env Rscript
# 03d_tazi_heterogeneity.R — residual OS heterogeneity: Tazi classes within each MARCS class and vice versa
# (ELN2022-scored Tazi set; Cox LRT adjusted for age [ns, 3 df], sex and ELN2022; inner groups with >=20 patients).
ROOT <- Sys.getenv("TAXCOMP_ROOT", "."); setwd(ROOT)
suppressPackageStartupMessages({ library(survival); library(splines) })
x <- read.csv("data/tazi_marcs_assignments.csv", stringsAsFactors = FALSE, na.strings = c("", "NA"))
x$SEXm <- as.integer(x$SEX == "M"); x$ELN2022 <- factor(sub("ELN2022_", "", x$eln2022_s6), levels = c("favorable", "intermediate", "adverse"))
p1 <- x[!is.na(x$ELN2022), ]
# ---------- heterogeneity of Tazi classes within each MARCS class (and reverse), primary population ----------
het <- function(d, outer, inner, adj = c("ns(AGE, df = 3)", "SEXm", "ELN2022")) {
  do.call(rbind, lapply(split(d, d[[outer]]), function(z) {
    nm_out <- z[[outer]][1]; n0 <- nrow(z); tt <- table(z[[inner]]); keep <- names(tt)[tt >= 20]; z <- z[z[[inner]] %in% keep, ]
    if (length(keep) < 2) return(data.frame(outer = nm_out, n = n0, n_in_test = nrow(z), inner_groups_ge20 = length(keep), chisq = NA, df = NA, p = NA, groups = paste(keep, collapse = "; ")))
    adj2 <- adj[sapply(adj, function(a) { v <- all.vars(as.formula(paste("~", a))); all(sapply(v, function(q) length(unique(z[[q]])) > 1)) })]
    f0 <- coxph(as.formula(paste("Surv(OS_YEARS, OS_STATUS) ~", paste(adj2, collapse = "+"))), z)
    f1 <- update(f0, as.formula(paste(". ~ . + factor(", inner, ")")))
    a <- anova(f0, f1)
    data.frame(outer = nm_out, n = n0, n_in_test = nrow(z), inner_groups_ge20 = length(keep), chisq = a$Chisq[2], df = a$Df[2], p = a$`Pr(>|Chi|)`[2],
               groups = paste(sprintf("%s (n=%d)", keep, as.integer(tt[keep])), collapse = "; "))
  }))
}
h1 <- het(p1, "MARCS", "tazi16"); names(h1)[1] <- "MARCS_class"; h1$question <- "Do Tazi classes separate OS within this MARCS class? (adj. age, sex, ELN2022)"
h2 <- het(p1, "tazi16", "MARCS"); names(h2)[1] <- "Tazi_class"; h2$question <- "Do MARCS classes separate OS within this Tazi class? (adj. age, sex, ELN2022)"
write.csv(h1, "results/tazi/T7a_tazi_within_MARCS.csv", row.names = FALSE)
write.csv(h2, "results/tazi/T7b_MARCS_within_tazi.csv", row.names = FALSE)
# median OS and 2-year OS per cell (n >= 20)
cell <- do.call(rbind, lapply(split(p1, list(p1$MARCS, p1$tazi16), drop = TRUE), function(z) {
  if (nrow(z) < 20) return(NULL); k <- survfit(Surv(OS_YEARS, OS_STATUS) ~ 1, z)
  data.frame(MARCS = z$MARCS[1], Tazi = z$tazi16[1], n = nrow(z), deaths = sum(z$OS_STATUS), median_OS_years = unname(summary(k)$table["median"]),
             OS_2y = summary(k, times = 2, extend = TRUE)$surv, pct_ELN_adverse = mean(z$ELN2022 == "adverse") * 100) }))
write.csv(cell, "results/tazi/T8_cells_MARCS_x_Tazi_OS.csv", row.names = FALSE)
cat("done\n")
