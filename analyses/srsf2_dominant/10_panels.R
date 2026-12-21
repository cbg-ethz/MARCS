# Individual panels characterising SRSF2-dominant disease (modules A, B, D and F).
# Each panel is written separately as PDF, PNG (600 dpi) and EPS, with the numbers behind it as CSV.
# Populations are stated in every file name and in panels/PANEL_INDEX.csv. Run from the repository root.
ROOT <- Sys.getenv("MARCS_ROOT", normalizePath("."))
suppressPackageStartupMessages({library(data.table); library(ggplot2); library(patchwork); library(ggtext); library(survival)})
source(file.path(ROOT, "pipeline/figure_code/00_style.R"))
P <- file.path(ROOT, "analyses/srsf2_dominant/panels"); dir.create(P, FALSE, TRUE)
# the palette is keyed by internal class levels; these analyses use the display names
NMS  <- fread(file.path(ROOT, "docs/class_names.csv"))
DISP <- setNames(NMS$display, NMS$internal_level)
PAL  <- setNames(unname(PAL[NMS$internal_level]), NMS$display)
CLASS_LEVELS <- unname(DISP[CLASS_LEVELS])
num2 <- function(x) suppressWarnings(as.numeric(x)); S <- "SRSF2-dominant"
IDX <- list()
sv <- function(p, id, title, pop, method, w, h, dat) {
  f <- file.path(P, id)
  ggsave(paste0(f, ".pdf"), p, width = w, height = h, units = "cm", device = cairo_pdf)
  ggsave(paste0(f, ".png"), p, width = w, height = h, units = "cm", dpi = 600)
  try(ggsave(paste0(f, ".eps"), p, width = w, height = h, units = "cm", device = cairo_ps), silent = TRUE)
  fwrite(dat, paste0(f, ".csv"))
  IDX[[id]] <<- data.table(panel = id, question = title, population = pop, method = method)
  cat("saved", id, "\n")
}

g   <- fread(file.path(ROOT, "analyses/srsf2_dominant/results/C0_patient_groups.csv"))
coh <- rbindlist(lapply(c("iwgpm","kewan","tazi"), function(f) fread(file.path(ROOT,"data/cohorts",paste0(f,".csv")))), fill = TRUE)
mm  <- fread(file.path(ROOT,"data/curated/master_v3.csv"))[, .(ID, IPSSM_score, mono_abs, ICC22s)]
d   <- merge(merge(coh, g[, .(ID, dx, inS)], by = "ID"), mm, by = "ID")
GEN <- c("SRSF2","TET2","ASXL1","STAG2","RUNX1","BCOR","IDH1","IDH2","ETV6","EZH2","U2AF1","SF3B1","DNMT3A","NPM1",
         "FLT3","NRAS","KRAS","PTPN11","CBL","NF1","TP53","SETBP1","ZRSR2","WT1","PHF6","CUX1","JAK2")
GEN <- intersect(GEN, names(d)); for (x in GEN) d[, (x) := as.integer(num2(get(x)) > 0)]
CY <- c("trisomy 8" = "cyto_trisomy8", "complex karyotype" = "cyto_complex", "del(7q)" = "cyto_del7q")
CY <- CY[CY %in% names(d)]
for (i in seq_along(CY)) d[, (names(CY)[i]) := as.integer(num2(get(CY[i])) > 0)]
d[, `:=`(RAS = as.integer(NRAS|KRAS|PTPN11|CBL|NF1),
         t = num2(os_years)*12, e = as.integer(num2(os_status)), age = age_years, male = as.integer(sex=="male"),
         bl = num2(bm_blasts_pct), hb = num2(hb_g_dl), plt = num2(plt_10e9_l), wbc = num2(wbc_10e9_l),
         mono = num2(mono_abs), nmut = rowSums(.SD)), .SDcols = intersect(GEN, names(d))]
d[, class := factor(marcs_class, levels = CLASS_LEVELS)]
d[, grp3 := factor(fifelse(marcs_class==S, "SRSF2-dominant",
                   fifelse(marcs_class=="TET2-dominant","TET2-dominant",
                   fifelse(marcs_class=="secondary-type AML","secondary-type AML","other classes"))),
                   levels = c("SRSF2-dominant","TET2-dominant","secondary-type AML","other classes"))]
mut <- d[SRSF2 == 1]                       # 980 SRSF2-mutated
inC <- d[marcs_class == S]                 # 475 members
inCm <- inC[SRSF2 == 1]                    # 453 SRSF2-mutated members
outM <- mut[marcs_class != S]              # 527 SRSF2-mutated elsewhere
cat(sprintf("n: all %d | SRSF2-mut %d | class %d | class+SRSF2 %d | elsewhere %d\n",
            nrow(d), nrow(mut), nrow(inC), nrow(inCm), nrow(outM)))
G3 <- c("SRSF2-dominant"=PAL[["SRSF2-dominant"]], "TET2-dominant"=PAL[["TET2-dominant"]],
        "secondary-type AML"=PAL[["secondary-type AML"]], "other classes"="#9aa0a6")

## ---- A1. where SRSF2-mutated patients are assigned, and how common SRSF2 is in each class
a1 <- merge(mut[, .(n_mut = .N), by = class],
            d[, .(n_class = .N), by = class], by = "class", all.y = TRUE)
a1[is.na(n_mut), n_mut := 0][, `:=`(share = 100*n_mut/nrow(mut), prev = 100*n_mut/n_class)]
a1 <- a1[order(share)][, class := factor(as.character(class), levels = as.character(class))]
mk <- function(v, lab, labf) ggplot(a1, aes(class, get(v), fill = as.character(class))) +
  geom_col(width = .72) + coord_flip() + scale_fill_manual(values = PAL, guide = "none") +
  geom_text(aes(label = labf), hjust = -0.15, size = GT(PT_TICK)) +
  scale_y_continuous(expand = expansion(mult = c(0, .22))) + labs(x = NULL, y = lab) + theme_haem()
p <- mk("share", "% of all SRSF2-mutated patients", sprintf("%.1f%% (%d)", a1$share, a1$n_mut)) +
     mk("prev",  "SRSF2-mutated, % of the class",   sprintf("%.1f%%", a1$prev)) + plot_annotation(tag_levels = "A")
sv(p, "SRSF2_A01_class_distribution", "Where are SRSF2-mutated patients assigned, and how common is SRSF2 in each class?",
   sprintf("980 SRSF2-mutated patients; prevalence within each of the nine classes (n=%d)", nrow(d)),
   "counts and proportions", 18, 8, a1)

## ---- A2. molecular landscape among SRSF2-mutated patients, by class
FE <- c(GEN[GEN %in% c("SRSF2","TET2","ASXL1","STAG2","RUNX1","BCOR","IDH1","IDH2","ETV6","EZH2","U2AF1","SF3B1",
                       "DNMT3A","NPM1","FLT3","NRAS","KRAS","SETBP1","TP53")], "RAS", names(CY))
a2 <- rbindlist(lapply(FE, function(f) mut[, .(feature = f, pct = 100*mean(get(f))), by = class]))
ann <- mut[, .(n = .N, blasts = median(bl, na.rm = TRUE), mutations = median(nmut, na.rm = TRUE)), by = class]
a2 <- merge(a2, ann[, .(class, n)], by = "class")
a2[, lab := sprintf("%s (n=%d)", class, n)]
ordc <- ann[order(-n)]$class; a2[, lab := factor(lab, levels = unique(a2$lab[order(match(a2$class, ordc))]))]
a2[, feature := factor(feature, levels = FE)]
p <- ggplot(a2, aes(feature, lab, fill = pct)) + geom_tile(colour = "white", linewidth = .35) +
  geom_text(aes(label = round(pct)), size = GT(7)) +
  scale_fill_gradientn(colours = c("#FBF3EE","#D98C78","#9B2226"), limits = c(0,100), name = "% of class") +
  scale_x_discrete(labels = md_genes(FE)) + labs(x = NULL, y = NULL) + theme_haem() +
  theme(axis.text.x = element_markdown(angle = 90, hjust = 1, vjust = .5, size = PT_TICK), legend.position = "bottom")
sv(p, "SRSF2_A02_landscape_by_class", "What does the molecular landscape of SRSF2-mutated patients look like in each class?",
   "980 SRSF2-mutated patients", "frequencies within class", 20, 10, merge(a2, ann, by = "class"))

## ---- A3. enrichment: 453 SRSF2-mutated members versus 527 SRSF2-mutated elsewhere
en <- rbindlist(lapply(setdiff(FE, "SRSF2"), function(f) {
  tt <- table(factor(c(inCm[[f]], outM[[f]]), 0:1), rep(c("in","out"), c(nrow(inCm), nrow(outM))))
  ft <- fisher.test(tt)
  data.table(feature = f, pct_in = 100*mean(inCm[[f]]), pct_out = 100*mean(outM[[f]]),
             OR = unname(ft$estimate), lo = ft$conf.int[1], hi = ft$conf.int[2], p = ft$p.value) }))
en[, q := p.adjust(p, "BH")][, feature := factor(feature, levels = en[order(OR)]$feature)]
en[, sig := fifelse(q < 0.05, "q < 0.05", "not significant")]
p <- ggplot(en, aes(OR, feature, colour = sig)) +
  geom_vline(xintercept = 1, linetype = 2, colour = "grey55") +
  geom_errorbarh(aes(xmin = pmax(lo, .02), xmax = pmin(hi, 60)), height = .25, linewidth = .4) +
  geom_point(size = 1.5) + scale_x_log10(breaks = c(.05,.2,1,5,20)) +
  scale_colour_manual(values = c("q < 0.05" = "#9B2226", "not significant" = "#9aa0a6"), name = NULL) +
  scale_y_discrete(labels = md_genes(levels(en$feature))) +
  labs(x = "Odds ratio, members versus SRSF2-mutated patients in other classes", y = NULL) +
  theme_haem() + theme(axis.text.y = element_markdown(size = PT_TICK), legend.position = "bottom")
sv(p, "SRSF2_A03_enrichment_forest", "Which lesions separate SRSF2-mutated members from SRSF2-mutated patients elsewhere?",
   "453 SRSF2-mutated members versus 527 SRSF2-mutated patients in other classes",
   "Fisher tests, Benjamini-Hochberg q values", 14, 14, en)

## ---- B1/B2. diagnosis and blasts among SRSF2-mutated patients
b1 <- mut[, .N, by = .(grp3, dx)][, pct := 100*N/sum(N), by = grp3]
p1 <- ggplot(b1, aes(grp3, pct, fill = dx)) + geom_col(width = .7) +
  scale_fill_manual(values = c(MDS="#E9D8A6", CMML="#0A9396", "MDS/AML"="#CA6702", AML="#9B2226", "MDS/MPN"="#B08B57", other="#cccccc"), name = NULL) +
  labs(x = NULL, y = "% of patients", tag = "A") + theme_haem() + theme(axis.text.x = element_text(angle = 20, hjust = 1))
p2 <- ggplot(mut[!is.na(bl)], aes(grp3, bl, fill = grp3)) +
  geom_hline(yintercept = c(5,10,20), linetype = 3, colour = "grey55") +
  geom_violin(scale = "width", width = .8, colour = NA, alpha = .75) +
  geom_boxplot(width = .16, outlier.size = .25, fill = "white") +
  scale_fill_manual(values = G3, guide = "none") + labs(x = NULL, y = "Marrow blasts, %", tag = "B") +
  theme_haem() + theme(axis.text.x = element_text(angle = 20, hjust = 1))
sv(p1 + p2, "SRSF2_B01_B02_diagnosis_and_blasts", "How do diagnosis and blast burden differ between SRSF2-mutated groups?",
   "980 SRSF2-mutated patients", "stacked proportions; violin and box plots", 18, 9,
   rbind(b1[, .(panel="B1", grp3, key=dx, value=pct, n=N)],
         mut[!is.na(bl), .(panel="B2", key="blasts", value=median(bl), n=.N), by=grp3], fill = TRUE))

## ---- B4. haematologic phenotype, monocytes included (not used for class learning)
vars <- c(hb="Hemoglobin, g/dL", plt="Platelets, 10^9/L", wbc="WBC, 10^9/L", mono="Monocytes, 10^9/L",
          bl="Marrow blasts, %", nmut="Panel mutations, n")
b4 <- melt(mut[, c("grp3", names(vars)), with = FALSE], id.vars = "grp3", na.rm = TRUE)
b4[, variable := factor(vars[as.character(variable)], levels = vars)]
p <- ggplot(b4, aes(grp3, value, fill = grp3)) + geom_boxplot(width = .6, outlier.size = .2) +
  facet_wrap(~ variable, scales = "free_y", nrow = 2) + scale_fill_manual(values = G3, guide = "none") +
  labs(x = NULL, y = NULL) + theme_haem() + theme(axis.text.x = element_text(angle = 25, hjust = 1, size = 7))
sv(p, "SRSF2_B04_haematologic_phenotype", "Does the hematologic phenotype, monocytes included, differ between the groups?",
   "980 SRSF2-mutated patients, variable availability by cohort", "box plots; monocyte count was not an input to class learning",
   18, 11, b4[, .(n = .N, median = median(value), q1 = quantile(value,.25), q3 = quantile(value,.75)), by = .(grp3, variable)])

## ---- B5. SRSF2-mutated CMML
cm <- mut[dx == "CMML"]
b5 <- rbindlist(lapply(c("TET2","ASXL1","RUNX1","IDH2","STAG2","RAS","SETBP1","NRAS"), function(f)
  if (f %in% names(cm)) cm[, .(feature = f, pct = 100*mean(get(f))), by = grp3]))
b5 <- merge(b5, cm[, .(n = .N), by = grp3], by = "grp3")
B5F <- c("TET2","ASXL1","RUNX1","IDH2","STAG2","NRAS","RAS","SETBP1")
B5F <- intersect(B5F, unique(b5$feature)); b5[, feature := factor(feature, levels = B5F)]
sub5 <- paste(cm[, .N, by = grp3][, sprintf("%s n=%d", grp3, N)], collapse = "; ")
p <- ggplot(b5, aes(feature, pct, fill = grp3)) + geom_col(position = position_dodge(.8), width = .7) +
  scale_fill_manual(values = G3, name = NULL) + scale_x_discrete(labels = md_genes(B5F)) +
  labs(x = NULL, y = "% of patients", subtitle = sub5) +
  theme_haem() + theme(axis.text.x = element_markdown(size = PT_TICK), legend.position = "bottom")
sv(p, "SRSF2_B05_CMML_by_class", "Within SRSF2-mutated CMML, how do the classes differ?",
   sprintf("SRSF2-mutated CMML (n=%d)", nrow(cm)), "frequencies; small groups, descriptive only", 14, 9, b5)

## ---- D1/D4/D5. survival
kmdat <- function(x, by) { f <- survfit(as.formula(paste("Surv(t,e) ~", by)), x)
  dt <- data.table(time = f$time, surv = f$surv, strata = rep(sub(".*=", "", names(f$strata)), f$strata))
  rbind(data.table(time = 0, surv = 1, strata = unique(dt$strata)), dt) }
kmplot <- function(x, by, pal, title) { k <- kmdat(x, by)
  pv <- survdiff(as.formula(paste("Surv(t,e) ~", by)), x)$pvalue
  ggplot(k, aes(time, surv, colour = strata)) + geom_step(linewidth = LW_CURVE) +
    scale_colour_manual(values = pal, name = NULL) + coord_cartesian(xlim = c(0, 60)) +
    scale_x_continuous(breaks = X_BRK) + scale_y_continuous(limits = c(0,1)) +
    annotate("text", x = 2, y = .06, hjust = 0, size = GT(PT_ANNOT), label = fmtP_txt(pv), parse = FALSE) +
    labs(x = "Months", y = "Overall survival", subtitle = title) + theme_haem() + theme(legend.position = "bottom") }
sm <- mut[!is.na(t) & t > 0 & !is.na(e)]
p1 <- kmplot(sm, "grp3", G3, sprintf("All SRSF2-mutated patients (n=%d)", nrow(sm)))
cmS <- sm[dx == "CMML" & grp3 %in% c("SRSF2-dominant","TET2-dominant")]
p2 <- kmplot(cmS, "grp3", G3, sprintf("SRSF2-mutated CMML (n=%d)", nrow(cmS)))
st <- inC[!is.na(t) & t > 0 & !is.na(e) & dx %in% c("MDS","CMML","MDS/AML","AML")]
p3 <- kmplot(st, "dx", c(MDS="#E9D8A6", CMML="#0A9396", "MDS/AML"="#CA6702", AML="#9B2226"),
             sprintf("SRSF2-dominant, by diagnosis (n=%d)", nrow(st)))
sv(p1 + p2 + p3 + plot_annotation(tag_levels = "A"), "SRSF2_D01_D04_D05_survival",
   "Does class membership, and does disease stage, separate survival?",
   "SRSF2-mutated patients with follow-up; CMML subset; members by diagnosis",
   "Kaplan-Meier, log-rank", 20, 8,
   rbind(sm[, .(panel="D1", group=as.character(grp3), n=.N, events=sum(e)), by=grp3][, grp3:=NULL],
         cmS[, .(panel="D4", group=as.character(grp3), n=.N, events=sum(e)), by=grp3][, grp3:=NULL],
         st[,  .(panel="D5", group=dx, n=.N, events=sum(e)), by=dx][, dx:=NULL]))

## ---- D7. co-mutation survival inside the class, single and mutually adjusted
sv7 <- inC[!is.na(t) & t > 0 & !is.na(e)]
sv7[, stage := fifelse(dx %in% c("AML","MDS/AML"), "blast-defined", "MDS/CMML")]
GG <- c("STAG2","ETV6","RAS","NRAS","KRAS","ASXL1","RUNX1","IDH2","IDH1","BCOR","TET2","DNMT3A")
one <- function(x, lab) { r <- rbindlist(lapply(GG, function(gg) { if (sum(x[[gg]]) < 10) return(NULL)
    f <- coxph(as.formula(sprintf("Surv(t,e) ~ %s + age + male + stage + strata(cohort)", gg)), x); s <- summary(f)$conf.int
    data.table(model = lab, feature = gg, carriers = sum(x[[gg]]), HR = s[1,1], lo = s[1,3], hi = s[1,4],
               p = summary(f)$coefficients[1,"Pr(>|z|)"]) }))
  r[, q := p.adjust(p, "BH")][] }
r1 <- one(sv7, sprintf("all members (n=%d)", nrow(sv7)))
r2 <- one(sv7[SRSF2 == 1], sprintf("SRSF2-mutated members (n=%d)", nrow(sv7[SRSF2==1])))
fm <- coxph(as.formula(sprintf("Surv(t,e) ~ %s + age + male + stage + strata(cohort)",
       paste(setdiff(GG, c("NRAS","KRAS","IDH1")), collapse = " + "))), sv7)
s <- summary(fm)$conf.int; cf <- summary(fm)$coefficients
r3 <- data.table(model = "mutually adjusted", feature = rownames(s)[1:length(setdiff(GG, c("NRAS","KRAS","IDH1")))],
                 carriers = NA_integer_, HR = s[1:9,1], lo = s[1:9,3], hi = s[1:9,4], p = cf[1:9,"Pr(>|z|)"], q = NA_real_)
fr <- rbind(r1, r2, r3)[, feature := factor(feature, levels = rev(GG))]
p <- ggplot(fr, aes(HR, feature, colour = model)) +
  geom_vline(xintercept = 1, linetype = 2, colour = "grey55") +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = .2, linewidth = .4, position = position_dodge(.6)) +
  geom_point(size = 1.4, position = position_dodge(.6)) + scale_x_log10(breaks = c(.5,1,2,3)) +
  scale_colour_manual(values = c("#9B2226","#005F73","#CA6702"), name = NULL) +
  scale_y_discrete(labels = md_genes(rev(GG))) + labs(x = "Hazard ratio for overall survival", y = NULL) +
  theme_haem() + theme(axis.text.y = element_markdown(size = PT_TICK), legend.position = "bottom")
sv(p, "SRSF2_D07_comutation_survival", "Which cooperating lesions carry prognostic weight inside the class?",
   "members with follow-up; repeated in the SRSF2-mutated members; every gene reported, not only significant ones",
   "Cox models adjusted for age, sex and disease stage, stratified by cohort; BH q values", 14, 12, fr)

## ---- F3. TET2 and IDH2 backgrounds
mut[, bg := factor(fcase(TET2==1 & IDH2==0, "TET2 only", TET2==0 & IDH2==1, "IDH2 only",
                         TET2==1 & IDH2==1, "both", default = "neither"),
                   levels = c("TET2 only","IDH2 only","both","neither"))]
f3a <- mut[, .N, by = .(bg, dx)][, pct := 100*N/sum(N), by = bg]
pa <- ggplot(f3a, aes(bg, pct, fill = dx)) + geom_col(width = .7) +
  scale_fill_manual(values = c(MDS="#E9D8A6", CMML="#0A9396", "MDS/AML"="#CA6702", AML="#9B2226", "MDS/MPN"="#B08B57", other="#cccccc"), name = NULL) +
  labs(x = NULL, y = "% of patients", tag = "A") + theme_haem()
pb <- ggplot(mut[!is.na(bl)], aes(bg, bl, fill = bg)) + geom_boxplot(width = .6, outlier.size = .2) +
  scale_fill_manual(values = c("#0A9396","#CA6702","#B08B57","#cccccc"), guide = "none") +
  labs(x = NULL, y = "Marrow blasts, %", tag = "B") + theme_haem()
pc <- ggplot(mut[!is.na(mono)], aes(bg, mono, fill = bg)) + geom_boxplot(width = .6, outlier.size = .2) +
  scale_fill_manual(values = c("#0A9396","#CA6702","#B08B57","#cccccc"), guide = "none") +
  coord_cartesian(ylim = c(0, quantile(mut$mono, .98, na.rm = TRUE))) +
  labs(x = NULL, y = "Monocytes, 10^9/L", tag = "C") + theme_haem()
sv(pa + pb + pc, "SRSF2_F03_TET2_IDH2_backgrounds", "Do the TET2 and IDH2 backgrounds present differently?",
   "980 SRSF2-mutated patients, four predefined groups", "descriptive; box plots", 20, 8,
   mut[, .(n = .N, blasts = median(bl, na.rm=TRUE), monocytes = median(mono, na.rm=TRUE),
           CMML = 100*mean(dx=="CMML"), AML = 100*mean(dx=="AML")), by = bg])

## ---- Module C. relative variant allele fractions (IWG-PM public release)
VF <- file.path(ROOT, "data/public_vaf/mds_iwg_2022_mutations.csv")
if (file.exists(VF)) {
  sx <- fread(file.path(ROOT, "data/cohorts/iwgpm.csv"))[, .(ID, sex)]
  mv <- fread(VF)[!type %in% c("Intron","5'Flank","3'Flank","Silent","Splice_Region","3'UTR","5'UTR")]
  XG <- c("STAG2","BCOR","BCORL1","ZRSR2","PHF6","KDM6A","SMC1A","ATRX")
  mv <- merge(mv, sx, by.x = "sample", by.y = "ID")
  mv[, avaf := fifelse(gene %in% XG & sex == "male", vaf/2, vaf)]
  tp <- mv[, .(vaf = max(avaf)), by = .(ID = sample, gene)]
  vx <- merge(tp, d[, .(ID, marcs_class, grp3, dx)], by = "ID")
  sr <- vx[gene == "SRSF2", .(ID, vsr = vaf)]
  vx <- merge(vx, sr, by = "ID")[gene != "SRSF2"]
  vx[, diff := vaf - vsr]
  PRT <- c("TET2","ASXL1","STAG2","RUNX1","IDH2","BCOR","NRAS","KRAS","ETV6")
  vc <- vx[gene %in% PRT]
  vc[, gene := factor(gene, levels = vc[, .(m = median(diff)), by = gene][order(m)]$gene)]
  pc2 <- ggplot(vc, aes(diff, gene)) + geom_vline(xintercept = 0, linetype = 2, colour = "grey55") +
    geom_boxplot(width = .6, outlier.size = .25, fill = "#D98C78") +
    scale_y_discrete(labels = md_genes(levels(vc$gene))) +
    labs(x = "Partner VAF minus SRSF2 VAF", y = NULL, tag = "A") +
    theme_haem() + theme(axis.text.y = element_markdown(size = PT_TICK))
  vc[, cat := factor(fcase(diff < -0.05, "lower than SRSF2", diff > 0.05, "higher than SRSF2", default = "similar"),
                     levels = c("lower than SRSF2","similar","higher than SRSF2"))]
  cs <- vc[, .N, by = .(gene, cat)][, pct := 100*N/sum(N), by = gene]
  pc3 <- ggplot(cs, aes(pct, gene, fill = cat)) + geom_col(width = .7) +
    scale_fill_manual(values = c("lower than SRSF2"="#D98C78","similar"="#E9D8A6","higher than SRSF2"="#005F73"), name = NULL) +
    scale_y_discrete(labels = md_genes(levels(vc$gene))) + labs(x = "% of co-mutated patients", y = NULL, tag = "B") +
    theme_haem() + theme(axis.text.y = element_markdown(size = PT_TICK), legend.position = "bottom")
  sv(pc2 + pc3, "SRSF2_C02_C03_relative_VAF", "How do partner allele fractions compare with SRSF2?",
     "IWG-PM patients carrying SRSF2 and the partner gene; X-linked genes halved in men",
     "paired VAF differences; +/-0.05 band; relative VAF, not mutation order", 20, 9,
     vc[, .(n = .N, median_diff = median(diff), q1 = quantile(diff,.25), q3 = quantile(diff,.75)), by = gene])

  tv <- vx[gene == "TET2" & grp3 %in% c("SRSF2-dominant","TET2-dominant")]
  pc4a <- ggplot(tv, aes(vsr, vaf, colour = grp3)) +
    geom_abline(slope = 1, intercept = 0, linetype = 2, colour = "grey55") +
    geom_point(size = 1, alpha = .8) + facet_wrap(~ grp3) +
    scale_colour_manual(values = G3, guide = "none") + coord_fixed(xlim = c(0,1), ylim = c(0,1)) +
    labs(x = "SRSF2 VAF", y = "TET2 VAF", tag = "A") + theme_haem()
  pc4b <- ggplot(tv, aes(grp3, vaf - vsr, fill = grp3)) +
    geom_hline(yintercept = 0, linetype = 2, colour = "grey55") +
    geom_boxplot(width = .5, outlier.size = .25) + scale_fill_manual(values = G3, guide = "none") +
    labs(x = NULL, y = "TET2 minus SRSF2 VAF", tag = "B") + theme_haem() +
    theme(axis.text.x = element_text(angle = 20, hjust = 1))
  wt <- wilcox.test(I(vaf - vsr) ~ grp3, tv)
  sv(pc4a + pc4b, "SRSF2_C04_TET2_vs_SRSF2_VAF", "Is TET2 larger than SRSF2 in TET2-dominant but not in SRSF2-dominant disease?",
     sprintf("IWG-PM patients carrying both SRSF2 and TET2 (n=%d)", nrow(tv)),
     sprintf("paired VAF difference; Wilcoxon P = %.3g", wt$p.value), 18, 9,
     tv[, .(n = .N, median_TET2_minus_SRSF2 = median(vaf - vsr), pct_TET2_higher = 100*mean(vaf - vsr > .05)), by = grp3])
} else cat("public VAF file not found; module C skipped\n")

fwrite(rbindlist(IDX), file.path(P, "PANEL_INDEX.csv"))
cat("panels:", length(IDX), "\n")
