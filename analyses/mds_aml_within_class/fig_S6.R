# Run from the repository root, or set MARCS_ROOT to it.
ROOT <- Sys.getenv("MARCS_ROOT", normalizePath("."))
suppressPackageStartupMessages({library(survival);library(ggplot2);library(patchwork);library(data.table)})
set.seed(20261214)
out <- file.path(ROOT, "analyses/mds_aml_within_class")
dir.create(out, showWarnings=FALSE)
pal <- c("TP53-complex"="#2f0000","SRSF2-dominant"="#9B2226","secondary-type AML"="#BB3E03","ASXL1-dysplastic"="#CA6702",
 "NPM1-mutant AML"="#B08B57","oligomutated"="#EE9B00","fusion-enriched AML"="#E9D8A6","TET2-dominant"="#0A9396","SF3B1-dominant"="#005F73")
load(file.path(out,"results_all_models.RData")); prim <- R$P1; dd <- data.table::as.data.table(prim$dd); adjm <- R$P2
# Figures
dd[, cls := factor(cls, levels=names(pal)[names(pal) %in% prim$keep])]
km <- function(x) { f <- survfit(Surv(OS_YEARS,OS_STATUS)~cls+dis, x); s <- summary(f, times=seq(0,10,0.05), extend=TRUE)
  data.table(time=s$time, surv=s$surv, strata=as.character(s$strata))[, c("cls","dis"):=tstrsplit(sub("cls=","",strata), ", dis=")]}
k <- km(dd); k[, cls:=factor(cls, levels=levels(dd$cls))]
k[, dis_lab := ifelse(dis=="MDS","MDS/CMML","AML")]
# ---- Haematologica layout: 16 cm wide, 600 dpi, 7-8 pt type at final size, panel letters 12 pt bold, no panel titles
suppressPackageStartupMessages(library(ggtext))
OUTF <- file.path(Sys.getenv("MARCS_FIG_OUT", file.path(ROOT, "figures")), "supplementary")
GENE_RX <- "(TP53|SRSF2|ASXL1|NPM1|TET2|SF3B1)"
md <- function(x) gsub(paste0(GENE_RX, "-"), "*\\1*-", as.character(x))
md2 <- function(x) sub("^oligomutated$", "oligo-<br>mutated", sub("-", "-<br>", md(x)))          # two-line class names for narrow facet strips
th <- theme_classic(base_size=8, base_family="Helvetica") +
  theme(axis.text=element_text(size=7.5, colour="black"), axis.title=element_text(size=8),
        strip.background=element_blank(), strip.text=element_markdown(size=8, face="bold"),
        legend.text=element_markdown(size=7.5), legend.title=element_text(size=8, face="bold"), legend.key.height=unit(3, "mm"),
        plot.tag=element_text(size=12, face="bold"), plot.tag.position=c(0, 1), plot.margin=margin(6, 4, 2, 4))
heat <- function(Dm, legend_name = NULL) ggplot(Dm, aes(a, b, fill=dist)) + geom_tile(colour="white") +
  geom_text(aes(label=sprintf("%.2f", dist)), size=6/.pt, family="Helvetica") +
  scale_fill_gradient(low="#0A9396", high="white", name=legend_name) + coord_fixed() +
  scale_x_discrete(labels=md) + scale_y_discrete(labels=md) + labs(x=NULL, y=NULL) + th +
  theme(axis.line=element_blank(), axis.ticks=element_blank(), axis.text.x=element_markdown(angle=45, hjust=1, vjust=1, size=7),
        axis.text.y=element_markdown(size=7), legend.position="none")   # every cell prints its value; shading only groups them
dist_plot <- function(cc, xlab) ggplot(cc, aes(y=class)) +
  geom_segment(aes(x=d_sameDisease_otherclass_min, xend=d_sameDisease_otherclass_mean, yend=class), colour="grey70") +
  geom_point(aes(x=d_sameDisease_otherclass_mean), shape=21, fill="grey80", size=1.8) +
  geom_point(aes(x=d_sameDisease_otherclass_min), shape=124, size=2.6, colour="grey40") +
  geom_point(aes(x=d_sameclass, fill=class), shape=21, size=2.3) + scale_fill_manual(values=pal, guide="none") +
  scale_y_discrete(labels=md) + facet_wrap(~from_lab) + labs(x=xlab, y=NULL) + th + theme(axis.text.y=element_markdown(size=7.5))
b <- adjm$b; D <- abs(outer(b,b,"-")); hc <- hclust(as.dist(D), "average")
ord <- hc$labels[hc$order]
Dm <- as.data.table(as.table(D)); setnames(Dm, c("a","b","dist"))
Dm[, a:=factor(a, levels=ord)][, b:=factor(b, levels=ord)]
pC0 <- heat(Dm, "|log HR|\n(age, sex,\ntreatment\nadjusted)") + labs(tag="A")
cc <- copy(adjm$cells); cc[, class:=factor(class, levels=rev(levels(dd$cls)))]
cc[, from_lab := ifelse(from=="MDS","from MDS/CMML cell","from AML cell")]
pD <- dist_plot(cc, "|log HR| (adjusted for age, sex and treatment)") + labs(tag="B")
cf <- rbind(data.table(R$P1$cells)[, model := "Age and sex"], data.table(R$P2$cells)[, model := "Age, sex and treatment"], fill=TRUE)
cf[, class:=factor(class, levels=rev(levels(dd$cls)))]
cf[, from_lab := factor(ifelse(from=="MDS","from MDS/CMML cell","from AML cell"), levels=c("from AML cell","from MDS/CMML cell"))]
cf[, model := factor(model, levels=c("Age, sex and treatment","Age and sex"))]
cf[, fillc := ifelse(model=="Age and sex", "white", pal[as.character(class)])]
pE <- ggplot(cf, aes(y=class, x=delta, colour=class, group=model)) +
  geom_vline(xintercept=0, colour="grey50", linetype="22") +
  geom_linerange(aes(xmin=delta_lo, xmax=delta_hi), linewidth=.45, position=position_dodge(width=.6)) +
  geom_point(aes(fill=I(fillc), shape=model), size=2, stroke=.7, position=position_dodge(width=.6)) +
  scale_shape_manual(values=c("Age and sex"=21, "Age, sex and treatment"=21), name="Adjustment", breaks=c("Age and sex","Age, sex and treatment")) +
  scale_colour_manual(values=pal, guide="none") + scale_y_discrete(labels=md) + facet_wrap(~from_lab) +
  labs(x="Δ |log HR| (95% bootstrap interval)", y=NULL, tag="C") + th +
  theme(axis.text.y=element_markdown(size=7.5), legend.position="bottom", legend.margin=margin(0,0,0,0)) +
  guides(shape=guide_legend(override.aes=list(fill=c("white","grey30"), colour="grey30")))
fig <- pC0 / pD / pE + plot_layout(heights=c(8.6, 4.4, 4.8))
ggsave(file.path(OUTF, "FigureS8_mds_aml_treatment.png"), fig, width=16, height=21, units="cm", dpi=600, bg="white")
ggsave(file.path(OUTF, "FigureS8_mds_aml_treatment.pdf"), fig, width=16, height=21, units="cm", device=cairo_pdf)
