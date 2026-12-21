# Run from the repository root, or set MARCS_ROOT to it.
ROOT <- Sys.getenv("MARCS_ROOT", normalizePath("."))
suppressPackageStartupMessages({library(data.table);library(ggplot2);library(ggnewscale);library(ggtext)})
OUT <- Sys.getenv("MARCS_FIG_OUT", file.path(ROOT, "figures"))   # published as Supplementary Figure S3
d <- fread(file.path(ROOT, "data/curated/master_v3.csv"))
map <- c("TP53-complex"="TP53-complex","SRSF2-dominant"="SRSF2-dominant",
 "spliceosome–chromatin myelodysplasia-related"="secondary-type AML","U2AF1/ASXL1 dysplastic"="ASXL1-dysplastic",
 "NPM1-mutant AML"="NPM1-mutant AML","oligomutated MDS/AML"="oligomutated","fusion-enriched AML"="fusion-enriched AML",
 "TET2-dominant low-blast"="TET2-dominant","SF3B1-dominant low-blast MDS"="SF3B1-dominant")
d[, cls := factor(map[class_display_v3], levels=unname(map))]; stopifnot(!anyNA(d$cls))
genes <- c("ASXL1","BCOR","CBL","CUX1","DNMT3A","ETV6","EZH2","GATA2","GNAS","IDH1","IDH2","JAK2","KIT","KRAS","MPL","NF1","NPM1","NRAS","PHF6","PTPN11","RAD21","RUNX1","SF3B1","SRSF2","STAG2","TET2","TP53","U2AF1","WT1","ZRSR2","CEBPA","FLT3")
cyto <- c(complex="Complex karyotype",X.17="-17/17p",X.5="-5/5q",X.7="-7/7q",X.8="+8",inv.3.="inv(3)",inv.16.="inv(16)",t.8.21.="t(8;21)",t.6.9.="t(6;9)",t.9.11.="t(9;11)",t.v.11.="t(v;11)",t.9.22.="t(9;22)",t.15.17.="t(15;17)")
feat <- c(setNames(genes,genes), cyto)
long <- rbindlist(lapply(names(feat), function(v){ x <- as.integer(suppressWarnings(as.numeric(d[[v]]))>0)
  data.table(cls=d$cls, x=x)[, .(feature=feat[[v]], type=ifelse(v %in% genes,"Gene","Cytogenetics"), n=sum(x==1,na.rm=TRUE), N=sum(!is.na(x))), by=cls]}))
d[, dx := fcase(grepl("^Not assessable",ICC22),"Not assessable", grepl("^MDS/AML",ICC22),"MDS/AML", grepl("^AML",ICC22),"AML", default="MDS, CMML or MDS/MPN")]
print(d[, .N, by=dx])
dxl <- rbindlist(lapply(c("MDS, CMML or MDS/MPN","MDS/AML","AML","Not assessable"), function(k) d[, .(feature=k, type="ICC 2022", n=sum(dx==k), N=.N), by=cls]))
long <- rbind(long, dxl); long[, pct := 100*n/N]
num <- function(v) suppressWarnings(as.numeric(d[[v]]))
d[, `:=`(c_bl=num("BM_BLASTS"), c_wbc=num("WBC"), c_hb=num("HB"), c_plt=num("PLT"))]; d[c_hb>25, c_hb := c_hb/10]
cv <- c(c_bl="Marrow blasts, %", c_wbc="WBC, x10^9/L", c_hb="Hb, g/dL", c_plt="Platelets, x10^9/L")
clin <- rbindlist(lapply(names(cv), function(v) d[, .(feature=cv[[v]], med=median(get(v),na.rm=TRUE), nn=sum(!is.na(get(v)))), by=cls]))
clin[, sc := (med-min(med))/(max(med)-min(med)), by=feature]
clin[, lab := fifelse(feature %in% c("Hb, g/dL","WBC, x10^9/L"), sprintf("%.1f",med), sprintf("%.0f",med))]
clin[, type := "Clinical (median)"]; print(dcast(clin, feature~cls, value.var="lab"))
keep <- long[, .(mx=max(pct), tot=sum(n)/sum(N)), by=.(feature,type)][type=="ICC 2022" | mx>=5]
ord <- c("Not assessable","AML","MDS/AML","MDS, CMML or MDS/MPN", rev(unname(cv)), rev(keep[type=="Cytogenetics"][order(-tot)]$feature), rev(keep[type=="Gene"][order(-tot)]$feature))
long <- long[feature %in% keep$feature]; long[, feature := factor(feature, levels=ord)]
long[, type := factor(type, c("Gene","Cytogenetics","Clinical (median)","ICC 2022"))]
clin[, feature := factor(feature, levels=ord)]; clin[, type := factor(type, levels(long$type))]
nlab <- d[, .N, by=cls]; xl <- setNames(sprintf("%s (n=%s)", nlab$cls, format(nlab$N, big.mark=",", trim=TRUE)), nlab$cls)
md_x <- function(v) { x <- xl[as.character(v)]; sub("^(TP53|SRSF2|ASXL1|NPM1|TET2|SF3B1)-", "*\\1*-", x) }
hl <- c("ASXL1-dysplastic","secondary-type AML")
fr <- unique(long[cls %in% hl, .(cls, type)])
# y labels: gene symbols in italics, units with a superscript (ggtext markdown)
ylab_md <- function(v) { v <- as.character(v); out <- ifelse(v %in% genes, paste0("*", v, "*"), v)
  out <- sub("x10\\^9/L", "×10<sup>9</sup>/L", out); out }
TXT <- 7 / .pt                                    # 7-pt cell values at final size
g <- ggplot(long, aes(cls, feature, fill=pct)) + geom_tile(colour="white", linewidth=0.4) +
  geom_text(aes(label=sprintf("%.0f", pct), colour=pct>55), size=TXT, family="Helvetica") +
  scale_colour_manual(values=c(`TRUE`="white",`FALSE`="grey15"), guide="none") +
  scale_fill_gradient(low="#f4f1ea", high="#7a2e0c", limits=c(0,100), name="% of class") +
  new_scale_fill() + new_scale_colour() +
  geom_tile(data=clin, aes(cls, feature, fill=sc), colour="white", linewidth=0.4, inherit.aes=FALSE) +
  geom_text(data=clin, aes(cls, feature, label=lab, colour=sc>0.6), size=TXT, family="Helvetica", inherit.aes=FALSE) +
  scale_fill_gradient(low="#eef3f4", high="#0A5F73", limits=c(0,1), breaks=c(0,1), labels=c("lowest","highest"), name="Median, scaled\nwithin row") +
  scale_colour_manual(values=c(`TRUE`="white",`FALSE`="grey15"), guide="none") +
  scale_x_discrete(labels=md_x, position="top", drop=FALSE) + scale_y_discrete(labels=ylab_md) +
  facet_grid(type~., scales="free_y", space="free_y") +
  theme_classic(base_size=8, base_family="Helvetica") +   # theme_classic: ggtext labels are not rendered under theme_minimal (ggplot2 4.0)
  theme(panel.grid=element_blank(), axis.line=element_blank(), axis.ticks=element_blank(), strip.background=element_blank(), axis.title=element_blank(), strip.text.y=element_text(angle=0, face="bold", hjust=0, size=8),
        axis.text.y=element_markdown(size=7.5, colour="black"), axis.text.x.top=element_markdown(angle=45, hjust=0, vjust=0, size=8, colour="black"),
        panel.spacing.y=unit(1.2, "mm"), legend.position="bottom", legend.title=element_text(size=8), legend.text=element_text(size=7.5),
        legend.key.height=unit(0.22,"cm"), legend.key.width=unit(1.0,"cm"), plot.margin=margin(4,4,4,4))
# 16 cm wide, 600 dpi (Haematologica double column); the type is 7-8 pt at this size
ggsave(file.path(OUT, "supplementary/FigureS3_class_profiles.png"), g, width=16, height=22.5, units="cm", dpi=600, bg="white")
ggsave(file.path(OUT, "supplementary/FigureS3_class_profiles.pdf"), g, width=16, height=22.5, units="cm", device=cairo_pdf)
fwrite(dcast(long, type+feature~cls, value.var="pct")[order(type,-as.integer(feature))], file.path(ROOT, "analyses/class_profiles/FigureS2_table.csv"))
print(long[cls %in% hl & type=="ICC 2022"])
