# fig_ids.R — single source of the v3 figure numbering (main 1-5, supplementary S1-S24).
# Supplementary numbering = manuscript (haem_v3/text/figures_v3.md, legends S1-S22; authoritative).
# Sourced by 00_style.R (figure scripts) and by check_numbers.R. Renumbering = edit this file only.
# Previous numberings (29 Sep, 6 Nov v2, 6 Nov v3 draft) -> v3: see SUPP_FIGURE_MAP.md.
FIGID <- c(
  fig1 = "Figure1", fig2 = "Figure2", fig3 = "Figure3", fig4 = "Figure4", fig5 = "Figure5", fig6 = "Figure6",
  model_selection        = "FigureS1",   # AIC / BIC (D_k_selection + BIC grid)
  seeds                  = "FigureS2",   # stability over 100 EM restarts
  k10_partition          = "FigureS3",   # k=9 x k=10 confusion
  who_icc_flow           = "FigureS4",   # WHO 2022 -> class <- ICC 2022 flow
  mdsaml                 = "FigureS5",   # ICC MDS/AML interface: OS (A-C), LFS (D-F), sensitivity with provisional labels (G)
  tp53                   = "FigureS6",   # TP53 inside vs outside the TP53-complex class
  blasts_burden          = "FigureS7",   # marrow blasts and mutation burden by class
  risk_within_class      = "FigureS8",   # ELN2022 / ELN2024 / IPSS-M categories within class
  risk_composition       = "FigureS9",   # genetic composition of risk categories
  os_aml_nonaml          = "FigureS10",  # OS by class, source AML vs other
  tier_os                = "FigureS11",  # OS by blast tier within class
  os_strata              = "FigureS12",  # OS within ELN2022 strata + pooled IPSS-M H/VH (A-D) and the six IPSS-M categories (E-J)
  vhh_mdsaml             = "FigureS13",  # LFS/CIF within IPSS-M VH and H, ICC MDS/AML
  added_value            = "FigureS14",  # added value of class, whole sets (C6)
  treatment_within_class = "FigureS15",  # OS by treatment group within class
  validation             = "FigureS16",  # external validation (Bayer)
  blast_quartile         = "FigureS17",  # OS by within-class blast quartile
  treatment              = "FigureS18",  # OS / LFS / CIF by class within treatment groups
  k10_results            = "FigureS18",  # k=9 vs k=10 key results (D7)
  calibration            = "FigureS19",  # calibration of predicted 5-y CIF of AML by decile (D4 item 2)
  loco                   = "FigureS20",  # LOCO / blast-free refits — reserved slot, no image (pending Euler)
  tier_cohort            = "FigureS21",  # blast tier within class by cohort (D8)
  networks               = "FigureS22",  # sampling-based Bayesian network of each class
  first_events           = "FigureS23",  # standardised first-event probabilities in lower- and higher-risk MDS
  subgroup_delta_c       = "FigureS13")  # subgroup forest of the gain in Harrell's c
FIG_ORDER <- unname(FIGID)
