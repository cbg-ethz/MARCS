# shared helpers (sourced by cluster_script.R and collect_best.R)
# final log-likelihood of a clustNet fit, by the rule used for the published fit
# (run_mar26/marcs_k9/get_best_seed.tmp.R: last value of each EM seed's assignprogress)
final_loglik <- function(res) {
  v <- unlist(lapply(res$assignprogress, function(x) x[length(x)]))
  if (!length(v)) return(NA_real_)
  max(v)
}
CONFIGS <- c("LOCO_Tazi", "LOCO_IWGPM", "LOCO_Kewan", "NOBLAST", "REPRO")
