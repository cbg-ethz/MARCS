#!/bin/bash
# A5 evidence: clustNet::get_clusters calls parallel::mclapply (no mc.cores, default mc.set.seed=TRUE)
# around BiDAG::iterativeMCMC. Under the default Mersenne-Twister RNG, forked workers are re-seeded
# independently of set.seed(), so results differ between runs; under L'Ecuyer-CMRG they do not.
source /etc/profile >/dev/null 2>&1; module load stack/2024-06 gcc/12.2.0 r/4.4.0 >/dev/null 2>&1
export OMP_NUM_THREADS=1
for k in "Mersenne-Twister" "L'Ecuyer-CMRG"; do for r in 1 2; do
  echo -n "$k run $r: "; Rscript -e "RNGkind(\"$k\"); set.seed(68); cat(unlist(parallel::mclapply(1:3, function(i) runif(1))), '\n')"
done; done
