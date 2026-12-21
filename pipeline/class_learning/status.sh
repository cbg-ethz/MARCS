#!/bin/bash
# Progress of the refits. Run on Euler at any time.
cd "$(dirname "$0")"
printf "%-12s %8s %8s %8s\n" CONFIG DONE RUNNING FAILED
for cfg in LOCO_Tazi LOCO_IWGPM LOCO_Kewan NOBLAST REPRO; do
  d=$(ls euler_results/$cfg/memberships_seed_*.rds 2>/dev/null | wc -l | tr -d ' ')
  r=$(squeue -u "$USER" -h -o "%j" 2>/dev/null | grep -c "^${cfg}_" || true)
  f=$(find logs -name "${cfg}_seed*.e" -size +0 2>/dev/null | wc -l | tr -d ' ')
  printf "%-12s %8s %8s %8s\n" "$cfg" "$d" "${r:-0}" "$f"
done
echo
echo "non-empty error logs (if any):"
find logs -name "*.e" -size +0 2>/dev/null | head -20
