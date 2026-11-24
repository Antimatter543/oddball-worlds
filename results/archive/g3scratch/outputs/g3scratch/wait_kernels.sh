#!/usr/bin/env bash
# Poll the five gate-3 kernels; print a line whenever a status changes; exit when none runs.
set -u
export PATH=$HOME/miniconda3/bin:$PATH
declare -A last
while true; do
  running=0
  for i in 0 1 2 3 4; do
    s=$(kaggle kernels status "antimatter543/transit-gate3-00${i}of005" 2>&1 | grep -o 'status "[^"]*"' || echo "status-unknown")
    if [[ "${last[$i]:-}" != "$s" ]]; then echo "$(date +%H:%M) shard $i: $s"; last[$i]=$s; fi
    if [[ "$s" == *RUNNING* || "$s" == *QUEUED* || "$s" == *unknown* ]]; then running=$((running+1)); fi
  done
  if [[ $running -eq 0 ]]; then echo "$(date +%H:%M) all kernels finished"; exit 0; fi
  sleep 240
done
