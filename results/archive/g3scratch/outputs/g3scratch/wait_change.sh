#!/usr/bin/env bash
# Block until wait_kernels.log grows or MAXS seconds pass; print the log.
L=/home/antiraedus/Projects/oddball-worlds/.claude/worktrees/agent-a5f4fdd5e9d15402c/outputs/g3scratch/wait_kernels.log
MAXS=${1:-580}
n=$(wc -l < "$L")
t=0
while [ "$t" -lt "$MAXS" ]; do
  m=$(wc -l < "$L")
  [ "$m" -gt "$n" ] && break
  sleep 10; t=$((t+10))
done
date +%H:%M; cat "$L"
