# Archived results from agent worktrees

Small result files (reports, plots, metrics, configs) recovered in November 2026 from leftover agent
worktrees before they were deleted. They were never committed at the time because `outputs/` and `runs/`
are git-ignored. Paths below each folder mirror the original layout.

| Folder | Source | Contents |
|---|---|---|
| `ssl_v1/` | SSL v1 experiments | run configs and metrics, evaluation reports, UMAP plots |
| `ssl_v2/` | SSL v2 experiments | evaluation comparison, score summaries, `diag_C_hybrid` config and metrics |
| `classical/` | classical feature scores | provenance files |
| `rubin/` | Rubin outburst spike | result tables and plots |
| `sanity/` | early ingest sanity plots | two PNGs |
| `g3scratch/` | scratch scripts and smoke-test logs | as left by the run |

The large files (model checkpoints, score arrays, cached Rubin data) are in the private Hugging Face repo
`Antiraedus/oddball-worlds-runs`. The TESS light curves themselves were deleted locally; they can be
re-downloaded from MAST.
