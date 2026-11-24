# Scorer comparison on S32 (val, injection set `v1`)

Command: `python scripts/evaluate.py --compare classical ssl_v1_beta0 --split val`

## Headline

| scorer | recall@1% ~0.3% | recall@1% all | recall@0.1% all | AUROC all | null FPR | null_ccd FPR | null_dump FPR | known top1% | gate | null FPR (veto) | recall@1% all (veto) | recall@1% ~0.3% (veto) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| classical | 0.020 | 0.238 | 0.117 | 0.867 | 0.187 | 0.238 | 0.067 | 11/18 | no | 0.110 | 0.312 | 0.019 |
| ssl_v1_beta0 | 0.183 | 0.391 | 0.190 | 0.908 | 0.420 | 0.490 | 0.256 | 2/18 | no |  |  |  |

## Recall in top 1% at ~0.3% depth

| kind | classical | ssl_v1_beta0 |
|---|---|---|
| aperiodic_dipper | 0.03 | 0.15 |
| quasiperiodic_dipper | 0.02 | 0.20 |
| exocomet | 0.02 | 0.15 |
| single_dip | 0.01 | 0.20 |
| boyajian | 0.02 | 0.19 |
| outburst | 0.02 | 0.21 |
| ALL (non-null) | 0.02 | 0.18 |

## Recall in top 1% at ~1% depth

| kind | classical | ssl_v1_beta0 |
|---|---|---|
| aperiodic_dipper | 0.11 | 0.43 |
| quasiperiodic_dipper | 0.05 | 0.57 |
| exocomet | 0.10 | 0.49 |
| single_dip | 0.03 | 0.53 |
| boyajian | 0.05 | 0.50 |
| outburst | 0.03 | 0.55 |
| ALL (non-null) | 0.06 | 0.51 |

## Recall in top 1% at ~3% depth

| kind | classical | ssl_v1_beta0 |
|---|---|---|
| aperiodic_dipper | 0.32 | 0.38 |
| quasiperiodic_dipper | 0.31 | 0.60 |
| exocomet | 0.48 | 0.43 |
| single_dip | 0.19 | 0.48 |
| boyajian | 0.31 | 0.51 |
| outburst | 0.21 | 0.76 |
| ALL (non-null) | 0.30 | 0.53 |

## AUROC by kind

| kind | classical | ssl_v1_beta0 |
|---|---|---|
| aperiodic_dipper | 0.879 | 0.879 |
| boyajian | 0.874 | 0.915 |
| exocomet | 0.881 | 0.900 |
| null_ccd | 0.902 | 0.939 |
| null_dump | 0.717 | 0.728 |
| outburst | 0.793 | 0.915 |
| quasiperiodic_dipper | 0.911 | 0.940 |
| single_dip | 0.866 | 0.900 |

## Known positives (percentile within stratum)

| name | classical | ssl_v1_beta0 |
|---|---|---|
| TIC 50745441 | 1.000 | 0.987 |
| TIC 167303776 | 1.000 | 0.898 |
| TIC 4350574 | 1.000 | 0.711 |
| TIC 34397579 | 1.000 | 0.982 |
| TIC 43488669 | 1.000 | 0.998 |
| TIC 248992945 | 0.999 | 0.982 |
| TIC 50583973 | 0.997 | 0.971 |
| TIC 50658071 | 0.996 | 0.822 |
| TIC 50625269 | 0.996 | 0.830 |
| PDS 110 | 0.994 | 0.976 |
| TIC 4350339 | 0.993 | 0.797 |
| TIC 38090218 | 0.985 | 0.922 |
| TIC 284158141 | 0.972 | 0.978 |
| TIC 457231768 | 0.957 | 0.910 |
| TIC 284730577 | 0.946 | 0.542 |
| TIC 50625209 | 0.930 | 0.733 |
| beta Pic | 0.834 | 0.999 |
| TIC 4294664 | 0.787 | 0.982 |

## Plots

![compare](compare_recall_vs_depth.png)
