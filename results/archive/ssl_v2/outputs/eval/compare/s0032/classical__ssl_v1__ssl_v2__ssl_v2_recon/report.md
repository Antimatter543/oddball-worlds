# Scorer comparison on S32 (test, injection set `v1`)

Command: `python scripts/evaluate.py --compare classical ssl_v1 ssl_v2 ssl_v2_recon --split test`

## Headline

| scorer | recall@1% ~0.3% | recall@1% all | recall@0.1% all | AUROC all | null FPR | null_ccd FPR | null_dump FPR | known top1% | gate | null FPR (veto) | recall@1% all (veto) | recall@1% ~0.3% (veto) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| classical | 0.027 | 0.247 | 0.134 | 0.870 | 0.177 | 0.171 | 0.189 | 11/18 | no | 0.013 | 0.304 | 0.033 |
| ssl_v1 | 0.229 | 0.394 | 0.232 | 0.912 | 0.413 | 0.410 | 0.422 | 2/18 | no |  |  |  |
| ssl_v2 | 0.214 | 0.508 | 0.310 | 0.908 | 0.487 | 0.462 | 0.544 | 7/18 | no | 0.163 | 0.442 | 0.161 |
| ssl_v2_recon | 0.107 | 0.454 | 0.308 | 0.818 | 0.493 | 0.500 | 0.478 | 1/18 | no | 0.107 | 0.425 | 0.090 |

## Recall in top 1% at ~0.3% depth

| kind | classical | ssl_v1 | ssl_v2 | ssl_v2_recon |
|---|---|---|---|---|
| aperiodic_dipper | 0.04 | 0.20 | 0.27 | 0.12 |
| quasiperiodic_dipper | 0.04 | 0.18 | 0.30 | 0.05 |
| exocomet | 0.02 | 0.16 | 0.07 | 0.04 |
| single_dip | 0.02 | 0.28 | 0.12 | 0.16 |
| boyajian | 0.02 | 0.27 | 0.25 | 0.14 |
| outburst | 0.02 | 0.28 | 0.24 | 0.14 |
| ALL (non-null) | 0.03 | 0.23 | 0.21 | 0.11 |

## Recall in top 1% at ~1% depth

| kind | classical | ssl_v1 | ssl_v2 | ssl_v2_recon |
|---|---|---|---|---|
| aperiodic_dipper | 0.08 | 0.49 | 0.51 | 0.46 |
| quasiperiodic_dipper | 0.07 | 0.56 | 0.69 | 0.27 |
| exocomet | 0.24 | 0.53 | 0.31 | 0.29 |
| single_dip | 0.05 | 0.52 | 0.47 | 0.42 |
| boyajian | 0.08 | 0.49 | 0.66 | 0.53 |
| outburst | 0.03 | 0.57 | 0.41 | 0.30 |
| ALL (non-null) | 0.09 | 0.53 | 0.51 | 0.38 |

## Recall in top 1% at ~3% depth

| kind | classical | ssl_v1 | ssl_v2 | ssl_v2_recon |
|---|---|---|---|---|
| aperiodic_dipper | 0.34 | 0.31 | 0.58 | 0.61 |
| quasiperiodic_dipper | 0.25 | 0.50 | 0.71 | 0.49 |
| exocomet | 0.42 | 0.55 | 0.58 | 0.53 |
| single_dip | 0.16 | 0.45 | 0.67 | 0.60 |
| boyajian | 0.37 | 0.61 | 0.74 | 0.79 |
| outburst | 0.12 | 0.74 | 0.74 | 0.61 |
| ALL (non-null) | 0.28 | 0.52 | 0.67 | 0.60 |

## AUROC by kind

| kind | classical | ssl_v1 | ssl_v2 | ssl_v2_recon |
|---|---|---|---|---|
| aperiodic_dipper | 0.890 | 0.895 | 0.911 | 0.819 |
| boyajian | 0.887 | 0.912 | 0.931 | 0.896 |
| exocomet | 0.878 | 0.904 | 0.862 | 0.743 |
| null_ccd | 0.867 | 0.884 | 0.908 | 0.861 |
| null_dump | 0.879 | 0.934 | 0.930 | 0.882 |
| outburst | 0.816 | 0.929 | 0.916 | 0.805 |
| quasiperiodic_dipper | 0.893 | 0.925 | 0.925 | 0.813 |
| single_dip | 0.857 | 0.906 | 0.900 | 0.832 |

## Known positives (percentile within stratum)

| name | classical | ssl_v1 | ssl_v2 | ssl_v2_recon |
|---|---|---|---|---|
| TIC 50745441 | 1.000 | 0.987 | 0.972 | 0.838 |
| TIC 167303776 | 1.000 | 0.898 | 0.997 | 0.949 |
| TIC 4350574 | 1.000 | 0.711 | 0.981 | 0.918 |
| TIC 34397579 | 1.000 | 0.982 | 0.957 | 0.697 |
| TIC 43488669 | 1.000 | 0.998 | 0.999 | 0.993 |
| TIC 248992945 | 0.999 | 0.982 | 0.997 | 0.989 |
| TIC 50583973 | 0.997 | 0.971 | 0.943 | 0.767 |
| TIC 50658071 | 0.996 | 0.822 | 0.934 | 0.567 |
| TIC 50625269 | 0.996 | 0.830 | 0.922 | 0.774 |
| PDS 110 | 0.994 | 0.976 | 0.837 | 0.782 |
| TIC 4350339 | 0.993 | 0.797 | 0.972 | 0.774 |
| TIC 38090218 | 0.985 | 0.922 | 0.993 | 0.963 |
| TIC 284158141 | 0.972 | 0.978 | 1.000 | 0.959 |
| TIC 457231768 | 0.957 | 0.910 | 0.973 | 0.892 |
| TIC 284730577 | 0.946 | 0.542 | 0.990 | 0.887 |
| TIC 50625209 | 0.930 | 0.733 | 0.960 | 0.749 |
| beta Pic | 0.834 | 0.999 | 0.876 | 0.983 |
| TIC 4294664 | 0.787 | 0.982 | 0.991 | 0.918 |

## Plots

![compare](compare_recall_vs_depth.png)
