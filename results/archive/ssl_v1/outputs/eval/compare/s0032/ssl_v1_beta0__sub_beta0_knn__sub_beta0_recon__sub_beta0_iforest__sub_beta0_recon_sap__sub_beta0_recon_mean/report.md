# Scorer comparison on S32 (val, injection set `v1`)

Command: `python scripts/evaluate.py --compare ssl_v1_beta0 sub_beta0_knn sub_beta0_recon sub_beta0_iforest sub_beta0_recon_sap sub_beta0_recon_mean --split val`

## Headline

| scorer | recall@1% ~0.3% | recall@1% all | recall@0.1% all | AUROC all | null FPR | null_ccd FPR | null_dump FPR | known top1% | gate |
|---|---|---|---|---|---|---|---|---|---|
| ssl_v1_beta0 | 0.183 | 0.391 | 0.190 | 0.908 | 0.420 | 0.490 | 0.256 | 2/18 | no |
| sub_beta0_knn | 0.054 | 0.134 | 0.080 | 0.713 | 0.187 | 0.186 | 0.189 | 1/18 | no |
| sub_beta0_recon | 0.108 | 0.487 | 0.306 | 0.922 | 0.560 | 0.662 | 0.322 | 0/18 | no |
| sub_beta0_iforest | 0.041 | 0.406 | 0.230 | 0.869 | 0.387 | 0.433 | 0.278 | 4/18 | no |
| sub_beta0_recon_sap | 0.039 | 0.367 | 0.232 | 0.831 | 0.447 | 0.505 | 0.311 | 0/18 | no |
| sub_beta0_recon_mean | 0.081 | 0.471 | 0.310 | 0.817 | 0.520 | 0.610 | 0.311 | 0/18 | no |

## Recall in top 1% at ~0.3% depth

| kind | ssl_v1_beta0 | sub_beta0_knn | sub_beta0_recon | sub_beta0_iforest | sub_beta0_recon_sap | sub_beta0_recon_mean |
|---|---|---|---|---|---|---|
| aperiodic_dipper | 0.15 | 0.04 | 0.08 | 0.03 | 0.01 | 0.04 |
| quasiperiodic_dipper | 0.20 | 0.02 | 0.02 | 0.08 | 0.01 | 0.06 |
| exocomet | 0.15 | 0.07 | 0.07 | 0.02 | 0.03 | 0.03 |
| single_dip | 0.20 | 0.04 | 0.15 | 0.05 | 0.09 | 0.10 |
| boyajian | 0.19 | 0.09 | 0.16 | 0.06 | 0.02 | 0.09 |
| outburst | 0.21 | 0.06 | 0.16 | 0.01 | 0.07 | 0.17 |
| ALL (non-null) | 0.18 | 0.05 | 0.11 | 0.04 | 0.04 | 0.08 |

## Recall in top 1% at ~1% depth

| kind | ssl_v1_beta0 | sub_beta0_knn | sub_beta0_recon | sub_beta0_iforest | sub_beta0_recon_sap | sub_beta0_recon_mean |
|---|---|---|---|---|---|---|
| aperiodic_dipper | 0.43 | 0.07 | 0.30 | 0.30 | 0.12 | 0.24 |
| quasiperiodic_dipper | 0.57 | 0.03 | 0.23 | 0.45 | 0.07 | 0.25 |
| exocomet | 0.49 | 0.16 | 0.51 | 0.28 | 0.19 | 0.36 |
| single_dip | 0.53 | 0.20 | 0.62 | 0.32 | 0.33 | 0.48 |
| boyajian | 0.50 | 0.22 | 0.65 | 0.22 | 0.38 | 0.55 |
| outburst | 0.55 | 0.23 | 0.67 | 0.11 | 0.29 | 0.60 |
| ALL (non-null) | 0.51 | 0.15 | 0.50 | 0.28 | 0.23 | 0.42 |

## Recall in top 1% at ~3% depth

| kind | ssl_v1_beta0 | sub_beta0_knn | sub_beta0_recon | sub_beta0_iforest | sub_beta0_recon_sap | sub_beta0_recon_mean |
|---|---|---|---|---|---|---|
| aperiodic_dipper | 0.38 | 0.03 | 0.41 | 0.63 | 0.18 | 0.45 |
| quasiperiodic_dipper | 0.60 | 0.03 | 0.35 | 0.81 | 0.19 | 0.39 |
| exocomet | 0.43 | 0.09 | 0.73 | 0.72 | 0.59 | 0.63 |
| single_dip | 0.48 | 0.23 | 0.85 | 0.76 | 0.73 | 0.82 |
| boyajian | 0.51 | 0.23 | 0.81 | 0.70 | 0.70 | 0.81 |
| outburst | 0.76 | 0.28 | 0.83 | 0.21 | 0.75 | 0.83 |
| ALL (non-null) | 0.53 | 0.15 | 0.66 | 0.65 | 0.53 | 0.65 |

## AUROC by kind

| kind | ssl_v1_beta0 | sub_beta0_knn | sub_beta0_recon | sub_beta0_iforest | sub_beta0_recon_sap | sub_beta0_recon_mean |
|---|---|---|---|---|---|---|
| aperiodic_dipper | 0.879 | 0.578 | 0.901 | 0.896 | 0.813 | 0.726 |
| boyajian | 0.915 | 0.737 | 0.942 | 0.848 | 0.834 | 0.860 |
| exocomet | 0.900 | 0.701 | 0.908 | 0.854 | 0.824 | 0.814 |
| null_ccd | 0.939 | 0.772 | 0.968 | 0.852 | 0.882 | 0.902 |
| null_dump | 0.728 | 0.641 | 0.744 | 0.693 | 0.659 | 0.679 |
| outburst | 0.915 | 0.822 | 0.928 | 0.821 | 0.845 | 0.867 |
| quasiperiodic_dipper | 0.940 | 0.733 | 0.919 | 0.934 | 0.825 | 0.804 |
| single_dip | 0.900 | 0.708 | 0.932 | 0.863 | 0.842 | 0.832 |

## Known positives (percentile within stratum)

| name | ssl_v1_beta0 | sub_beta0_knn | sub_beta0_recon | sub_beta0_iforest | sub_beta0_recon_sap | sub_beta0_recon_mean |
|---|---|---|---|---|---|---|
| beta Pic | 0.999 | 0.991 | 0.983 | 0.989 | 0.987 | 0.848 |
| TIC 43488669 | 0.998 | 0.890 | 0.980 | 0.994 | 0.961 | 0.075 |
| TIC 50745441 | 0.987 | 0.935 | 0.916 | 0.991 | 0.796 | 0.670 |
| TIC 248992945 | 0.982 | 0.587 | 0.970 | 0.996 | 0.954 | 0.006 |
| TIC 4294664 | 0.982 | 0.949 | 0.935 | 0.859 | 0.866 | 0.514 |
| TIC 34397579 | 0.982 | 0.909 | 0.943 | 0.987 | 0.805 | 0.017 |
| TIC 284158141 | 0.978 | 0.550 | 0.917 | 0.986 | 0.956 | 0.136 |
| PDS 110 | 0.976 | 0.927 | 0.833 | 0.978 | 0.989 | 0.186 |
| TIC 50583973 | 0.971 | 0.847 | 0.905 | 0.950 | 0.922 | 0.122 |
| TIC 38090218 | 0.922 | 0.169 | 0.969 | 0.975 | 0.981 | 0.305 |
| TIC 457231768 | 0.910 | 0.637 | 0.898 | 0.957 | 0.936 | 0.233 |
| TIC 167303776 | 0.898 | 0.469 | 0.941 | 1.000 | 0.966 | 0.000 |
| TIC 50625269 | 0.830 | 0.614 | 0.811 | 0.702 | 0.937 | 0.530 |
| TIC 50658071 | 0.822 | 0.398 | 0.888 | 0.885 | 0.677 | 0.768 |
| TIC 4350339 | 0.797 | 0.344 | 0.940 | 0.859 | 0.922 | 0.940 |
| TIC 50625209 | 0.733 | 0.367 | 0.838 | 0.705 | 0.893 | 0.767 |
| TIC 4350574 | 0.711 | 0.231 | 0.894 | 0.943 | 0.740 | 0.739 |
| TIC 284730577 | 0.542 | 0.103 | 0.852 | 0.836 | 0.755 | 0.850 |

## Plots

![compare](compare_recall_vs_depth.png)
