## Launch package (only used if the verdict is "recommend")

Frozen list: `<OUT>/gate3/targets_100pc.csv` (19,827 stars, sha256 31f26b01...; columns as the
survey's `survey_targets.csv`, so `run_survey.py` reads it unchanged). Nothing was pushed.

**Before launching.** Merge this branch into main and push main to the private origin (the
kernels clone the repo at a pinned, pushed commit; git mode was never tested, so the first wave
can also be built with `--mode embed`, which the smoke test and gate 3 used). Re-check that
TESS-SPOC at MAST still stops at S86 (if it now has S87+, the list's real coverage improves; the
target list does not change).

**Shard plan.** SHARDS shards (the runner's position-mod-N split of the list sorted by sector
count, so every shard gets the same mix), 3 workers each, ~HOURS h per shard measured from the
gate-3 per-star CPU, guard `--budget-hours 11`; waves of 5 (the account's session cap).

**Commands** (main checkout; `PY=.venv/bin/python`; `KPY=~/miniconda3/bin/python`):
```
T=outputs/planets_spike/gate3/targets_100pc.csv
$PY -I spikes/mdwarf_stack/survey/kaggle/build_kernel.py --of SHARDS --tag survey100 \
    --targets $T --min-sectors 6 --slug transit-survey100 --mode git --commit $(git rev-parse HEAD)
TAG=survey100 SLUG=transit-survey100 spikes/mdwarf_stack/survey/kaggle/shards.sh push SHARDS 0 1 2 3 4
TAG=survey100 SLUG=transit-survey100 spikes/mdwarf_stack/survey/kaggle/shards.sh status SHARDS
#   ... push the next 5 when a wave's slots free (a refused push prints "NOT pushed")
$KPY -I spikes/mdwarf_stack/survey/kaggle/fetch_outputs.py --of SHARDS --tag survey100 \
    --slug transit-survey100 --targets $T
#   (not `shards.sh fetch`: it does not pass --targets, so merge.py would check the 50 pc list)
#   a shard stopped by the guard: build_kernel.py ... --shards I --skip-from-local, push again
```

**Vetting afterwards** (frozen v2, unchanged; at most 2 niced local processes; batches of
<= 200 stars, light curves deleted after each batch to keep the disk peak under ~150 MB):
```
O=outputs/planets_spike/survey100
$PY -I spikes/mdwarf_stack/survey/vet_rows.py --merged $O/merged/results.jsonl.gz --out $O/vet
split -l 200 $O/vet/tics_long.txt $O/vet/batch_
# per batch B:
$PY -I spikes/mdwarf_stack/survey/prep_vet.py $O/vet/batch_B --merged $O/merged/results.jsonl.gz --max-mb 150
$PY -I spikes/mdwarf_stack/vetting/fetch_sap.py list --file $O/vet/batch_B     # VET_LC_DIR=data/planets_spike/lc_cache/lc
$PY -I spikes/mdwarf_stack/gate3/catalog3.py --targets outputs/planets_spike/gate3/targets_100pc.csv \
    --tics $O/vet/batch_B --out $O/vet/star_info.json
#   run_vet2 reads the catalogue info from <OUT>/vetting/star_info.json: point it at
#   $O/vet/star_info.json (copy in for the run and restore afterwards, or the same monkeypatch
#   gate3/vet3.py uses)
VET_LC_DIR=data/planets_spike/lc_cache/lc nice -n 19 ionice -c3 $PY -I spikes/mdwarf_stack/vetting/run_vet2.py \
    survey --rows $O/vet/rows_long.jsonl --jobs $O/vet/jobs_long.jsonl --out $O/vet/vet2_100pc.jsonl
#   then delete the batch's light curves (lc_cache, vetting/sap/tic*.npz of the batch)
```
Then the pixel check on every A/B signal (`gate3/pixel3.py` style, results kept apart from the
50 pc pixel file), grading with `vet2.grade2` + `frozen_vet2.json`, and cards. Read every A/B as
"more likely false than real": see the projection for the expected number.
