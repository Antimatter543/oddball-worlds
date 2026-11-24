"""Fake ODDBALL_MAIN root to exercise analyze3.py end to end on the smoke-run outputs."""
import os
import shutil
from pathlib import Path

import pandas as pd

W = Path("/home/antiraedus/Projects/oddball-worlds/.claude/worktrees/agent-a5f4fdd5e9d15402c")
REAL = Path("/home/antiraedus/Projects/oddball-worlds/outputs/planets_spike")
F = W / "outputs/g3scratch/fake/outputs/planets_spike"
if F.exists():
    shutil.rmtree(F)
(F / "gate2").mkdir(parents=True)
(F / "gate3/kaggle_out/x").mkdir(parents=True)
(F / "vetting/v2").mkdir(parents=True)
os.symlink(REAL / "gate2/frozen.json", F / "gate2/frozen.json")
for n in ("targets_100pc.csv", "targets_meta.json", "star_info.json"):
    os.symlink(REAL / "gate3" / n, F / "gate3" / n)
for n in ("val2.out.jsonl", "vet2_survey.s0of2.jsonl", "vet2_survey.s1of2.jsonl", "frozen_vet2.json"):
    os.symlink(REAL / "vetting/v2" / n, F / "vetting/v2" / n)
os.symlink(REAL / "vetting/pixel.jsonl", F / "vetting/pixel.jsonl")
SM = W / "outputs/g3scratch/smoke"
shutil.copytree(SM / "root/outputs/planets_spike/gate3/run", F / "gate3/kaggle_out/x/run")
s = pd.read_csv(SM / "sample.csv")
s["stratum"] = "6-12|<13"
s.to_csv(F / "gate3/sample.csv", index=False)
shutil.copy(SM / "ref.csv", F / "gate3/ref.csv")
print("ok")
