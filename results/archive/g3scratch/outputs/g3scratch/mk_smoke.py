import json
import sys
from pathlib import Path

import pandas as pd

W = Path("/home/antiraedus/Projects/oddball-worlds/.claude/worktrees/agent-a5f4fdd5e9d15402c")
sys.path.insert(0, str(W / "spikes/mdwarf_stack"))
sys.path.insert(0, str(W / "spikes/mdwarf_stack/vetting"))
sys.path.insert(0, str(W / "src"))
OUTM = Path("/home/antiraedus/Projects/oddball-worlds/outputs/planets_spike")
SM = W / "outputs/g3scratch/smoke"
SM.mkdir(parents=True, exist_ok=True)
t = pd.read_csv(OUTM / "followup/tic100_sample.csv")
t = t[(t.d >= 50) & (t.n_sectors >= 6) & (t.n_sectors <= 7) & (t.Tmag < 13)].sort_values("ID").head(1)
s = pd.DataFrame({"tic": t.ID.astype(int), "ra": t.ra, "dec": t.dec, "Tmag": t.Tmag,
                  "mass": t.mass, "rad": t.rad, "n_sectors": t.n_sectors, "order": [0], "shard": [0]})
s.to_csv(SM / "sample.csv", index=False)
v = pd.read_csv(OUTM / "vetting/v2/val_set.csv").sort_values("n_sectors").head(1).copy()
v["order"] = 0
v["shard"] = 0
v.to_csv(SM / "ref.csv", index=False)
import catalog  # noqa: E402

stars = pd.DataFrame({"tic": s.tic, "ra": s.ra, "dec": s.dec, "tmag": s.Tmag})
catalog.stars_for = lambda w: stars
catalog.INFO = SM / "star_info.json"
catalog.V = SM
inf = catalog.build(["x"])
print(s.to_string(), v[["tic", "n_sectors"]].to_string(), json.dumps(next(iter(inf.values()))["sources"]))
