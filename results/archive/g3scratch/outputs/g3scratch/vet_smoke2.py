import json
import sys
from pathlib import Path

W = Path("/home/antiraedus/Projects/oddball-worlds/.claude/worktrees/agent-a5f4fdd5e9d15402c")
for p in ("spikes/mdwarf_stack", "spikes/mdwarf_stack/gate2", "spikes/mdwarf_stack/vetting",
          "spikes/mdwarf_stack/gate3", "src"):
    sys.path.insert(0, str(W / p))
import vet3  # noqa: E402
from run_vet2 import run  # noqa: E402

G2 = Path("/home/antiraedus/Projects/oddball-worlds/outputs/planets_spike/gate2")
S = W / "outputs/g3scratch/vsmoke"
S.mkdir(exist_ok=True)
rows, jobs = [], []
jall = {}
for f in (G2 / "jobs").glob("*.jsonl"):
    for x in open(f):
        j = json.loads(x)
        jall[j["id"]] = j
for x in open(G2 / "test_real.out.jsonl"):
    r = json.loads(x)
    if r["tic"] == 340487632 and r["range"] == "long":
        rows.append(r)
for x in open(G2 / "test_inj.out.jsonl"):
    r = json.loads(x)
    if r.get("signals") and r["inj_match"][0][0] and r["signals"][0]["mes"] > 9:
        rows.append(r)
        break
for r in rows:
    j = dict(jall[r["id"]], kind="far")
    jobs.append(j)
(S / "rows.jsonl").write_text("".join(json.dumps(r) + "\n" for r in rows))
(S / "jobs.jsonl").write_text("".join(json.dumps(j) + "\n" for j in jobs))
t = vet3.tasks(S / "rows.jsonl", S / "jobs.jsonl", 8.054)
print([(a, b["id"], d) for a, b, c, d in t])
out = S / "vet.jsonl"
out.unlink(missing_ok=True)
run("smoke", t, out, extra_only=False, shard=(0, 1))
from vet2 import grade2, load_frozen2  # noqa: E402

for x in open(out):
    r = json.loads(x)
    print(r["key"], r.get("pop"), r.get("error"), r.get("trace", "")[-300:])
    if "stats" in r:
        g = grade2(r["stats"], load_frozen2(), 8.054)
        print("  tier", g["tier"], g["reasons"][:3])
