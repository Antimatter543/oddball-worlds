import json
import sys
from pathlib import Path

W = Path("/home/antiraedus/Projects/oddball-worlds/.claude/worktrees/agent-a5f4fdd5e9d15402c")
for p in ("spikes/mdwarf_stack", "spikes/mdwarf_stack/gate2", "spikes/mdwarf_stack/vetting",
          "spikes/mdwarf_stack/gate3", "src"):
    sys.path.insert(0, str(W / p))
import vet3  # noqa: E402
from run_vet2 import run  # noqa: E402

R = W / "outputs/g3scratch/smoke/root/outputs/planets_spike/gate3/run"
t = vet3.tasks(R / "out.h0.jsonl", R / "jobs.all.jsonl", 5.0)
# force-include every injected row's top signal as a "true" one for the smoke (plumbing only)
for x in open(R / "out.h0.jsonl"):
    r = json.loads(x)
    if r.get("inj") and r.get("signals") and r["kind"] if "kind" in r else r.get("inj") and r.get("signals"):
        jobs = {json.loads(y)["id"]: json.loads(y) for y in open(R / "jobs.all.jsonl")}
        if jobs[r["id"]]["kind"] == "far":
            t.append(("g3_true", r, jobs[r["id"]], [0]))
            break
print([(a, b["id"], d) for a, b, c, d in t])
run("smoke", t, R / "vet_smoke.jsonl", extra_only=False, shard=(0, 1))
for x in open(R / "vet_smoke.jsonl"):
    r = json.loads(x)
    print(r["key"], r.get("pop"), r.get("error"), r.get("trace", "")[-300:])
    if "stats" in r:
        from vet2 import grade2, load_frozen2
        g = grade2(r["stats"], load_frozen2(), 8.054)
        print("  tier", g["tier"], g["reasons"][:3])
