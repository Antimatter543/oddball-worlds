import signal
import sys
import time

S = "/home/antiraedus/Projects/oddball-worlds/.claude/worktrees/agent-a5f4fdd5e9d15402c/spikes/mdwarf_stack"
sys.path.insert(0, S + "/survey")
sys.path.insert(0, S)
import download  # noqa: E402

download._set_astroquery_ua()
import pandas as pd  # noqa: E402
from astroquery.mast import Catalogs  # noqa: E402

Catalogs._portal_api_connection.TIMEOUT = 120


def al(*_):
    raise TimeoutError("wall")


signal.signal(signal.SIGALRM, al)
t0 = time.time()
signal.alarm(180)
r = Catalogs.query_criteria(catalog="Tic", Teff=[2700, 3400], d=[0, 50], Tmag=[-5, 15],
                            objType="STAR", ra=[0, 10])
signal.alarm(0)
print(len(r), time.time() - t0)
g = pd.read_csv("/home/antiraedus/Projects/oddball-worlds/data/planets_spike/catalogs/tic_mdwarfs_50pc.csv")
g = g[(g.ra >= 0) & (g.ra <= 10)]
s = set(map(int, r["ID"]))
print("gate1 in slice", len(g), "found", len(set(g.ID) & s), "extra", len(s - set(g.ID)))
print(sorted(r.colnames)[:200])
