"""Synthetic checks of the refit period search (no data or network needed)."""

import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent), str(HERE.parent / "deepdive_099")]

import numpy as np
import pandas as pd
import pytest

model = pytest.importorskip("model")
refit = pytest.importorskip("refit")


def synthetic(period, e, a0_mas=3.0, n=80, span=1850.0, noise=0.1, seed=1):
    rng = np.random.default_rng(seed)
    t = model.T_REF_JD - 900 + np.sort(rng.uniform(0, span, n))
    psi = rng.uniform(0, 2 * np.pi, n)
    fw = rng.uniform(-1, 1, n)
    d = pd.DataFrame({"t_jd": t, "psi": psi, "fw": fw, "sig": np.full(n, noise)})
    ti = model.thiele_innes(a0_mas, 40.0, 110.0, 60.0)
    w = model.model_w(d, [0.0, 0.0, 1.0, 0.0, 0.0], ti, period, e, 100.0)
    return d.assign(w=w + rng.normal(0, noise, n))


@pytest.mark.parametrize("period", [650.0, 1750.0])
def test_search_recovers_period_and_not_at_window_edge(period):
    # P ~ 1750 d is the regime where a single-start, fixed-window refinement stopped at the edge
    out, _, _ = refit.search(synthetic(period, 0.5))
    assert abs(out["period"] / period - 1) < 0.02
    assert not out["refine_at_bound"]
