"""Period pile-ups: how crowded is a candidate's period among other heavy-dark-companion orbits?

Real binaries have smooth period distributions. Spurious astrometric orbits pile up at periods
set by Gaia's scanning law (a quarter year, beats of the 63-day precession with the year). In
DR4 the heavy-dark-companion orbits around low-mass stars (dark m2 16th percentile > 1.4, m1 <=
1.2) bunch at ~43, ~47, ~75, ~91 and ~100 d, while all Orbital solutions do not. So for each
candidate this computes

    excess = (others within +-2.5% in period) / (expected from the same sample smoothed over
             +-25%, with the narrow window cut out),

a crude ratio: ~1 means a smooth neighbourhood, >> 1 means the period sits on a pile-up and the
orbit belongs to a population that is mostly spurious. It is a population statement, not a test
of the single orbit.
"""

from __future__ import annotations

import numpy as np


def excess(periods, ref_periods, narrow=0.025, wide=0.25, exclude_self=True):
    p = np.atleast_1d(np.asarray(periods, float))
    lr = np.log(np.asarray(ref_periods, float))
    out = np.full(p.shape, np.nan)
    ln, lw = np.log1p(narrow), np.log1p(wide)
    for i, pi in enumerate(p):
        if not np.isfinite(pi):
            continue
        dl = np.abs(lr - np.log(pi))
        n_narrow = np.sum(dl <= ln) - (1 if exclude_self else 0)
        n_ring = np.sum((dl > ln) & (dl <= lw))
        expect = n_ring * ln / (lw - ln)
        out[i] = (max(n_narrow, 0) + 0.5) / (expect + 0.5)
    return out
