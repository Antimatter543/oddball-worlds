"""ang2pix_nest must reproduce the level-12 pixel encoded in Gaia source ids."""

import sys
from pathlib import Path

import numpy as np
import pytest

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent))

from healpix import ang2pix_nest, cone_pixels


def test_poles_and_faces():
    # level 0: 12 base pixels; north polar cap faces 0-3, equator 4-7, south 8-11
    assert ang2pix_nest(1, 45.0, 80.0)[0] == 0
    assert ang2pix_nest(1, 0.0, 0.0)[0] == 4
    assert ang2pix_nest(1, 45.0, -80.0)[0] == 8
    assert sorted({int(p) for p in ang2pix_nest(1, np.arange(0, 360, 5.0), 0.0)}) == [4, 5, 6, 7]


def test_matches_gaia_source_ids():
    from common import BH_FILE  # needs the downloaded BH table

    if not BH_FILE.exists():
        pytest.skip("BH table not downloaded")
    import pandas as pd

    d = pd.read_parquet(BH_FILE, columns=["source_id", "ra", "dec"])
    got = ang2pix_nest(4096, d.ra.to_numpy(), d.dec.to_numpy())
    want = d.source_id.to_numpy() >> 35
    # DR4 positions (J2017.5) can sit a hair outside the pixel the id was minted from
    assert np.mean(got == want) > 0.95


def test_cone_contains_centre():
    pix = cone_pixels(94.483277, -64.873597, 30.0)
    assert int(ang2pix_nest(4096, 94.483277, -64.873597)[0]) in pix
    assert 1 <= len(pix) <= 9
