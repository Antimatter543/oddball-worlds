"""Tests for the batched orbit search, the binning and the injection code (synthetic data only)."""

import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent), str(HERE.parent / "deepdive_099")]

import numpy as np
import pyarrow as pa
import pytest
from forward import a0_dark, m2_dark_vec, m2_from_acceleration, orbit_signal
from golden import Packed, bin_transits_arrays, pack, table_to_arrays
from inject import draw_companions, inject_dark, null_permute, null_white
from search import Backend, clip_to_orbit, dchi2_direct, fit_at, kepler_E, make_grid, search


def fake_star(rng, n=70, span=1690.0, sig=0.1):
    t = np.sort(rng.uniform(-span / 2, span / 2, n))
    psi = rng.uniform(-np.pi, np.pi, n)
    ph = 2 * np.pi * t / 365.25
    fw = np.sin(psi) * np.cos(ph) + np.cos(psi) * 0.9 * np.sin(ph)
    p5 = rng.normal(0, 3, 5)
    s, c = np.sin(psi), np.cos(psi)
    w = np.column_stack([s, c, fw, s * t / 365.25, c * t / 365.25]) @ p5
    return {"t": t, "psi": psi, "fw": fw, "sig": np.full(n, sig), "w": w}


def packed(stars, sid0=1):
    N = max(len(s["t"]) for s in stars)
    S = len(stars)
    arr = {k: np.zeros((S, N)) for k in ("t", "w", "psi", "fw", "wt")}
    arr["sig"] = np.ones((S, N))
    for i, s in enumerate(stars):
        n = len(s["t"])
        for k in ("t", "w", "psi", "fw", "sig"):
            arr[k][i, :n] = s[k]
        arr["wt"][i, :n] = 1
    return Packed(np.arange(sid0, sid0 + S), np.array([len(s["t"]) for s in stars]),
                  np.full(S, 15.0), arr["t"], arr["w"], arr["sig"], arr["psi"], arr["fw"],
                  arr["wt"])  # fmt: skip


def test_kepler_newton_converges():
    M = np.linspace(0, 2 * np.pi, 2001)
    for e in (0.0, 0.3, 0.6, 0.85, 0.9):
        E = kepler_E(np, M, e)
        assert np.max(np.abs(E - e * np.sin(E) - M)) < 1e-10


@pytest.mark.parametrize("seed", [0, 1, 2])
def test_batched_dchi2_equals_direct_least_squares(seed):
    """The QR / normal-matrix shortcut gives the same chi2 drop as a plain 9-parameter lstsq."""
    rng = np.random.default_rng(seed)
    stars = [fake_star(rng, n=rng.integers(40, 90)) for _ in range(5)]
    for s in stars:
        s["w"] = s["w"] + orbit_signal(s["t"], s["psi"], 700.0, 0.4, 100.0, 0.8, 30, 60, 50)
        s["w"] += rng.normal(0, 0.1, len(s["t"]))
    p = packed(stars)
    g = make_grid(span_days=1690, p_min=100, p_max=3000, oversample=2, eccs=(0.0, 0.5),
                  n_tp=(1, 4))  # fmt: skip
    r = search(p, g, 0.05)
    for i in range(len(p)):
        k = r["arg"][i]
        direct = dchi2_direct(p, i, g.period[k], g.ecc[k], g.tp[k], 0.05)
        assert r["dchi2"][i] == pytest.approx(direct, rel=1e-4)  # Kepler table interpolation
        # and no other grid point beats the reported best by the direct calculation
        for k2 in rng.choice(len(g), 5, replace=False):
            assert dchi2_direct(p, i, g.period[k2], g.ecc[k2], g.tp[k2], 0.05) <= r["dchi2"][i] * (
                1 + 1e-4
            )


def test_search_recovers_injected_orbit_and_ti_constants():
    rng = np.random.default_rng(7)
    s = fake_star(rng, n=80)
    a0, om, Om, inc = 1.5, 40.0, 110.0, 60.0
    s["w"] = s["w"] + orbit_signal(s["t"], s["psi"], 650.0, 0.3, 90.0, a0, om, Om, inc)
    s["w"] += rng.normal(0, 0.1, 80)
    p = packed([s])
    r = search(p, make_grid(span_days=1690, p_min=100, p_max=3000), 0.0)
    assert abs(r["period"][0] / 650.0 - 1) < 0.05
    import model as m

    _, ti, _, _ = fit_at(p, 0, 650.0, 0.3, 90.0)
    assert np.allclose(ti, m.thiele_innes(a0, om, Om, inc), atol=0.05)


def test_numpy_and_torch_agree():
    torch = pytest.importorskip("torch")
    rng = np.random.default_rng(3)
    stars = [fake_star(rng) for _ in range(4)]
    stars[0]["w"] = stars[0]["w"] + orbit_signal(stars[0]["t"], stars[0]["psi"], 900, 0.2, 0, 1,
                                                 10, 20, 30)  # fmt: skip
    for s in stars:
        s["w"] += rng.normal(0, 0.1, len(s["t"]))
    p = packed(stars)
    g = make_grid(span_days=1690, p_min=100, p_max=3000, oversample=2)
    a = search(p, g, 0.05)
    b = search(p, g, 0.05, Backend("torch", "cpu", "float64"))
    assert np.allclose(a["dchi2"], b["dchi2"], rtol=1e-8)
    assert np.array_equal(a["arg"], b["arg"])
    if torch.cuda.is_available():
        c = search(p, g, 0.05, Backend("torch", "cuda", "float32"))
        assert np.allclose(a["dchi2"], c["dchi2"], rtol=2e-3)


def test_binning_matches_hand_calculation():
    n = 3
    w = np.full((n, 10), np.nan)
    s = np.full((n, 10), np.nan)
    w[:, 1:4] = [[1.0, 2.0, 4.0], [0.0, 0.0, 0.0], [5.0, 5.0, 5.0]]
    s[:, 1:4] = [[1.0, 1.0, 2.0], [1.0, 1.0, 1.0], [1.0, 1.0, 1.0]]
    used = np.zeros((n, 10), bool)
    used[:, 1:4] = True
    used[2, 1:4] = False  # transit with no AGIS-used CCD is dropped
    t_ns = np.full((n, 10), 7.5 * 365.25 * 86400e9)  # J2017.5 in ns since J2010.0
    tab = pa.table({"source_id": [9, 9, 9], "transit_id": [1, 2, 3], "ra0": [0.0] * 3,
                    "dec0": [0.0] * 3, "obs_time_bary_corr": [0.0] * 3,
                    "parallax_factor_al": [0.1, 0.2, 0.3], "g_mag": [15.0] * 3,
                    "obs_time_tcb": [r.astype(np.int64).tolist() for r in t_ns],
                    "scan_pos_angle": [[30.0] * 10] * 3,
                    "centroid_pos_al": [list(r) for r in w],
                    "centroid_pos_error_al": [list(r) for r in s],
                    "used_by_agis_al": [list(r) for r in used]})  # fmt: skip
    b = bin_transits_arrays(table_to_arrays(tab), t_min=None)
    assert len(b["w"]) == 2
    wt = np.array([1, 1, 0.25])
    assert b["w"][0] == pytest.approx(np.sum(wt * [1, 2, 4]) / wt.sum())
    assert b["sig"][0] == pytest.approx(np.sqrt(1 / wt.sum()))
    assert b["t"][0] == pytest.approx(0.0, abs=1e-6)
    assert b["psi"][0] == pytest.approx(np.radians(30.0))
    pk = pack(b, min_transits=1)
    assert pk.n[0] == 2 and pk.wt.sum() == 2


def test_clip_removes_outlier_but_keeps_orbit():
    rng = np.random.default_rng(11)
    s = fake_star(rng, n=80)
    s["w"] = s["w"] + orbit_signal(s["t"], s["psi"], 500.0, 0.0, 0.0, 3.0, 0, 0, 30)
    s["w"] += rng.normal(0, 0.1, 80)
    s["w"][10] += 5.0  # a 50-sigma outlier
    p = packed([s])
    r = search(p, make_grid(span_days=1690, p_min=100, p_max=3000), 0.0)
    q, nclip = clip_to_orbit(p, r, 0.0, 5.0)
    assert nclip[0] >= 1 and q.wt[0, 10] == 0
    assert nclip[0] <= 3  # the 3 mas orbit itself is not clipped


def test_forward_masses_round_trip():
    m1, m2, P, plx = 1.0, 8.0, 3.0, 2.0
    a0 = a0_dark(m1, m2, P, plx)
    fm = (a0 / plx) ** 3 / P**2
    assert m2_dark_vec(fm, m1) == pytest.approx(m2, rel=1e-6)
    g = a0 * 4 * np.pi**2 / P**2  # circular-orbit acceleration
    assert m2_from_acceleration(g, plx, m1, P) == pytest.approx(m2, rel=1e-6)


def test_injection_adds_expected_signal_and_nulls_keep_sampling():
    rng = np.random.default_rng(5)
    stars = [fake_star(rng) for _ in range(6)]
    for s in stars:
        s["w"] += rng.normal(0, 0.1, len(s["t"]))
    p = packed(stars)
    comp = draw_companions(len(p), rng)
    assert np.all((comp["m2"] >= 3) & (comp["m2"] <= 30))
    assert np.all((comp["p_yr"] >= 1) & (comp["p_yr"] <= 10))
    q, a0 = inject_dark(p, np.ones(len(p)), np.full(len(p), 1.0), comp)
    assert np.allclose(a0, a0_dark(1.0, comp["m2"], comp["p_yr"], 1.0))
    i = 2
    n = p.wt[i] > 0
    P = comp["p_yr"][i] * 365.25
    sig = orbit_signal(p.t[i][n], p.psi[i][n], P, comp["ecc"][i], comp["phase"][i] * P, a0[i],
                       comp["omega"][i], comp["Omega"][i], comp["inc"][i])  # fmt: skip
    assert np.allclose(q.w[i][n] - p.w[i][n], sig)
    for nul in (null_white(p, np.zeros(len(p)), rng), null_permute(p, np.zeros(len(p)), rng)):
        assert np.array_equal(nul.t, p.t) and np.array_equal(nul.wt, p.wt)
        assert np.all(nul.w[p.wt == 0] == 0)
    # permuted residuals: the copy's deviations from the star's single-star model are the same
    # whitened residuals, in another order
    from inject import fit5

    model, _, r, _ = fit5(p, np.zeros(len(p)))
    nul = null_permute(p, np.zeros(len(p)), rng)
    for i in range(len(p)):
        n = p.wt[i] > 0
        dev = (nul.w[i][n] - model[i][n]) / p.sig[i][n]
        assert np.allclose(np.sort(dev), np.sort(r[i][n]))


def test_injected_heavy_companion_is_found_against_null():
    rng = np.random.default_rng(9)
    stars = [fake_star(rng, sig=0.12) for _ in range(30)]
    for s in stars:
        s["w"] += rng.normal(0, 0.12, len(s["t"]))
    p = packed(stars)
    g = make_grid(span_days=1690, p_min=50, p_max=4000)
    from pipeline import run_batch

    null = run_batch(null_white(p, np.zeros(len(p)), rng), g, floor=np.zeros(len(p)))
    comp = {"m2": np.full(len(p), 3.0), "p_yr": np.full(len(p), 2.0), "ecc": np.full(len(p), 0.3),
            "phase": rng.uniform(0, 1, len(p)), "omega": rng.uniform(0, 360, len(p)),
            "Omega": rng.uniform(0, 180, len(p)), "inc": np.full(len(p), 60.0)}  # fmt: skip
    q, _a0 = inject_dark(p, np.ones(len(p)), np.full(len(p), 0.2), comp)  # 5 kpc: a0 ~ 0.25 mas
    inj = run_batch(q, g, floor=np.zeros(len(p)))
    assert np.mean(inj.F > null.F.max()) > 0.9
    assert np.median(np.abs(inj.period / 730.5 - 1)) < 0.1


def test_zoom_removes_grid_mismatch_on_strong_orbit():
    """A 3 mas orbit with 0.1 mas errors: the best coarse grid point leaves residuals far above
    the noise; the local zoom gets the orbit fit down to about the noise level."""
    from search import zoom

    rng = np.random.default_rng(21)
    s = fake_star(rng, n=80)
    s["w"] = s["w"] + orbit_signal(s["t"], s["psi"], 610.0, 0.55, 37.0, 3.0, 20, 70, 40)
    s["w"] += rng.normal(0, 0.1, 80)
    p = packed([s])
    g = make_grid(span_days=1690, p_min=50, p_max=4000)
    r = search(p, g, 0.0)
    chi_orb_grid = r["chi2_5p"][0] - r["dchi2"][0]
    z = zoom(p, {k: r[k] for k in ("dchi2", "period", "ecc", "tp")}, g, 0.0)
    chi_orb_zoom = r["chi2_5p"][0] - z["dchi2"][0]
    assert chi_orb_grid > 5 * 80  # the grid point alone fits badly
    assert chi_orb_zoom < 2.0 * 80  # zoomed: near the noise (dof ~ 71)
    assert abs(z["period"][0] / 610.0 - 1) < 0.02
