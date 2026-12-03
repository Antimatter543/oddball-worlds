"""Literature lists of neutron-star / compact-companion candidates, in one table, matched to DR4.

Inputs are small CSVs extracted (2026-12-03) from the papers' own tables or their VizieR
catalogues, kept under ``<data>/gaia_dr4/ns_search/lit/`` (not committed):

* ``elbadry2024_ns.csv``: the 21 NS candidates of El-Badry et al. 2024 (arXiv:2405.00089,
  OJAp 7, 58), DR3 ids, joint Gaia + RV masses.
* ``elbadry2024_all_followup.csv``: their verdict on all 60 followed-up Andrews / Shahaf candidates.
* ``andrews2022.csv``: 24 candidates of Andrews et al. 2022 (arXiv:2207.00680).
* ``shahaf_class3.csv``: 177 AMRF class-III systems of Shahaf et al. 2023 (VizieR J/MNRAS/518/2991
  table2), with their tentative WD / NS / BH label.
* ``dr4_ns_lists.csv``: DR4-era lists. Bashi et al. 2026 (arXiv:2612.02782), 41 "dark, high
  mass-function" LIA systems (DR4 ids, f(M)/sin^3 i >= 1.46); Nelemans et al. 2026
  (arXiv:2611.36976), 3 DR3 white-dwarf primaries with heavy companions.

DR3 ids are looked up in DR4 directly (DR4 keeps most DR3 ids). Ids that are not DR4 sources are
then looked up in DR4's ``dr3_neighbourhood`` cross-match (bucket range reads). Output:
``results/gaia_bh/ns_literature_lists.csv`` (one row per list entry, with its DR4 id and
whether DR4 has an astrometric orbit and an nss_masses row for it).

    ODDBALL_DATA=/home/antiraedus/Projects/oddball-worlds/data \
        uv run python -I spikes/gaia_bh/ns_search/lit.py
"""

from __future__ import annotations

import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent))

import pandas as pd
from common import DR4, RESULTS

LIT = DR4 / "ns_search" / "lit"
NS = DR4 / "ns_search"


def assemble() -> pd.DataFrame:
    rows = []
    e = pd.read_csv(LIT / "elbadry2024_ns.csv", dtype={"gaia_dr3_source_id": "int64"})
    for r in e.itertuples():
        name = str(r.notes).split(";")[0].replace("name ", "")
        rows.append({"list": "ElBadry24_NS21", "paper": "2405.00089", "lit_id": r.gaia_dr3_source_id,
                         "lit_release": "DR3", "name": name, "lit_period": r.period_d, "lit_m1": r.m1,
                         "lit_m2": r.m2, "lit_status": "NS candidate (RV-confirmed orbit)"})  # fmt: skip
    f = pd.read_csv(LIT / "elbadry2024_all_followup.csv", dtype={"gaia_dr3_source_id": "int64"})
    for r in f.itertuples():
        rows.append({"list": "ElBadry24_followup60", "paper": "2405.00089",
                         "lit_id": r.gaia_dr3_source_id, "lit_release": "DR3", "name": r.reference,
                         "lit_period": r.gaia_period_d, "lit_status": r.status})  # fmt: skip
    a = pd.read_csv(LIT / "andrews2022.csv", dtype={"gaia_dr3_source_id": "int64"})
    for r in a.itertuples():
        rows.append({"list": "Andrews22", "paper": "2207.00680", "lit_id": r.gaia_dr3_source_id,
                         "lit_release": "DR3", "lit_period": r.period_d, "lit_m2": r.m2,
                         "lit_status": "candidate"})  # fmt: skip
    s = pd.read_csv(LIT / "shahaf_class3.csv", dtype={"gaia_dr3_source_id": "int64"})
    for r in s.itertuples():
        rows.append({"list": "Shahaf23_classIII", "paper": "2209.00828", "lit_id": r.gaia_dr3_source_id,
                         "lit_release": "DR3", "lit_period": r.period_d, "lit_m1": r.m1, "lit_m2": r.m2_amrf,
                         "lit_status": f"class III, label {r.gmm_class}; {r.comment}"})  # fmt: skip
    d = pd.read_csv(LIT / "dr4_ns_lists.csv", dtype={"gaia_source_id": "int64", "paper": str})
    for r in d.itertuples():
        lst = "Bashi26_LIA_dark41" if r.paper == "2612.02782" else "Nelemans26_WDprimary"
        rows.append({"list": lst, "paper": r.paper, "lit_id": r.gaia_source_id,
                         "lit_release": r.gaia_release, "name": r.name_in_paper, "lit_period": r.period_d,
                         "lit_m2": r.m2, "lit_status": str(r.notes)[:120]})  # fmt: skip
    return pd.DataFrame(rows)


def dr3_to_dr4(ids: list[int]) -> pd.DataFrame:
    """DR4 ids for DR3 ids via ``Cross_match/Dr3Neighbourhood`` (range reads, cached)."""
    from bucket import cached_rows

    x = cached_rows("Cross_match/Dr3Neighbourhood", ids, columns=None, id_col="dr3_source_id",
                    tag="ns_lit")  # fmt: skip
    return x


def main():
    lit = assemble()
    o = pd.concat([pd.read_parquet(NS / fn, columns=["source_id", "solution_type"])
                   for fn in ("NssTwoBodyOrbit.parquet", "NssTwoBodyOrbitSupp.parquet")])  # fmt: skip
    m = pd.concat([pd.read_parquet(NS / fn, columns=["source_id", "combination_method"])
                   for fn in ("NssMasses.parquet", "NssMassesSupp.parquet")])  # fmt: skip
    known = set(o.source_id) | set(m.source_id)
    lit["lit_id"] = lit.lit_id.astype("int64")
    # Int64 (nullable) throughout: 19-digit ids do not survive a trip through float64
    lit["dr4_source_id"] = pd.array([i if i in known else pd.NA for i in lit.lit_id], "Int64")
    lit["dr4_match"] = lit.dr4_source_id.notna().map({True: "same id in DR4 NSS", False: ""})
    todo = sorted(set(lit.lit_id[lit.dr4_source_id.isna() & (lit.lit_release == "DR3")]))
    print(f"{len(lit)} list rows, {lit.lit_id.nunique()} ids; {len(todo)} DR3 ids not in DR4 NSS")
    if todo:
        x = dr3_to_dr4(todo)
        print(x.head(20).to_string() if len(x) else "no dr3_neighbourhood rows")
        if len(x):
            x.to_csv(LIT / "dr3_neighbourhood_rows.csv", index=False)
            best = (
                x[x.probable_match].sort_values("angular_distance").drop_duplicates("dr3_source_id")
            )  # dr3_neighbourhood: source_id is the DR4 id
            mp = dict(zip(best.dr3_source_id, best.source_id, strict=True))
            for i in lit.index[lit.dr4_source_id.isna()]:
                k = lit.at[i, "lit_id"]
                if k in mp:
                    lit.at[i, "dr4_source_id"] = mp[k]
                    lit.at[i, "dr4_match"] = "dr3_neighbourhood (no DR4 NSS orbit)"
    sol = o.groupby("source_id").solution_type.apply(lambda s: "+".join(sorted(set(s))))
    meth = m.groupby("source_id").combination_method.apply(lambda s: "+".join(sorted(set(s))))
    lit["dr4_solutions"] = lit.dr4_source_id.map(sol)
    lit["dr4_mass_methods"] = lit.dr4_source_id.map(meth)
    RESULTS.mkdir(parents=True, exist_ok=True)
    lit.to_csv(RESULTS / "ns_literature_lists.csv", index=False)
    print(lit.groupby("list").agg(n=("lit_id", "size"), in_dr4_nss=("dr4_solutions",
                                  lambda s: s.notna().sum())).to_string())  # fmt: skip


if __name__ == "__main__":
    main()
