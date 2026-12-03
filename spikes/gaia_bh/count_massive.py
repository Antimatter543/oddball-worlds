"""How many DR4 binaries have a massive companion lower bound but are NOT in the 126-row BH table?

Downloads every file of ``Non-single_stars/NssMasses`` and ``NssMassesSupp`` (~190 MB, kept as
one column-trimmed Parquet under ``<data>/gaia_dr4/nss_masses/``) and counts rows with
``m2_lower`` above 1.4 and 3 solar masses. A count only: nothing here is vetted. In DR4
``nss_masses`` the companion mass is not computed assuming a dark companion (DR4 BH paper,
Sect. 2.1), and many rows come from orbits that the BH paper's reliability cuts would reject.

    ODDBALL_DATA=... uv run python -I spikes/gaia_bh/count_massive.py
"""

from __future__ import annotations

import datetime as dt
import io
import json
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import pandas as pd
import pyarrow.parquet as pq
from bucket import HOST, SESSION, file_index
from common import DR4, bh_table

COLS = ["source_id", "m1", "m1_lower", "m1_upper", "m2", "m2_lower", "m2_upper", "fluxratio_upper",
        "combination_method", "m1_ref", "flag"]  # fmt: skip


def fetch(product: str) -> pd.DataFrame:
    idx = file_index(product)

    def one(key):
        for attempt in range(4):
            try:
                r = SESSION.get(f"{HOST}/{key}", timeout=120)
                r.raise_for_status()
                break
            except Exception:
                if attempt == 3:
                    raise
        t = pq.read_table(io.BytesIO(r.content))
        return t.select([c for c in COLS if c in t.column_names]).to_pandas(), len(r.content)

    with ThreadPoolExecutor(max_workers=8) as ex:
        res = list(ex.map(one, idx.key))
    df = pd.concat([d for d, _ in res], ignore_index=True)
    df["product"] = product.split("/")[-1]
    return df, sum(n for _, n in res), len(idx)


def main():
    out = DR4 / "nss_masses"
    out.mkdir(parents=True, exist_ok=True)
    fp = out / "nss_masses_cols.parquet"
    if not fp.exists():
        parts, prov = [], {}
        for prod in ("Non-single_stars/NssMasses", "Non-single_stars/NssMassesSupp"):
            df, nbytes, nfiles = fetch(prod)
            parts.append(df)
            prov[prod] = {"files": nfiles, "bytes": nbytes, "rows": len(df)}
        pd.concat(parts, ignore_index=True).to_parquet(fp, index=False)
        prov["utc"] = dt.datetime.now(dt.UTC).isoformat(timespec="seconds")
        prov["host"] = HOST
        (out / "provenance.json").write_text(json.dumps(prov, indent=1))
    m = pd.read_parquet(fp)
    bh = set(bh_table().source_id)
    m["in_bh_table"] = m.source_id.isin(bh)
    print(f"nss_masses rows: {len(m)} ({m.source_id.nunique()} sources); by product:",
          m["product"].value_counts().to_dict())  # fmt: skip
    for cut in (1.4, 3.0, 5.0):
        sel = m[m.m2_lower > cut]
        n_src = sel.source_id.nunique()
        n_new = sel[~sel.in_bh_table].source_id.nunique()
        n_new_gt_m1 = sel[~sel.in_bh_table & (sel.m2_lower > sel.m1)].source_id.nunique()
        n_new_gt_2m1 = sel[~sel.in_bh_table & (sel.m2_lower > 2 * sel.m1)].source_id.nunique()
        print(f"m2_lower > {cut}: {n_src} sources, {n_new} not in the BH table; of those "
              f"{n_new_gt_m1} with m2_lower > m1 and {n_new_gt_2m1} with m2_lower > 2 m1")  # fmt: skip
        print("   not in table, by combination_method:",
              sel[~sel.in_bh_table].drop_duplicates("source_id").combination_method
              .value_counts().to_dict())  # fmt: skip


if __name__ == "__main__":
    main()
