"""Cross-match the candidate list with Mueller-Horn et al. 2026 (A&A 709, A62), added 2026-12-04.

That catalogue (VizieR J/A+A/709/A62) lists Gaia DR3 stars whose single-star astrometry and RV
scatter suggest an unseen companion, with a fitted period and companion mass: table1 is the
red-giant sample (~21,000 rows), table2 the main-sequence sample (~19,700 rows). It was missed
in the first pass, which matched only El-Badry 2024, Shahaf 2023/2024, Andrews 2022 and the
DR4 papers. Found by the verification cone search on 6687541573416724608.

Downloads both tables once (anonymous, CfA mirror then IDIA; CDS itself was down on 4 Dec) to
``<data>/gaia_dr4/ns_search/muellerhorn26/`` and writes the matches for every row of
``results/gaia_bh/gaia_ns_candidates.csv`` to ``results/gaia_bh/gaia_ns_muellerhorn26.csv``.

    ODDBALL_DATA=... uv run python -I spikes/gaia_bh/ns_search/lit_muellerhorn.py
"""

from __future__ import annotations

import io
import sys
import urllib.request
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent)]

import pandas as pd
from common import DR4, RESULTS

from oddball.common.http import ANON_USER_AGENT

CACHE = DR4 / "ns_search" / "muellerhorn26"
HOSTS = ("vizier.cfa.harvard.edu", "vizier.idia.ac.za")
COLS = "GaiaDR3,Mass,fitPer,fitcpMass,E_fitcpMass,e_fitcpMass,MassSigni,fQual"
TABLES = {"table1": "RGB", "table2": "MS"}


def parse_tsv(txt: str) -> pd.DataFrame:
    """VizieR asu-tsv: comment lines, then header, units, dashes, rows."""
    lines = [ln for ln in txt.splitlines() if ln.strip() and not ln.startswith("#")]
    if len(lines) < 3:
        return pd.DataFrame()
    return pd.read_csv(io.StringIO("\n".join([lines[0], *lines[3:]])), sep="\t")


def table(name: str) -> pd.DataFrame:
    f = CACHE / f"{name}.tsv"
    if not f.exists():
        err = []
        for host in HOSTS:
            url = (f"https://{host}/viz-bin/asu-tsv?-source=J/A%2BA/709/A62/{name}"
                   f"&-out={COLS}&-out.max=unlimited")  # fmt: skip
            req = urllib.request.Request(url, headers={"User-Agent": ANON_USER_AGENT})
            try:
                with urllib.request.urlopen(req, timeout=300) as r:
                    txt = r.read().decode("utf-8", "replace")
            except Exception as e:  # noqa: BLE001 - try the next mirror, report if all fail
                err.append(f"{host}: {type(e).__name__}")
                continue
            if len(parse_tsv(txt)) < 1000:  # a silent partial answer is a failure
                err.append(f"{host}: only {len(parse_tsv(txt))} rows")
                continue
            CACHE.mkdir(parents=True, exist_ok=True)
            f.write_text(txt)
            break
        else:
            raise RuntimeError("; ".join(err))
    d = parse_tsv(f.read_text())
    d["GaiaDR3"] = pd.to_numeric(d.GaiaDR3, errors="coerce").astype("Int64")
    d["sample"] = TABLES[name]
    return d


def main():
    m = pd.concat([table(t) for t in TABLES], ignore_index=True)
    c = pd.read_csv(RESULTS / "gaia_ns_candidates.csv", usecols=["source_id", "tier"])
    j = c.merge(m, left_on="source_id", right_on="GaiaDR3").drop(columns="GaiaDR3")
    j.to_csv(RESULTS / "gaia_ns_muellerhorn26.csv", index=False, float_format="%.5g")
    print(f"{len(m)} catalogue rows ({', '.join(f'{k}: {v}' for k, v in m['sample'].value_counts().items())}); "
          f"{len(j)} of {len(c)} candidates listed")  # fmt: skip
    print(j.to_string(index=False))


if __name__ == "__main__":
    main()
