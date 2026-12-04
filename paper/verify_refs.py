"""Check every entry of refs.bib against Crossref or DataCite (doi) and the arXiv API (eprint).

For each entry it prints what the registry says (authors, year, journal, volume, first page,
title) next to what the .bib says, and flags mismatches in first author, year, volume, first
page and title. Entries with neither a doi nor an eprint are reported as "manual".

    uv run python paper/verify_refs.py > paper/refs_check.log

Anonymous user agent (oddball.common.http.ANON_USER_AGENT); about 1 request per second.
"""

from __future__ import annotations

import json
import re
import sys
import time
import unicodedata
import urllib.request
import xml.etree.ElementTree as ET
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from oddball.common.http import ANON_USER_AGENT

BIB = Path(__file__).with_name("refs.bib")
# Flags checked by hand; the log prints these as [OK*] with the reason.
KNOWN = {
    "elbadry2023bh1": "year: MNRAS 518(1) is the January 2023 issue (the ADS export in the source of "
    "arXiv:2608.06453 gives year 2023, month jan); Crossref's print date is 2022-11-18",
    "shahaf2023": "year: MNRAS 518(2), January 2023 (ADS export in arXiv:2608.06453: year 2023, month jan); "
    "Crossref's print date is 2022",
    "mann2019": "title: Crossref writes 'Mass-Luminosity-Metallicity' with en dashes, which the "
    "normaliser joins into one word; the title is otherwise identical",
    "kaufer1999": "checked by hand: The Messenger 95, pp. 8-12, title and the eight authors read from "
    "ESO's PDF of the article (eso.org/sci/publications/messenger/archive/no.95-mar99/"
    "messenger-no95-8-12.pdf); ESO's FEROS page names it as the reference paper; no DOI",
    "pourbaix2004": "title: Crossref's title carries MathML markup for 'SB9'",
    "gaiadr4": "checked by hand: the Gaia DR4 documentation bibliography lists 'Gaia Collaboration, "
    "A. Brown, and A. Vallenari (2026b) Gaia Data Release 4: content and properties. submitted.'",
}
ATOM = {"a": "http://www.w3.org/2005/Atom", "x": "http://arxiv.org/schemas/atom"}


def parse_bib(text: str) -> list[dict]:
    out = []
    for m in re.finditer(r"@(\w+)\{([^,]+),(.*?)\n\}", text, flags=re.DOTALL):
        fields = {"_type": m.group(1).lower(), "_key": m.group(2).strip()}
        for f in re.finditer(r"(\w+)\s*=\s*\{(.*?)\}\s*,?\s*$", m.group(3), flags=re.MULTILINE):
            fields[f.group(1).lower()] = f.group(2)
        out.append(fields)
    return out


def norm(s: str) -> str:
    s = re.sub(r"\\[\"'`^~=.uvHc]\{?(\w)\}?", r"\1", s or "")  # TeX accents
    s = unicodedata.normalize("NFKD", s).encode("ascii", "ignore").decode()
    s = re.sub(r"<[^>]+>", " ", s)  # JATS tags in Crossref titles
    return re.sub(r"[^a-z0-9]+", " ", s.lower()).strip()


def title_overlap(a: str, b: str) -> float:
    ta, tb = set(norm(a).split()), set(norm(b).split())
    return len(ta & tb) / max(1, len(ta | tb))


def first_family(author_field: str) -> str:
    """First personal author's family name (skips a leading collaboration name)."""
    for a in author_field.split(" and "):
        a = a.strip()
        if a.startswith("{") and a.endswith("}"):
            continue  # {Gaia Collaboration}, {SDSS Collaboration}
        return norm(a.split(",")[0]) if "," in a else norm(a.split()[-1])
    return ""


def get(url: str, accept: str | None = None) -> bytes:
    hdr = {"User-Agent": ANON_USER_AGENT}
    if accept:
        hdr["Accept"] = accept
    with urllib.request.urlopen(urllib.request.Request(url, headers=hdr), timeout=60) as r:
        return r.read()


def datacite(doi: str) -> dict:
    """DataCite record (for data-set DOIs such as CaltechDATA's 10.22002, not in Crossref)."""
    a = json.loads(get(f"https://api.datacite.org/dois/{doi}"))["data"]["attributes"]
    return {
        "authors": [c.get("familyName") or c.get("name") or "" for c in a.get("creators", [])],
        "year": str(a.get("publicationYear")),
        "journal": a.get("publisher") or "",
        "volume": "",
        "page": "",
        "title": (a.get("titles") or [{}])[0].get("title", ""),
    }


def crossref(doi: str) -> dict:
    m = json.loads(get(f"https://api.crossref.org/works/{doi}"))["message"]
    authors = [a.get("family") or a.get("name") or "" for a in m.get("author", [])]
    page = (m.get("page") or m.get("article-number") or "").split("-")[0]
    # the print year is the one in bibcodes and reference lists; fall back to "issued"
    dated = m.get("published-print") or m.get("issued") or {}
    return {
        "authors": authors,
        "year": str(dated.get("date-parts", [[None]])[0][0]),
        "journal": (m.get("container-title") or [""])[0],
        "volume": m.get("volume") or "",
        "page": page,
        "title": " ".join((m.get("title") or [""]) + (m.get("subtitle") or [])),
    }


def arxiv(eid: str) -> dict:
    root = ET.fromstring(get(f"https://export.arxiv.org/api/query?id_list={eid}"))
    e = root.find("a:entry", ATOM)

    def g(k: str) -> str:
        n = e.find(k, ATOM)
        return (n.text or "").strip() if n is not None else ""

    return {
        "authors": [a.find("a:name", ATOM).text for a in e.findall("a:author", ATOM)],
        "year": g("a:published")[:4],
        "title": re.sub(r"\s+", " ", g("a:title")),
        "journal_ref": g("x:journal_ref"),
        "doi": g("x:doi"),
    }


def check(entry: dict) -> list[str]:
    lines, flags = [], []
    fam = first_family(entry.get("author", ""))
    if "doi" in entry:
        try:
            cr = (
                datacite(entry["doi"])
                if entry["doi"].startswith("10.22002/")
                else crossref(entry["doi"])
            )
        except Exception as ex:  # noqa: BLE001 - report and continue
            flags.append(f"CROSSREF/DATACITE FAILED ({type(ex).__name__})")
            cr = None
        if cr:
            reg_fams = [norm(a) for a in cr["authors"] if a]
            reg_first = next((f for f in reg_fams if "collaboration" not in f), "")
            lines.append(
                f"  crossref: {', '.join(cr['authors'][:4])}{' et al.' if len(cr['authors']) > 4 else ''}"
                f" ({cr['year']}) {cr['journal']} {cr['volume']}, {cr['page']}: {norm(cr['title'])[:110]}"
            )
            if fam and fam != reg_first and fam.replace(" ", "") != reg_first.replace(" ", ""):
                flags.append(f"first author bib={fam!r} registry={reg_first!r}")
            if entry.get("year") != cr["year"]:
                flags.append(f"year bib={entry.get('year')} registry={cr['year']}")
            if entry.get("volume", "") != cr["volume"]:
                flags.append(f"volume bib={entry.get('volume')} registry={cr['volume']}")
            bpage = entry.get("pages", "").split("--")[0]
            if bpage and bpage.lstrip("0") != cr["page"].lstrip("0"):
                flags.append(f"page bib={bpage} registry={cr['page']}")
            ov = title_overlap(entry.get("title", ""), cr["title"])
            if ov < 0.8:
                flags.append(f"title overlap {ov:.2f}")
        time.sleep(1)
    if "eprint" in entry:
        try:
            ax = arxiv(entry["eprint"])
        except Exception as ex:  # noqa: BLE001
            flags.append(f"ARXIV FAILED ({type(ex).__name__})")
            ax = None
        if ax:
            lines.append(
                f"  arXiv:{entry['eprint']}: {', '.join(ax['authors'][:4])}"
                f"{' et al.' if len(ax['authors']) > 4 else ''} ({ax['year']}) {ax['title'][:110]}"
                f" | journal_ref: {ax['journal_ref'] or '-'} | doi: {ax['doi'] or '-'}"
            )
            ax_first = next(
                (norm(a).split()[-1] for a in ax["authors"] if "collaboration" not in norm(a)), ""
            )
            if ax_first and fam and fam.split()[-1] != ax_first:
                flags.append(f"arXiv first author bib={fam!r} arXiv={ax_first!r}")
            ov = title_overlap(entry.get("title", ""), ax["title"])
            if ov < 0.8:
                flags.append(f"arXiv title overlap {ov:.2f}")
            if "doi" in entry and ax["doi"] and ax["doi"].lower() != entry["doi"].lower():
                flags.append(f"arXiv lists doi {ax['doi']}")
        time.sleep(3)
    if "doi" not in entry and "eprint" not in entry:
        flags.append("manual (no doi or eprint)")
    status = (
        "OK" if not flags else ("MANUAL" if flags == ["manual (no doi or eprint)"] else "CHECK")
    )
    if flags and entry["_key"] in KNOWN:
        status = "OK*"
        flags.append("explained: " + KNOWN[entry["_key"]])
    return [f"[{status}] {entry['_key']}"] + lines + [f"  ! {f}" for f in flags]


def main() -> None:
    entries = parse_bib(BIB.read_text())
    print(
        f"# refs.bib: {len(entries)} entries; checked {time.strftime('%Y-%m-%d %H:%M UTC', time.gmtime())}"
    )
    for e in entries:
        print("\n".join(check(e)), flush=True)


if __name__ == "__main__":
    main()
