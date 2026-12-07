"""Import concentration-response data from a PubChem qHTS assay (public PUG REST, no key)."""
from __future__ import annotations

import csv
import io
import random
import re
import time
import urllib.parse
import urllib.request

BASE = "https://pubchem.ncbi.nlm.nih.gov/rest/pug/assay/aid"
CONC = re.compile(r"Activity at ([\d.]+) uM")


def _get(url: str, data: bytes | None = None) -> str:
    for attempt in range(4):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, data=data), timeout=120) as r:
                return r.read().decode()
        except OSError:
            if attempt == 3:
                raise
            time.sleep(2 ** attempt)  # PubChem throttles bursts; back off politely
    raise RuntimeError("unreachable")


def assay_name(aid: int) -> str:
    import json
    d = json.loads(_get(f"{BASE}/{aid}/description/JSON"))
    return d["PC_AssayContainer"][0]["assay"]["descr"]["name"]


def sample_sids(aid: int, n_active: int, n_inactive: int, seed: int = 0) -> list[int]:
    """A reproducible mix of compounds PubChem marked active and inactive."""
    rng = random.Random(seed)
    active = [int(s) for s in _get(f"{BASE}/{aid}/sids/TXT?sids_type=active").split()]
    inactive = [int(s) for s in _get(f"{BASE}/{aid}/sids/TXT?sids_type=inactive").split()]
    return sorted(rng.sample(active, min(n_active, len(active))) +
                  rng.sample(inactive, min(n_inactive, len(inactive))))


def _num(v: str) -> float | None:
    try:
        return float(v)
    except (TypeError, ValueError):
        return None


def parse_csv(text: str) -> list[dict]:
    rows = list(csv.reader(io.StringIO(text)))
    header = rows[0]
    conc_cols = [(i, float(m.group(1))) for i, h in enumerate(header) if (m := CONC.fullmatch(h))]
    col = {h: i for i, h in enumerate(header)}
    out = []
    for r in rows[1:]:
        if not r or not r[0].isdigit():
            continue  # RESULT_TYPE / RESULT_DESCR metadata rows
        pts = [(c, _num(r[i])) for i, c in conc_cols]
        pts = [(c, v) for c, v in pts if v is not None]
        out.append({
            "sid": int(r[col["PUBCHEM_SID"]]), "cid": int(r[col["PUBCHEM_CID"]]) if r[col["PUBCHEM_CID"]] else None,
            "smiles": r[col["PUBCHEM_EXT_DATASOURCE_SMILES"]] or None,
            "ref_outcome": r[col["PUBCHEM_ACTIVITY_OUTCOME"]].lower(),
            "ref_log_ac50": _num(r[col["Fit_LogAC50"]]) if "Fit_LogAC50" in col else None,
            "ref_curve_class": _num(r[col["Fit_CurveClass"]]) if "Fit_CurveClass" in col else None,
            "conc_um": [c for c, _ in pts], "response": [v for _, v in pts],
        })
    return out


def fetch_rows(aid: int, sids: list[int], chunk: int = 500) -> list[dict]:
    rows = []
    for i in range(0, len(sids), chunk):
        body = urllib.parse.urlencode({"sid": ",".join(map(str, sids[i:i + chunk]))}).encode()
        rows += parse_csv(_get(f"{BASE}/{aid}/CSV", data=body))
        time.sleep(0.3)
    return rows
