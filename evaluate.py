"""Import a real PubChem qHTS assay, fit every curve, and check the fits against PubChem.

    python evaluate.py --smoke                  # 30 + 30 compounds
    python evaluate.py --n-active 1500 --n-inactive 1500

The default assay, AID 588342, is a public screen for compounds that inhibit or
activate firefly luciferase (a common source of false positives in other screens).
PubChem's own curve fits (Fit_LogAC50, Fit_CurveClass) are the reference.
"""
from __future__ import annotations

import argparse
import datetime
import json
import os
import platform
import statistics
import time

import numpy as np
from fastapi.testclient import TestClient

from assaysvc import api

GOOD_CLASSES = {1.1, 1.2, 2.1, -1.1, -1.2, -2.1}  # complete or near-complete curves in NCGC's scheme


def pct(xs, q):
    return float(np.percentile(xs, q)) if xs else float("nan")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--aid", type=int, default=588342)
    ap.add_argument("--n-active", type=int, default=1500)
    ap.add_argument("--n-inactive", type=int, default=1500)
    ap.add_argument("--smoke", action="store_true")
    ap.add_argument("--db", default="out/eval.db")
    a = ap.parse_args()
    if a.smoke:
        a.n_active = a.n_inactive = 30
    os.makedirs(os.path.dirname(a.db), exist_ok=True)
    if os.path.exists(a.db):
        os.remove(a.db)
    api.use_database(a.db)
    client = TestClient(api.app)

    t = time.perf_counter()
    r = client.post("/api/assays/import", json={"aid": a.aid, "n_active": a.n_active, "n_inactive": a.n_inactive})
    r.raise_for_status()
    imp = r.json()
    import_s = time.perf_counter() - t
    assay_id = imp["assay_id"]
    print(json.dumps(imp), flush=True)

    rows = client.get(f"/api/assays/{assay_id}/compounds", params={"limit": 1000}).json()
    while len(rows) < imp["compounds_added"]:
        rows += client.get(f"/api/assays/{assay_id}/compounds",
                           params={"limit": 1000, "offset": len(rows)}).json()

    con = api.con()
    ref = {r["id"]: r for r in map(dict, con.execute("SELECT id, ref_outcome, ref_curve_class FROM compounds"))}
    agree = sum((r["call"] == "active") == (r["ref_outcome"] == "active") for r in rows)
    tp = sum(r["call"] == "active" and r["ref_outcome"] == "active" for r in rows)
    ref_pos = sum(r["ref_outcome"] == "active" for r in rows)
    our_pos = sum(r["call"] == "active" for r in rows)
    good = [r for r in rows if ref[r["id"]]["ref_curve_class"] in GOOD_CLASSES and r["ref_log_ac50"] is not None]
    good_found = [r for r in good if r["log_ac50"] is not None]
    diffs = [abs(r["log_ac50"] - r["ref_log_ac50"]) for r in good_found]

    # API latency over the endpoints a scientist's browser would hit
    lat_list, lat_detail = [], []
    ids = [r["id"] for r in rows]
    for i in range(200):
        t = time.perf_counter(); client.get(f"/api/assays/{assay_id}/compounds", params={"call": "active", "limit": 200})
        lat_list.append(1000 * (time.perf_counter() - t))
        t = time.perf_counter(); client.get(f"/api/compounds/{ids[i % len(ids)]}")
        lat_detail.append(1000 * (time.perf_counter() - t))

    res = {
        "date": datetime.date.today().isoformat(), "aid": a.aid, "compounds": len(rows),
        "pubchem_active": ref_pos, "our_active": our_pos,
        "call_agreement": agree / len(rows),
        "recall_of_pubchem_actives": tp / ref_pos if ref_pos else None,
        "precision_vs_pubchem": tp / our_pos if our_pos else None,
        "good_curves": len(good), "good_curves_with_our_ac50": len(good_found),
        "median_abs_log_ac50_diff": statistics.median(diffs) if diffs else None,
        "share_within_0_5_log": float(np.mean(np.array(diffs) <= 0.5)) if diffs else None,
        "fit_seconds": imp["fit"]["seconds"], "fits_per_second": len(rows) / imp["fit"]["seconds"],
        "import_seconds_incl_download": import_s,
        "api_ms": {"list_p50": pct(lat_list, 50), "list_p95": pct(lat_list, 95),
                   "detail_p50": pct(lat_detail, 50), "detail_p95": pct(lat_detail, 95)},
        "machine": f"{platform.system()} {platform.machine()}, Python {platform.python_version()}",
    }
    with open("out/metrics.json", "w") as fh:
        json.dump(res, fh, indent=2)
    L = res["api_ms"]
    lines = [f"# Results ({res['date']}, PubChem AID {a.aid})", "",
             f"{len(rows):,} compounds ({ref_pos:,} that PubChem marks active), each tested at 8 concentrations.", "",
             "| Check | Result |", "|---|---|",
             f"| Our active/inactive call matches PubChem's | {100 * res['call_agreement']:.1f}% of compounds |",
             f"| PubChem actives we also call active | {100 * (res['recall_of_pubchem_actives'] or 0):.1f}% |",
             f"| Our actives that PubChem also calls active | {100 * (res['precision_vs_pubchem'] or 0):.1f}% |",
             f"| Clean curves (PubChem class 1.1/1.2/2.1) where we report an AC50 | {len(good_found)} of {len(good)} |",
             f"| Median gap between our AC50 and PubChem's on those | {res['median_abs_log_ac50_diff']:.3f} log units |" if diffs else "| AC50 gap | n/a |",
             f"| Share within 0.5 log units (about 3x in concentration) | {100 * (res['share_within_0_5_log'] or 0):.1f}% |",
             f"| Curve fitting speed | {res['fits_per_second']:.0f} compounds per second |",
             f"| API: list 200 actives, p50 / p95 | {L['list_p50']:.1f} / {L['list_p95']:.1f} ms |",
             f"| API: one compound with its points and fit, p50 / p95 | {L['detail_p50']:.1f} / {L['detail_p95']:.1f} ms |",
             "", f"Machine: {res['machine']} (laptop, SQLite, in-process test client)."]
    with open("out/RESULTS.md", "w") as fh:
        fh.write("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
