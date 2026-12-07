"""REST API + a small browser UI for imported dose-response assays.

    uvicorn assaysvc.api:app --reload      # then open http://127.0.0.1:8000
"""
from __future__ import annotations

import os
import time
from pathlib import Path

from fastapi import FastAPI, HTTPException, Query
from fastapi.responses import FileResponse
from pydantic import BaseModel, Field

from . import pubchem, store
from .fit import fit_curve

DB_PATH = os.environ.get("ASSAY_DB", "data/assays.db")
app = FastAPI(title="Dose-response assay service")
_con = None


def con():
    global _con
    if _con is None:
        Path(DB_PATH).parent.mkdir(parents=True, exist_ok=True)
        _con = store.connect(DB_PATH)
    return _con


def use_database(path: str) -> None:
    """Point the app at another database (tests use a temporary file)."""
    global _con, DB_PATH
    DB_PATH, _con = path, None


class ImportRequest(BaseModel):
    aid: int = Field(..., description="PubChem assay id with concentration-response columns")
    n_active: int = Field(200, ge=0, le=5000)
    n_inactive: int = Field(200, ge=0, le=5000)
    seed: int = 0


def fit_assay(assay_id: int) -> dict:
    c = con()
    ids = [r[0] for r in c.execute("SELECT id FROM compounds WHERE assay_id=?", (assay_id,))]
    t = time.perf_counter()
    for cid in ids:
        store.save_fit(c, cid, fit_curve(*store.points(c, cid)).to_dict())
    c.commit()
    return {"assay_id": assay_id, "fitted": len(ids), "seconds": round(time.perf_counter() - t, 3)}


@app.post("/api/assays/import", status_code=201)
def import_assay(req: ImportRequest):
    c = con()
    aid = store.add_assay(c, "pubchem", str(req.aid), pubchem.assay_name(req.aid))
    rows = pubchem.fetch_rows(req.aid, pubchem.sample_sids(req.aid, req.n_active, req.n_inactive, req.seed))
    added = sum(store.add_compound(c, aid, r) is not None for r in rows)
    c.commit()
    return {"assay_id": aid, "compounds_added": added, **{"fit": fit_assay(aid)}}


@app.get("/api/assays")
def list_assays():
    rows = con().execute(
        "SELECT a.*, COUNT(c.id) AS compounds, SUM(f.call='active') AS actives FROM assays a "
        "LEFT JOIN compounds c ON c.assay_id=a.id LEFT JOIN fits f ON f.compound_id=c.id GROUP BY a.id")
    return [dict(r) for r in rows]


@app.post("/api/assays/{assay_id}/fit")
def refit(assay_id: int):
    if not con().execute("SELECT 1 FROM assays WHERE id=?", (assay_id,)).fetchone():
        raise HTTPException(404, "assay not found")
    return fit_assay(assay_id)


@app.get("/api/assays/{assay_id}/compounds")
def list_compounds(assay_id: int, call: str | None = Query(None, pattern="^(active|inactive)$"),
                   limit: int = Query(50, ge=1, le=1000), offset: int = Query(0, ge=0)):
    sql = ("SELECT c.id, c.sid, c.cid, c.smiles, c.ref_outcome, c.ref_log_ac50, f.log_ac50, f.efficacy, "
           "f.r2, f.call FROM compounds c LEFT JOIN fits f ON f.compound_id=c.id WHERE c.assay_id=?")
    args: list = [assay_id]
    if call:
        sql += " AND f.call=?"
        args.append(call)
    # most potent first; compounds with no AC50 go last
    sql += " ORDER BY f.log_ac50 IS NULL, f.log_ac50 LIMIT ? OFFSET ?"
    return [dict(r) for r in con().execute(sql, args + [limit, offset])]


@app.get("/api/compounds/{compound_id}")
def get_compound(compound_id: int):
    c = con()
    row = c.execute("SELECT * FROM compounds WHERE id=?", (compound_id,)).fetchone()
    if not row:
        raise HTTPException(404, "compound not found")
    conc, resp = store.points(c, compound_id)
    fit = c.execute("SELECT * FROM fits WHERE compound_id=?", (compound_id,)).fetchone()
    return {**dict(row), "points": [{"conc_um": x, "response": y} for x, y in zip(conc, resp)],
            "fit": dict(fit) if fit else None}


@app.get("/")
def index():
    return FileResponse(Path(__file__).with_name("index.html"))
