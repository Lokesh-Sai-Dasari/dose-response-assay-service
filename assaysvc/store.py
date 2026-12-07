"""SQLite storage: assays -> compounds -> measurements, plus one curve fit per compound."""
from __future__ import annotations

import json
import sqlite3

SCHEMA = """
CREATE TABLE IF NOT EXISTS assays (
    id INTEGER PRIMARY KEY, source TEXT NOT NULL, source_id TEXT NOT NULL, name TEXT NOT NULL,
    created TEXT DEFAULT CURRENT_TIMESTAMP, UNIQUE (source, source_id));
CREATE TABLE IF NOT EXISTS compounds (
    id INTEGER PRIMARY KEY, assay_id INTEGER NOT NULL REFERENCES assays(id) ON DELETE CASCADE,
    sid INTEGER, cid INTEGER, smiles TEXT,
    ref_log_ac50 REAL, ref_curve_class REAL, ref_outcome TEXT, UNIQUE (assay_id, sid));
CREATE TABLE IF NOT EXISTS measurements (
    compound_id INTEGER NOT NULL REFERENCES compounds(id) ON DELETE CASCADE,
    conc_um REAL NOT NULL, response REAL NOT NULL);
CREATE TABLE IF NOT EXISTS fits (
    compound_id INTEGER PRIMARY KEY REFERENCES compounds(id) ON DELETE CASCADE,
    bottom REAL, top REAL, log_ac50 REAL, slope REAL, r2 REAL, efficacy REAL, call TEXT);
CREATE INDEX IF NOT EXISTS idx_meas ON measurements(compound_id);
CREATE INDEX IF NOT EXISTS idx_comp ON compounds(assay_id);
CREATE INDEX IF NOT EXISTS idx_fit_call ON fits(call, log_ac50);
"""


def connect(path: str) -> sqlite3.Connection:
    con = sqlite3.connect(path, check_same_thread=False)
    con.row_factory = sqlite3.Row
    con.execute("PRAGMA foreign_keys = ON")
    con.executescript(SCHEMA)
    return con


def add_assay(con, source: str, source_id: str, name: str) -> int:
    cur = con.execute("INSERT OR IGNORE INTO assays (source, source_id, name) VALUES (?, ?, ?)",
                      (source, source_id, name))
    if cur.lastrowid and cur.rowcount:
        return cur.lastrowid
    return con.execute("SELECT id FROM assays WHERE source=? AND source_id=?", (source, source_id)).fetchone()[0]


def add_compound(con, assay_id: int, rec: dict) -> int | None:
    cur = con.execute(
        "INSERT OR IGNORE INTO compounds (assay_id, sid, cid, smiles, ref_log_ac50, ref_curve_class, ref_outcome)"
        " VALUES (?, ?, ?, ?, ?, ?, ?)",
        (assay_id, rec["sid"], rec.get("cid"), rec.get("smiles"), rec.get("ref_log_ac50"),
         rec.get("ref_curve_class"), rec.get("ref_outcome")))
    if not cur.rowcount:
        return None
    cid = cur.lastrowid
    con.executemany("INSERT INTO measurements VALUES (?, ?, ?)",
                    [(cid, c, r) for c, r in zip(rec["conc_um"], rec["response"])])
    return cid


def points(con, compound_id: int) -> tuple[list[float], list[float]]:
    rows = con.execute("SELECT conc_um, response FROM measurements WHERE compound_id=? ORDER BY conc_um",
                       (compound_id,)).fetchall()
    return [r[0] for r in rows], [r[1] for r in rows]


def save_fit(con, compound_id: int, fit: dict) -> None:
    con.execute("INSERT OR REPLACE INTO fits VALUES (?, ?, ?, ?, ?, ?, ?, ?)",
                (compound_id, fit["bottom"], fit["top"], fit["log_ac50"], fit["slope"], fit["r2"],
                 fit["efficacy"], fit["call"]))


def dumps(row) -> str:
    return json.dumps(dict(row))
