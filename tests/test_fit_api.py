import numpy as np
from fastapi.testclient import TestClient

from assaysvc import api, store
from assaysvc.fit import fit_curve, hill

CONC = [0.000736, 0.00368, 0.0184, 0.092, 0.46, 2.3, 11.5, 57.5]


def test_recovers_known_curve():
    x = np.log10(np.array(CONC) * 1e-6)
    y = hill(x, 0.0, -100.0, -6.5, 1.2)
    f = fit_curve(CONC, list(y))
    assert f.call == "active" and abs(f.log_ac50 + 6.5) < 0.05 and f.r2 > 0.99


def test_flat_noise_is_inactive():
    rng = np.random.default_rng(0)
    f = fit_curve(CONC, list(rng.normal(0, 3, len(CONC))))
    assert f.call == "inactive" and f.log_ac50 is None


def test_too_few_points():
    assert fit_curve([1, 2], [0, -90]).call == "inactive"


def test_api_roundtrip(tmp_path):
    api.use_database(str(tmp_path / "t.db"))
    c = api.con()
    aid = store.add_assay(c, "test", "1", "toy assay")
    x = np.log10(np.array(CONC) * 1e-6)
    store.add_compound(c, aid, {"sid": 11, "conc_um": CONC, "response": list(hill(x, 0, -90, -7, 1))})
    store.add_compound(c, aid, {"sid": 12, "conc_um": CONC, "response": [1, -2, 0, 2, -1, 1, 0, -2]})
    assert store.add_compound(c, aid, {"sid": 11, "conc_um": CONC, "response": [0] * 8}) is None  # duplicate
    client = TestClient(api.app)
    assert client.post(f"/api/assays/{aid}/fit").json()["fitted"] == 2
    actives = client.get(f"/api/assays/{aid}/compounds", params={"call": "active"}).json()
    assert [r["sid"] for r in actives] == [11]
    detail = client.get(f"/api/compounds/{actives[0]['id']}").json()
    assert len(detail["points"]) == 8 and detail["fit"]["call"] == "active"
    assert client.get("/api/compounds/999").status_code == 404
    assert client.post("/api/assays/999/fit").status_code == 404
    assert client.get(f"/api/assays/{aid}/compounds", params={"call": "maybe"}).status_code == 422
    assert client.get("/").status_code == 200
