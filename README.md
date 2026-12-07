# Dose-response assay service

Drug-discovery labs test each compound at a series of concentrations and record how strongly it acts at each one. A fitted S-shaped (Hill) curve turns those points into the two numbers scientists care about: **how potent** the compound is (the AC50, the concentration that gives half the maximum effect) and **how strong** its effect is. This repo is a small backend and browser UI for that workflow. It imports a real public screen from PubChem, stores it in a relational schema, fits every curve, and serves the results through a REST API. It also checks its own fits against the ones PubChem published.

## What is in it

- `assaysvc/store.py`: a SQLite schema of assays, compounds, raw measurements, and one fit per compound, with indexes for the queries the UI makes.
- `assaysvc/fit.py`: a four-parameter Hill fit. A grid search seeds the optimizer. For each candidate midpoint and slope the curve is linear in its top and bottom, so those two come from a closed-form solve. This makes fitting about 10x faster than starting the optimizer cold, and it keeps the optimizer from wandering on flat, noisy data. A compound is called active when the curve explains the data (R² at least 0.8), moves the signal at least 30 points, and has its midpoint inside the tested range.
- `assaysvc/pubchem.py`: imports a reproducible sample of active and inactive compounds through PubChem's public PUG REST API. It handles the 10,000-record cap and backs off when throttled.
- `assaysvc/api.py`: FastAPI endpoints for importing, re-fitting, listing compounds (filtered and sorted by potency, paginated), and getting one compound with its points and fit.
- `assaysvc/index.html`: a dependency-free page with a sortable compound table and an SVG plot of each curve, showing our AC50 next to PubChem's.

## Run it

```
pip install -r requirements.txt
pytest -q
python evaluate.py --smoke                        # 60 compounds, about a minute
python evaluate.py --n-active 1500 --n-inactive 1500
uvicorn assaysvc.api:app                          # then open http://127.0.0.1:8000
curl -X POST localhost:8000/api/assays/import -H "content-type: application/json" -d '{"aid": 588342, "n_active": 200, "n_inactive": 200}'
```

A CI file is in `ci/github-actions.yml`. Copy it to `.github/workflows/` to enable it.

## Results

See [RESULTS.md](RESULTS.md). The default data is PubChem AID 588342, an NCGC screen of compounds against purified firefly luciferase. It matters because compounds that inhibit luciferase show up as false hits in many other screens.

Built with AI pair-programming (Claude Code); I reviewed and ran it.
