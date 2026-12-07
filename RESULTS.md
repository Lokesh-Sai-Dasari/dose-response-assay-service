Command: `python evaluate.py --n-active 1500 --n-inactive 1500`  
Date: 2026-12-07  
Hardware: laptop, Intel Core i7-11800H, Windows 11, Python 3.12

# Results (2026-12-07, PubChem AID 588342)

3,000 compounds (1,500 that PubChem marks active), each tested at 8 concentrations.

| Check | Result |
|---|---|
| Our active/inactive call matches PubChem's | 98.1% of compounds |
| PubChem actives we also call active | 96.8% |
| Our actives that PubChem also calls active | 99.5% |
| Clean curves (PubChem class 1.1/1.2/2.1) where we report an AC50 | 730 of 732 |
| Median gap between our AC50 and PubChem's on those | 0.016 log units |
| Share within 0.5 log units (about 3x in concentration) | 99.9% |
| Curve fitting speed | 30 compounds per second |
| API: list 200 actives, p50 / p95 | 24.2 / 30.4 ms |
| API: one compound with its points and fit, p50 / p95 | 9.6 / 13.3 ms |

Machine: Windows AMD64, Python 3.12.4 (laptop, SQLite, in-process test client).
