"""Four-parameter logistic (Hill) curve fitting for concentration-response data."""
from __future__ import annotations

import warnings
from dataclasses import asdict, dataclass

import numpy as np
from scipy.optimize import OptimizeWarning, curve_fit


def hill(log_c: np.ndarray, bottom: float, top: float, log_ac50: float, slope: float) -> np.ndarray:
    """Response at log10 concentration; `log_ac50` is where the response is halfway."""
    return bottom + (top - bottom) / (1.0 + 10.0 ** ((log_ac50 - log_c) * slope))


@dataclass
class Fit:
    bottom: float
    top: float
    log_ac50: float | None   # log10 molar; None when there is no curve to speak of
    slope: float
    r2: float
    efficacy: float          # top - bottom, in % activity
    call: str                # "active" or "inactive"

    def to_dict(self) -> dict:
        return asdict(self)


def fit_curve(conc_um: list[float], response: list[float], min_efficacy: float = 30.0,
              min_r2: float = 0.8) -> Fit:
    """Fit a 4PL curve and call the compound active or inactive.

    Concentrations are in micromolar; the fitted AC50 is reported as log10(molar) so it
    can be compared with PubChem's Fit_LogAC50 column directly. A compound is called
    active when the curve explains the data (R^2), moves the signal by at least
    `min_efficacy` percentage points, and its midpoint lies inside the tested range.
    """
    x = np.log10(np.asarray(conc_um, float) * 1e-6)
    y = np.asarray(response, float)
    ok = np.isfinite(x) & np.isfinite(y)
    x, y = x[ok], y[ok]
    flat = Fit(float(np.median(y)) if len(y) else 0.0, float(np.median(y)) if len(y) else 0.0,
               None, 0.0, 0.0, 0.0, "inactive")
    if len(x) < 4 or np.ptp(y) < 1e-9:
        return flat

    lo, hi = x.min(), x.max()
    # 1) grid over (midpoint, slope); for each pair the curve is linear in (bottom, top),
    #    so those two come from a closed-form least-squares solve. This gives a good start
    #    and avoids the optimizer wandering on noisy, flat data.
    mids = np.linspace(lo - 1, hi + 1, 61)
    slopes = np.array([0.5, 0.8, 1.0, 1.5, 2.5, 4.0])
    S = 1.0 / (1.0 + 10.0 ** ((mids[:, None, None] - x[None, None, :]) * slopes[None, :, None]))
    A0, A1 = 1.0 - S, S                      # y ~ bottom * A0 + top * A1
    a00, a01, a11 = (A0 * A0).sum(-1), (A0 * A1).sum(-1), (A1 * A1).sum(-1)
    b0, b1 = (A0 * y).sum(-1), (A1 * y).sum(-1)
    det = a00 * a11 - a01 ** 2
    det = np.where(np.abs(det) < 1e-12, np.nan, det)
    bot, top = (a11 * b0 - a01 * b1) / det, (a00 * b1 - a01 * b0) / det
    sse = ((bot[..., None] * A0 + top[..., None] * A1 - y) ** 2).sum(-1)
    i, j = np.unravel_index(np.nanargmin(sse), sse.shape)
    p0 = [float(np.clip(bot[i, j], -199, 199)), float(np.clip(top[i, j], -199, 199)), float(mids[i]), float(slopes[j])]
    best = (np.array(p0), float(sse[i, j]))
    # 2) polish all four parameters together from that start
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", OptimizeWarning)
            p, _ = curve_fit(hill, x, y, p0=p0, bounds=([-200, -200, lo - 2, 0.3], [200, 200, hi + 2, 5.0]),
                             maxfev=400)
        ss = float(np.sum((y - hill(x, *p)) ** 2))
        if ss < best[1]:
            best = (p, ss)
    except (RuntimeError, ValueError):
        pass
    if best is None:
        return flat
    p, ss_res = best
    ss_tot = float(np.sum((y - y.mean()) ** 2))
    r2 = 1.0 - ss_res / ss_tot if ss_tot > 0 else 0.0
    bottom, top, log_ac50, slope = (float(v) for v in p)
    efficacy = top - bottom
    active = r2 >= min_r2 and abs(efficacy) >= min_efficacy and lo <= log_ac50 <= hi
    return Fit(bottom, top, log_ac50 if active else None, slope, r2, efficacy,
               "active" if active else "inactive")
