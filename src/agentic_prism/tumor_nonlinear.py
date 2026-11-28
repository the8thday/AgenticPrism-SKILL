"""Positive-volume nonlinear growth with an animal random intercept on log volume."""

import numpy as np
from scipy.optimize import minimize
from scipy.stats import norm
from statsmodels.tools.numdiff import approx_hess3


def trajectory(day, q, kind):
    rate, shape = np.exp(q[1:3])
    if kind == "gompertz":
        return q[0] + rate * (-np.expm1(-shape * day))
    return (
        q[0]
        + rate * np.minimum(day, shape)
        + np.log1p(rate * np.maximum(day - shape, 0.0))
    )


def _gradient(day, q, kind):
    r, s = np.exp(q[1:3])
    if kind == "gompertz":
        return np.array(
            [1.0, r * (-np.expm1(-s * day)), r * s * day * np.exp(-s * day), 0.0]
        )
    after = max(day - s, 0.0)
    return np.array(
        [
            1.0,
            r * min(day, s) + r * after / (1 + r * after),
            r * s * (1 - 1 / (1 + r * after)) if day > s else 0.0,
            0.0,
        ]
    )


def _fit_arm(part, kind, baseline, endpoint):
    out = {"status": "withheld", "diagnostics": []}
    times = part.day.to_numpy(float) - baseline
    y = np.log(part.volume.to_numpy(float))
    animals, idx = np.unique(part.animal_id, return_inverse=True)
    size = np.bincount(idx)
    grid = np.unique(times)
    if (
        len(animals) < 4
        or len(grid) < 5
        or times.min() < 0
        or not 0 <= endpoint - baseline <= times.max()
    ):
        out["diagnostics"].append(
            "requires four animals, five days, and an in-range target day"
        )
        return out
    b0 = np.mean(y[times == 0])
    gain = np.mean(y[times == times.max()]) - b0
    if gain <= 0:
        out["diagnostics"].append(
            "observed end-to-baseline change does not support increasing growth"
        )
        return out
    span = times.max()
    if kind == "gompertz":
        start = [b0, np.log(max(0.1, gain * 1.2)), np.log(2 / span), 0.0]
        bounds = [
            (None, None),
            (-7, 5),
            (np.log(0.001 / span), np.log(100 / span)),
            (-12, 12),
        ]
    else:
        start = [b0, np.log(2 * gain / span), np.log(span * 0.4), 0.0]
        bounds = [
            (None, None),
            (np.log(0.001 / span), np.log(100 / span)),
            (np.log(grid[1]), np.log(grid[-2])),
            (-12, 12),
        ]

    def components(q):
        rho = np.exp(q[3])
        residual = y - trajectory(times, q, kind)
        sums = np.bincount(idx, weights=residual)
        # Decompose into within-animal centered SS and between-animal mean SS.
        ss = np.sum((residual - sums[idx] / size[idx]) ** 2) + np.sum(
            sums**2 / (size * (1 + size * rho))
        )
        return max(ss / len(y), np.finfo(float).tiny), rho

    def objective(q):
        variance, rho = components(q)
        return 0.5 * (
            len(y) * (np.log(2 * np.pi * variance) + 1) + np.sum(np.log1p(size * rho))
        )

    fit = minimize(
        objective,
        start,
        method="L-BFGS-B",
        bounds=bounds,
        options={"ftol": 1e-13, "gtol": 1e-7, "maxiter": 300},
    )
    q = fit.x
    if not fit.success or any(
        abs(v - b) < 1e-4
        for v, (lo, hi) in zip(q, bounds)
        for b in (lo, hi)
        if b is not None
    ):
        out["diagnostics"].append(
            "nonlinear mixed fit at boundary or failed to converge"
        )
        return out
    if (
        kind == "exponential_linear"
        and min(sum(grid < np.exp(q[2])), sum(grid > np.exp(q[2]))) < 2
    ):
        out["diagnostics"].append("transition needs two measured days on each side")
        return out
    info = approx_hess3(q, objective)
    if (
        not np.isfinite(info).all()
        or np.linalg.eigvalsh(info)[0] <= 0
        or np.linalg.cond(info) > 1e9
    ):
        out["diagnostics"].append(
            "nonlinear shape or random variance weakly identified"
        )
        return out
    cov = np.linalg.inv(info)
    if np.max(np.sqrt(np.diag(cov)[1:3])) > 1.5:
        out["diagnostics"].append(
            "nonlinear shape has an imprecise log-scale standard error"
        )
        return out
    v, rho = components(q)
    day = endpoint - baseline
    grad = _gradient(day, q, kind)
    at_day = float(trajectory(day, q, kind))
    grid_pred = trajectory(grid, q, kind)
    if np.max(np.abs(grid_pred)) > 700:
        out["diagnostics"].append("volume outside numeric support")
        return out
    names = (
        ("log_volume_baseline", "log_asymptote_increment", "log_decay_rate")
        if kind == "gompertz"
        else ("log_volume_baseline", "log_exponential_rate", "log_transition_time")
    )
    parameters = {
        name: {
            "value": float(q[j]),
            "ci95": (
                q[j] + np.array([-1.0, 1.0]) * norm.ppf(0.975) * np.sqrt(cov[j, j])
            ).tolist(),
        }
        for j, name in enumerate(names)
    }
    out.update(
        status="reported",
        parameters=parameters,
        random_log_baseline_sd=float(np.sqrt(v * rho)),
        residual_log_sd=float(np.sqrt(v)),
        loglik=-float(fit.fun),
        n_animals=len(animals),
        target_log_median=at_day,
        target_variance=float(grad @ cov @ grad),
        curve={
            "days": (grid + baseline).tolist(),
            "median_volume": np.exp(grid_pred).tolist(),
        },
    )
    return out


def fit_growth(data, kind, arms, baseline, endpoint):
    fits = {
        arm: _fit_arm(data[data.arm == arm], kind, baseline, endpoint) for arm in arms
    }
    reasons = [f"{key}: {m}" for key, fit in fits.items() for m in fit["diagnostics"]]
    out = {
        "status": "withheld",
        "estimates": {},
        "diagnostics": reasons,
        "by_arm": fits,
    }
    if reasons:
        return out
    a, b = (fits[k] for k in arms)
    diff = b["target_log_median"] - a["target_log_median"]
    w = norm.ppf(0.975) * np.sqrt(a["target_variance"] + b["target_variance"])
    if not np.isfinite(w) or abs(diff) + w > 700:
        reasons.append("target ratio interval unresolved")
        return out
    out.update(
        status="reported",
        estimates={
            "median_volume_ratio": {
                "value": float(np.exp(diff)),
                "ci95": np.exp([diff - w, diff + w]).tolist(),
            }
        },
        target_day=endpoint,
    )
    return out
