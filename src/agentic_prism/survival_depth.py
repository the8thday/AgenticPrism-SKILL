"""Right-censored RMST contrasts, accelerated failure time, and stratified proportional hazards."""

import warnings
import numpy as np
from scipy.optimize import minimize
from scipy.special import log_ndtr
from scipy.stats import norm
from statsmodels.duration.hazard_regression import PHReg
from statsmodels.tools.numdiff import approx_hess3

from .survival import kaplan_meier

Z = norm.ppf(0.975)


def _estimate(m, se, ratio=False):
    if not np.isfinite(se) or se <= 0:
        raise ValueError("uncertainty is not estimable")
    v = np.array([m, m - Z * se, m + Z * se])
    if ratio:
        if np.max(abs(v)) > 700:
            raise ValueError("ratio interval is numerically unbounded")
        v = np.exp(v)
    return {"value": float(v[0]), "ci95": v[1:].tolist()}


def restricted_mean(time, event, tau):
    km = kaplan_meier(time, event)
    t = np.asarray(km["time"])
    s = np.asarray(km["surv"])
    if tau > max(time) and s[-1] > 0:
        raise ValueError("horizon exceeds follow-up in a group with survivors")
    use = t < tau
    steps = np.diff(np.r_[0.0, t[use], tau])
    parts = steps * np.r_[1.0, s[use]]
    area = np.cumsum(parts[::-1])[::-1]
    risk = np.asarray(km["n_risk"])[use]
    deaths = np.asarray(km["n_event"])[use]
    ok = (deaths > 0) & (risk > deaths)
    var = np.sum(area[1:][ok] ** 2 * deaths[ok] / (risk[ok] * (risk[ok] - deaths[ok])))
    return float(area[0]), float(var)


def _aft(time, e, x, names, method):
    if time.min() <= 0:
        raise ValueError("AFT requires strictly positive times")
    x = np.column_stack([np.ones(len(time)), x])
    p = x.shape[1]
    transform = np.eye(p)
    for j in range(2, p):
        sd = x[:, j].std()
        transform[j, j] = 1 / sd
        transform[0, j] = -x[:, j].mean() / sd
    design = x @ transform
    logt = np.log(time)

    def objective(q):
        sigma = np.exp(q[-1])
        z = (logt - design @ q[:-1]) / sigma
        if method == "weibull":
            hazard = np.exp(np.minimum(z, 300))
            ll = e * (z - logt - q[-1]) - hazard
            dz = e - hazard
        else:
            log_density = -0.5 * z * z - 0.5 * np.log(2 * np.pi)
            log_surv = log_ndtr(-z)
            ll = np.where(e == 1, log_density - logt - q[-1], log_surv)
            dz = np.where(e == 1, -z, -np.exp(np.minimum(log_density - log_surv, 300)))
        return -float(ll.sum()), np.r_[design.T @ dz / sigma, np.sum(e + z * dz)]

    start = np.r_[np.median(logt), np.zeros(p - 1), np.log(max(0.2, np.std(logt)))]
    fit = minimize(
        objective,
        start,
        jac=True,
        method="L-BFGS-B",
        bounds=[(None, None)] * p + [(-8, 8)],
        options={"ftol": 1e-14, "gtol": 1e-8, "maxiter": 350},
    )
    q = fit.x
    if (
        not fit.success
        or abs(q[-1]) > 7.99
        or np.max(abs(objective(q)[1])) > 1e-4 * len(time)
    ):
        raise ValueError("AFT optimizer failed to identify an interior maximum")
    info = approx_hess3(q, lambda v: objective(v)[0])
    if np.linalg.eigvalsh(info)[0] <= 0 or np.linalg.cond(info) > 1e10:
        raise ValueError("AFT information is singular or ill-conditioned")
    cov = np.linalg.inv(info)
    b = transform @ q[:-1]
    se = np.sqrt(np.diag(transform @ cov[:-1, :-1] @ transform.T))
    params = {
        name: _estimate(v, err) for name, v, err in zip(["intercept", *names], b, se)
    }
    params["scale"] = _estimate(q[-1], np.sqrt(cov[-1, -1]), True)
    return {
        "estimates": {"arm_ratio": _estimate(b[1], se[1], True)},
        "coefficients": params,
        "loglik": -float(fit.fun),
        "ratio_interpretation": "time ratio (test/control)",
        "scale_parameterization": "log(T) = X beta + scale * error",
    }


def _stratified(time, e, x, names, strata):
    if len(np.unique(strata)) < 2:
        raise ValueError("stratified Cox requires at least two prespecified strata")
    fit = PHReg(time, x, status=e, strata=strata, ties="efron")
    with warnings.catch_warnings(record=True):
        result = fit.fit(disp=False)
    beta, cov = result.params, result.cov_params()
    if (
        not np.isfinite(beta).all()
        or not np.isfinite(cov).all()
        or np.linalg.eigvalsh(cov)[0] <= 0
        or np.max(np.abs(fit.score(beta))) > 1e-5 * len(time)
    ):
        raise ValueError("stratified Cox convergence or information failure")
    se = np.sqrt(np.diag(cov))
    if any(se > 10):
        raise ValueError("stratified Cox has a weakly supported coefficient")
    return {
        "estimates": {"arm_ratio": _estimate(beta[0], se[0], True)},
        "coefficients": {k: _estimate(b, s) for k, b, s in zip(names, beta, se)},
        "ratio_interpretation": "within-stratum hazard ratio (test/control)",
        "events_by_stratum": {
            str(k): int(e[strata == k].sum()) for k in np.unique(strata)
        },
        "ties": "Efron",
        "loglik": float(result.llf),
    }


def fit_survival(data, method, arms, covariates, tau, stratum):
    out = {"status": "withheld", "diagnostics": [], "estimates": {}}
    try:
        if method == "rmst":
            means, variances = [], []
            for arm in arms:
                d = data[data.arm == arm]
                m, v = restricted_mean(d.time.to_numpy(), d.event.to_numpy(), tau)
                if v <= 0 or m <= 0:
                    raise ValueError(
                        f"{arm}: insufficient events for a positive Greenwood uncertainty"
                    )
                means.append(m)
                variances.append(v)
            a, b = means
            va, vb = variances
            out.update(
                estimates={
                    "difference": _estimate(b - a, np.sqrt(va + vb)),
                    "ratio": _estimate(
                        np.log(b / a), np.sqrt(va / a**2 + vb / b**2), True
                    ),
                },
                by_arm={
                    arm: {"mean": v, "se": float(np.sqrt(w))}
                    for arm, v, w in zip(arms, means, variances)
                },
                horizon=tau,
            )
        else:
            cols = ["arm", *covariates]
            x = np.column_stack(
                [(data.arm == arms[1]).astype(float), data[covariates].to_numpy(float)]
            )
            time = data.time.to_numpy(float)
            e = data.event.to_numpy(int)
            if (
                np.linalg.matrix_rank(np.column_stack([np.ones(len(data)), x]))
                < len(cols) + 1
            ):
                raise ValueError("rank-deficient predictors")
            if int(e.sum()) <= x.shape[1] + 2 or any(
                data[data.arm == arm].event.sum() == 0 for arm in arms
            ):
                raise ValueError("too few events or an arm without events")
            if method == "stratified_cox":
                out.update(_stratified(time, e, x, cols, data[stratum].to_numpy()))
            else:
                out.update(_aft(time, e, x, cols, method))
        out["status"] = "reported"
    except (ValueError, np.linalg.LinAlgError, FloatingPointError) as exc:
        out["diagnostics"].append(str(exc))
    return out
