"""Paired nonlinear mixed concentration curves with shared Gaussian donor effects.

The random high-dose response is integrated analytically. Adaptive Gauss-Hermite
quadrature integrates the remaining one-dimensional random log EC50 shift.
"""

import numpy as np
from scipy.optimize import least_squares, minimize
from scipy.special import expit, logsumexp, roots_hermitenorm
from scipy.stats import f as f_distribution, t


ARMS = ("reference", "candidate")
ENDPOINTS = ("ec50_ratio", "emax_difference")


def _withheld(reasons):
    return dict(status="withheld", estimate=None, ci95=None, reasons=list(reasons))


class _MarginalCurves:
    """Donor × quadrature node × dose-cell arrays with zero-weight padding.

    The standardized parameter vector q contains the baseline, two high-dose
    responses, two natural log EC50s, log Hill slope, and log SDs of the
    donor potency shift, donor high-dose shift, and within-cell-mean error.
    Arm-specific pairs are ordered reference followed by candidate.
    """

    def __init__(self, data, direction):
        self.groups = list(data.groupby("donor_id", sort=True))
        self.sign = 1 if direction == "increasing" else -1
        self.center_y = float(np.median(data.response))
        self.scale_y = float(np.ptp(data.response))
        self.center_x = np.median(
            np.log(data.loc[data.concentration > 0, "concentration"])
        )
        n = len(self.groups)
        shape = (n, 1, max(len(g) for _, g in self.groups))
        self.logx = np.full(shape, -np.inf)
        self.y = np.zeros(shape)
        self.arm = np.zeros(shape, dtype=int)
        self.used = np.zeros(shape, dtype=bool)
        for i, (_, part) in enumerate(self.groups):
            rows = (i, 0, slice(0, len(part)))
            dose = part.concentration.to_numpy(float)
            self.used[rows] = True
            self.logx[rows] = (
                np.log(dose, out=np.full_like(dose, -np.inf), where=dose > 0)
                - self.center_x
            )
            self.y[rows] = self.sign * (part.response - self.center_y) / self.scale_y
            self.arm[rows] = (part.arm == "candidate").astype(int)
        self.count = self.used.sum(axis=2)
        positive_log_doses = self.logx[np.isfinite(self.logx)]
        lo, hi = np.min(positive_log_doses), np.max(positive_log_doses)
        self.bounds = (
            [(-5, 5)] * 3
            + [(lo - 4, hi + 4)] * 2
            + [(-2.5, 2.5), (-9, 3), (-10, 2), (-11, 2)]
        )

    def components(self, q, z):
        """Conditional log likelihood and conditional random Emax moments at z."""
        hill, shift_sd, high_sd, sigma = np.exp(q[5:])
        arg = hill * (self.logx - q[3:5][self.arm] - shift_sd * z[:, :, None])
        f = expit(arg)
        span = q[1:3][self.arm] - q[0]
        error = (self.y - (q[0] + f * span)) * self.used
        residual_variance = sigma**2
        f2 = (f * f * self.used).sum(axis=2)
        variance = residual_variance / (residual_variance / high_sd**2 + f2)
        mean = variance * (f * error).sum(axis=2) / residual_variance
        residual = error - mean[:, :, None] * f * self.used
        # Sum of penalised squares avoids cancellation for small residual SD.
        quadratic = (residual**2).sum(axis=2) / residual_variance + mean**2 / high_sd**2
        logdet = self.count * np.log(2 * np.pi * residual_variance) + np.log1p(
            f2 * high_sd**2 / residual_variance
        )
        return -0.5 * (logdet + quadratic), f, mean, variance, residual, arg, span

    def starting_point(self):
        lo, hi = np.quantile(self.y[self.used], [0.05, 0.95])

        def residual(q):
            f = expit(np.exp(q[5]) * (self.logx - q[3:5][self.arm]))
            return (q[0] + (q[1:3][self.arm] - q[0]) * f - self.y)[self.used]

        start = [lo, hi, hi, 0, 0, 0]
        limits = np.array(self.bounds[:6]).T
        fixed = least_squares(residual, start, bounds=limits).x
        # Linearized within-donor shifts only initialize marginal maximum likelihood.
        f = expit(np.exp(fixed[5]) * (self.logx - fixed[3:5][self.arm]))
        derivative = -np.exp(fixed[5]) * (fixed[1:3][self.arm] - fixed[0]) * f * (1 - f)
        shift, emax, errors = [], [], []
        for i in range(len(self.groups)):
            mask = self.used[i, 0]
            design = np.column_stack((derivative[i, 0, mask], f[i, 0, mask]))
            e = (self.y - fixed[0] - (fixed[1:3][self.arm] - fixed[0]) * f)[i, 0, mask]
            b = np.linalg.lstsq(design, e, rcond=None)[0]
            shift.append(b[0])
            emax.append(b[1])
            errors.extend(e - design @ b)
        sd = [
            np.clip(np.std(shift), 0.03, 2),
            np.clip(np.std(emax), 0.005, 1),
            np.clip(np.std(errors), 0.002, 1),
        ]
        return np.r_[fixed, np.log(sd)]

    def proposal(self, q, order):
        """Find a mode and local width per donor, then place normal quadrature nodes."""
        grid = np.broadcast_to(np.arange(-8, 8.25, 0.25), (len(self.groups), 65))

        def posterior(z):
            return self.components(q, z)[0] - 0.5 * z * z

        center = np.take_along_axis(
            grid, np.argmax(posterior(grid), axis=1)[:, None], axis=1
        )
        left, right = center - 0.25, center + 0.25
        # Ternary search on each local bracket also works on nearly flat priors.
        for _ in range(18):
            lower = (2 * left + right) / 3
            upper = (left + 2 * right) / 3
            values = posterior(np.concatenate((lower, upper), axis=1))
            keep_left = values[:, :1] > values[:, 1:]
            left, right = (
                np.where(keep_left, left, lower),
                np.where(keep_left, upper, right),
            )
        mode = 0.5 * (left + right)
        delta = 0.001
        values = posterior(np.concatenate((mode - delta, mode, mode + delta), axis=1))
        information = -(values[:, [0]] - 2 * values[:, [1]] + values[:, [2]]) / delta**2
        width = 1 / np.sqrt(np.maximum(0.25, information))
        nodes, weights = roots_hermitenorm(order)
        z = mode + width * nodes
        # Target N(0,1) against proposal N(mode,width^2).
        logw = (
            np.log(weights / np.sqrt(2 * np.pi))
            + np.log(width)
            + 0.5 * (nodes**2 - z**2)
        )
        return z, logw

    def evaluate(self, q, proposal, *, posterior=False):
        z, logw = proposal
        loglik, f, mean, var, residual, arg, span = self.components(q, z)
        normalizer = logsumexp(loglik + logw, axis=1, keepdims=True)
        weights = np.exp(loglik + logw - normalizer)
        if posterior:
            return normalizer[:, 0], weights, f, mean
        # Scores are expectations over both donor effects. Integrating Emax exactly
        # yields the additional -f*var term in the nonlinear-parameter score.
        inv_sigma2 = np.exp(-2 * q[8])
        score_location = residual * inv_sigma2
        score_f = (
            (residual * (span + mean[:, :, None]) - f * var[:, :, None])
            * self.used
            * inv_sigma2
        )
        score_arg = score_f * f * (1 - f)
        logc = -np.exp(q[5]) * score_arg
        scale_shape = np.where(np.isfinite(arg), arg, 0.0)
        zero_arm = self.arm == 0
        one_arm = self.arm == 1
        scores = np.stack(
            [
                (score_location * (1 - f)).sum(axis=2),
                (score_location * f * zero_arm).sum(axis=2),
                (score_location * f * one_arm).sum(axis=2),
                (logc * zero_arm).sum(axis=2),
                (logc * one_arm).sum(axis=2),
                (score_arg * scale_shape).sum(axis=2),
                logc.sum(axis=2) * z * np.exp(q[6]),
                (mean**2 + var) * np.exp(-2 * q[7]) - 1,
                ((residual**2 + f * f * var[:, :, None] * self.used) * inv_sigma2).sum(
                    axis=2
                )
                - self.count,
            ],
            axis=2,
        )
        return -float(normalizer.sum()), -(scores * weights[:, :, None]).sum(
            axis=(0, 1)
        )

    def fit(self):
        q = self.starting_point()
        # Fixed nodes within each optimization permit coherent analytic gradients;
        # re-center subsequent integrations until independent orders agree.
        for _ in range(6):
            proposal = self.proposal(q, 17)
            fit = minimize(
                self.evaluate,
                q,
                args=(proposal,),
                jac=True,
                bounds=self.bounds,
                method="L-BFGS-B",
                options={"ftol": 1e-13, "gtol": 1e-6, "maxiter": 400, "maxls": 50},
            )
            q = fit.x
            check = self.proposal(q, 33)
            low, _, _, _ = self.evaluate(q, proposal, posterior=True)
            high, _, _, _ = self.evaluate(q, check, posterior=True)
            disagreement = float(np.max(np.abs(low - high)))
            if fit.success and disagreement < 1e-6:
                break
        return fit, check, disagreement

    def covariance(self, q, proposal):
        # Central difference of the analytic marginal score, including nuisance SDs.
        steps = np.eye(len(q)) * 1e-4
        hess = np.column_stack(
            [
                (self.evaluate(q + h, proposal)[1] - self.evaluate(q - h, proposal)[1])
                / (2e-4)
                for h in steps
            ]
        )
        info = 0.5 * (hess + hess.T)
        if (
            not np.isfinite(info).all()
            or np.linalg.eigvalsh(info)[0] <= 0
            or np.linalg.cond(info) > 1e10
        ):
            return None
        return np.linalg.inv(info)


def _project_out(values, design):
    """Remove a tangent design from several response columns using scaled least squares."""
    norms = np.linalg.norm(design, axis=0)
    if np.any(norms <= np.finfo(float).eps):
        return None
    normalized = design / norms
    coefficients, _, rank, _ = np.linalg.lstsq(normalized, values, rcond=1e-8)
    if rank < design.shape[1]:
        return None
    return values - normalized @ coefficients


def _interaction_diagnostic(model, q, predicted, log_shifts, high_shifts):
    """Compare local residual fits with common vs donor-specific drug contrasts.

    Shared random effects are deliberately given unrestricted donor-specific
    tangent coefficients in both fits. This keeps the diagnostic from mistaking
    shrinkage of a shared donor effect for a drug-specific departure.
    """
    alpha = 0.001
    result = dict(
        status="unavailable",
        flagged=None,
        p_value=None,
        f_statistic=None,
        df_num=None,
        df_den=None,
        alpha=alpha,
        method="Local linearized donor-by-drug lack-of-fit F screen",
        limitation="Approximate diagnostic at empirical Bayes shifts. The nominal F tail "
        "does not provide a formal treatment-interaction test. Similar curves "
        "can conceal modest donor-specific departures.",
    )
    reduced_blocks, full_blocks = [], []
    hill = np.exp(q[5])
    for i, _ in enumerate(model.groups):
        used = model.used[i, 0]
        arm = model.arm[i, 0, used]
        # All derivatives use the internally standardized response / natural log dose.
        argument = hill * (model.logx[i, 0, used] - q[3:5][arm] - log_shifts[i])
        fraction = expit(argument)
        amplitude = q[1:3][arm] - q[0] + high_shifts[i]
        d_response_d_argument = amplitude * fraction * (1 - fraction)
        shared = np.column_stack([fraction, -hill * d_response_d_argument])
        interaction = shared * (2 * arm[:, None] - 1)
        common = np.column_stack(
            [
                1 - fraction,
                d_response_d_argument * np.where(np.isfinite(argument), argument, 0.0),
            ]
        )
        residual = model.y[i, 0, used] - predicted[i, used]
        # Reduced: freely varying shared donor shifts, common drug contrasts.
        # Full: independent local high-dose and midpoint shifts in both arms.
        reduced = _project_out(np.column_stack([residual, common, interaction]), shared)
        full = _project_out(
            np.column_stack([residual, common]), np.column_stack([shared, interaction])
        )
        if full is None or reduced is None:
            result["reason"] = "Donor-specific curve tangents have insufficient rank"
            return result
        reduced_blocks.append(reduced)
        full_blocks.append(full)
    reduced = np.vstack(reduced_blocks)
    full = np.vstack(full_blocks)
    reduced_resid = _project_out(reduced[:, 0], reduced[:, 1:])
    full_resid = _project_out(full[:, 0], full[:, 1:])
    if reduced_resid is None or full_resid is None:
        result["reason"] = "Common curve tangents have insufficient rank"
        return result
    # Full model has 4 local terms per donor plus global baseline and Hill.
    # Reduced model has 2 local terms per donor plus 4 global terms.
    donor_count = len(model.groups)
    numerator_df = 2 * (donor_count - 1)
    denominator_df = len(full) - 4 * donor_count - 2
    full_ss = float(full_resid @ full_resid)
    reduced_ss = float(reduced_resid @ reduced_resid)
    if denominator_df <= 0 or full_ss <= np.finfo(float).eps * len(full):
        result["reason"] = "Within-curve residual variance is unresolved"
        return result
    statistic = (
        max(0.0, reduced_ss - full_ss) / numerator_df / (full_ss / denominator_df)
    )
    p_value = float(f_distribution.sf(statistic, numerator_df, denominator_df))
    result.update(
        status="computed",
        flagged=p_value < alpha,
        p_value=p_value,
        f_statistic=statistic,
        df_num=numerator_df,
        df_den=denominator_df,
    )
    return result


def _display_grid(model, q, donor, arm, doses, nodes, weights, high_shift):
    """Evaluate the fitted conditional mean on a grid within this curve's measured range."""
    positive = doses[doses > 0]
    grid = np.geomspace(positive.min(), positive.max(), num=81)
    if np.any(doses == 0):
        grid = np.r_[np.linspace(0.0, positive.min(), num=17), grid]
    grid = np.unique(np.r_[grid, doses])
    log_x = np.log(grid, out=np.full_like(grid, -np.inf), where=grid > 0)
    log_ec50 = model.center_x + q[3 + arm] + np.exp(q[6]) * nodes
    fraction = expit(np.exp(q[5]) * (log_x[None, :] - log_ec50[:, None]))
    span = q[1 + arm] + high_shift - q[0]
    response = model.center_y + model.sign * model.scale_y * (
        q[0] + weights @ (span[:, None] * fraction)
    )
    return [
        dict(
            donor_id=str(donor),
            arm=ARMS[arm],
            concentration=float(x),
            predicted=float(y),
        )
        for x, y in zip(grid, response)
    ]


def fit_donor_curves(data, direction, *, display_grid=False):
    """Fit common-slope curves to one equally weighted mean per donor/arm/dose."""
    if direction not in ("increasing", "decreasing"):
        raise ValueError("direction must be increasing or decreasing")
    reasons = []
    out = dict(
        endpoints={key: _withheld([]) for key in ENDPOINTS},
        parameters={},
        donors=[],
        predictions=[],
        curve_grid=[],
        diagnostics={"reasons": reasons},
    )
    if (
        not np.isfinite(data[["response", "concentration"]].to_numpy(float)).all()
        or (data.concentration < 0).any()
    ):
        raise ValueError("cell means and nonnegative concentrations must be finite")
    if (
        data[["donor_id", "arm"]].isna().any().any()
        or data.duplicated(["donor_id", "arm", "concentration"]).any()
    ):
        raise ValueError(
            "one mean and complete IDs required per donor/arm/concentration"
        )
    if data.donor_id.nunique() < 4:
        reasons.append("fewer than four independent paired donors")
    if set(data.arm) != set(ARMS):
        reasons.append("both reference and candidate arms required")
    sign = 1 if direction == "increasing" else -1
    for donor, part in data.groupby("donor_id"):
        for arm in ARMS:
            curve = part[part.arm == arm].sort_values("concentration")
            if len(curve) < 5 or (curve.concentration > 0).sum() < 4:
                reasons.append(
                    f"{donor}/{arm}: needs five levels including four positive concentrations"
                )
            elif sign * (curve.response.iloc[-1] - curve.response.iloc[0]) <= 0:
                reasons.append(
                    f"{donor}/{arm}: observed end-to-end change is flat or opposite to declared direction"
                )
    if reasons:
        out["endpoints"] = {key: _withheld(reasons) for key in ENDPOINTS}
        return out
    model = _MarginalCurves(data, direction)
    if not np.isfinite(model.scale_y):
        raise ValueError(
            "response range exceeds numeric support; rescale the response unit"
        )
    fit, proposal, disagreement = model.fit()
    q = fit.x
    diag = out["diagnostics"]
    nll, score = model.evaluate(q, proposal)
    diag.update(
        max_abs_marginal_score_per_cell=float(np.max(np.abs(score)) / len(data)),
        optimizer_success=bool(fit.success),
        max_donor_quadrature_loglik_difference=disagreement,
        log_likelihood=float(-nll - len(data) * np.log(model.scale_y)),
        interval_method="Observed marginal information with t critical value, independent donors minus one df",
    )
    if not fit.success or disagreement >= 1e-6:
        reasons.append("marginal fit convergence or quadrature accuracy insufficient")
    if any(min(v - lo, hi - v) < 1e-4 for v, (lo, hi) in zip(q, model.bounds)):
        reasons.append("fixed or variance parameter at numerical boundary")
    cov = model.covariance(q, proposal)
    if cov is None:
        reasons.append("marginal observed information singular or unstable")
    scale = sign * model.scale_y
    baseline, emax_reference, emax_candidate = model.center_y + scale * q[:3]
    log_ec_reference, log_ec_candidate = model.center_x + q[3:5]
    if max(abs(log_ec_reference), abs(log_ec_candidate)) > 700:
        reasons.append("absolute EC50 exceeds numeric support")
        out["endpoints"] = {key: _withheld(reasons) for key in ENDPOINTS}
        return out
    hill, shift_sd, high_sd, sigma = np.exp(q[5:])
    out["parameters"] = dict(
        baseline=float(baseline),
        hill=float(hill),
        ec50_reference=float(np.exp(log_ec_reference)),
        ec50_candidate=float(np.exp(log_ec_candidate)),
        emax_reference=float(emax_reference),
        emax_candidate=float(emax_candidate),
        sd_log_ec50=float(shift_sd),
        sd_emax=float(model.scale_y * high_sd),
        residual_sd=float(model.scale_y * sigma),
    )
    gates = {key: [] for key in ENDPOINTS}
    _, weights, f, mean = model.evaluate(q, proposal, posterior=True)
    z, _ = proposal
    # Posterior mean fitted response integrates f and Emax jointly. It need not
    # equal a plug-in curve evaluated at posterior mean random effects.
    fit_y = q[0] + (q[1:3][model.arm] - q[0] + mean[:, :, None]) * f
    conditional = (weights[:, :, None] * fit_y).sum(axis=1)
    predicted = model.center_y + scale * conditional
    interaction_check = _interaction_diagnostic(
        model,
        q,
        conditional,
        shift_sd * (weights * z).sum(axis=1),
        (weights * mean).sum(axis=1),
    )
    diag["donor_interaction_diagnostic"] = interaction_check
    if interaction_check["status"] == "unavailable":
        reasons.append(
            "Donor-by-drug lack-of-fit screen unavailable: "
            + interaction_check["reason"]
        )
    elif interaction_check["flagged"]:
        reasons.append(
            "Donor-by-drug lack-of-fit screen detected systematic departures from common drug effects"
        )

    for i, (donor, part) in enumerate(model.groups):
        u = float(shift_sd * (weights[i] @ z[i]))
        b = float(scale * (weights[i] @ mean[i]))
        donor_result = dict(
            donor_id=str(donor), log_ec50_shift=u, emax_shift=b, curves=[]
        )
        out["donors"].append(donor_result)
        response = part.response.to_numpy(float)
        for k, arm in enumerate(ARMS):
            idx = np.flatnonzero(part.arm.to_numpy() == arm)
            doses = part.concentration.to_numpy(float)[idx]
            if display_grid:
                out["curve_grid"].extend(
                    _display_grid(model, q, donor, k, doses, z[i], weights[i], mean[i])
                )
            log_ec = model.center_x + q[3 + k] + u
            logdose = np.log(doses, out=np.full_like(doses, -np.inf), where=doses > 0)
            frac = expit(hill * (logdose - log_ec))
            emax = float((emax_reference, emax_candidate)[k] + b)
            issues = []

            def flag(keys, message):
                issues.append(message)
                for key in keys:
                    gates[key].append(f"{donor}/{arm}: {message}")

            if (
                log_ec < -700
                or log_ec > 700
                or np.min(frac) > 0.20
                or np.max(frac) < 0.80
            ):
                flag(
                    ("ec50_ratio",),
                    "insufficient observations on both sides of the fitted midpoint (20% to 80%)",
                )
            if np.max(frac) < 0.90:
                flag(
                    ("emax_difference",),
                    "high-dose plateau has less than 90% model support",
                )
            residuals = response[idx] - predicted[i, idx]
            observed_gain = sign * (
                response[idx[np.argmax(doses)]] - response[idx[np.argmin(doses)]]
            )
            noise = out["parameters"]["residual_sd"]
            if observed_gain < 3 * noise or sign * (emax - baseline) < 3 * noise:
                flag(ENDPOINTS, "dynamic range smaller than three residual SDs")
            order = np.argsort(doses)
            # Opposed systematic residuals can reveal an arm-specific donor effect
            # hidden by the common donor shifts or a hook at the high end.
            if np.any(
                np.abs(np.convolve(residuals[order], np.ones(3) / 3, mode="valid"))
                > 2.5 * noise
            ):
                flag(
                    ENDPOINTS,
                    "systematic local deviation from the shared-effects curve",
                )
            donor_result["curves"].append(
                dict(
                    arm=arm,
                    ec50=float(np.exp(log_ec)) if abs(log_ec) <= 700 else None,
                    emax=emax,
                    reasons=issues,
                    min_fitted_fraction=float(frac.min()),
                    max_fitted_fraction=float(frac.max()),
                )
            )
        for j, row in enumerate(part.itertuples(index=False)):
            out["predictions"].append(
                dict(
                    donor_id=str(donor),
                    arm=row.arm,
                    concentration=float(row.concentration),
                    response=float(row.response),
                    predicted=float(predicted[i, j]),
                    residual=float(row.response - predicted[i, j]),
                )
            )
    critical = t.ppf(0.975, len(model.groups) - 1)
    for key, indexes, factor in [
        ("ec50_ratio", (3, 4), 1.0),
        ("emax_difference", (1, 2), scale),
    ]:
        issues = reasons + gates[key]
        if not issues:
            a, b = indexes
            est = factor * (q[b] - q[a])
            variance = factor**2 * (cov[a, a] + cov[b, b] - 2 * cov[a, b])
            width = critical * np.sqrt(max(0.0, variance))
            values = np.array([est, est - width, est + width])
            if (
                not np.isfinite(values).all()
                or width <= 0
                or (key == "ec50_ratio" and np.abs(values).max() > 700)
            ):
                issues.append("contrast uncertainty exceeds numerical support")
            else:
                if key == "ec50_ratio":
                    values = np.exp(values)
                out["endpoints"][key] = dict(
                    status="reported",
                    estimate=float(values[0]),
                    ci95=values[1:].tolist(),
                    reasons=[],
                )
        if issues:
            out["endpoints"][key] = _withheld(issues)
    return out
