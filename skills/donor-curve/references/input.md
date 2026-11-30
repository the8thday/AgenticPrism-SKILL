# Input and estimands

Supply one CSV row per physical well, with exactly these required columns.

| Column | Meaning |
|---|---|
| donor_id | Independent biological donor. Use the same ID for that donor throughout. |
| day, plate_id, well_id | Experimental day, physical plate within day, and unique physical well on that plate. A repeated read of one well is not another replicate. |
| drug | Exact candidate or reference label in the config. |
| concentration | Finite nonnegative concentration on a linear scale in a common declared unit. Zero represents a measured zero-dose well. |
| response | Finite continuous endpoint, in a common unit and on a comparable scale for both drugs. |

If present, row-level `concentration_unit`, `response_unit`, `timepoint` and `endpoint` must match the config. Use the [working JSON example](../../../fixtures/donor_curve/config.json). Set `analysis_type` to `donor_curve`, give the input path and source, and declare the candidate, reference, endpoint, time point, response direction, dose and response units. Set `concentration_scale` to `linear`, `response_type` to `continuous`, and `independent_unit` to `donor`. Record the experimental basis for independence, within-donor pairing and the proposed curve shape. If donors share a plate/day, consider whether residual effects induce correlations across their responses or contrasts. The model has no independent batch variance term.

The curve fit requires at least four paired donors, one shared day/plate block within each donor, matched arm grids within donor, at least five distinct levels with at least four positive concentrations per arm, and equal technical-well counts per cell. Every retained well contributes to its cell mean; model residuals apply to these means. Preserve measured failures, flat donors and exclusions in the study record. Combining repeated measurements of one donor or outcome-dependent selection invalidates the corresponding population contrast.

The conditional response at concentration x is the baseline plus a fraction of the span to the high-dose response. The fraction is zero at x=0 and otherwise follows a logistic function of Hill × (log x − log EC50). Baseline and Hill are shared, with separate EC50 and high-dose response by arm. Between donors, log EC50 and high-dose response have independent Gaussian shifts, each shared across the two arms. Positive response span gives an increasing curve and negative span gives a decreasing curve. The model estimates a typical-donor EC50 ratio and an additive high-dose contrast. It assumes independent donors and Gaussian, constant-variance cell-mean errors.

To obtain a direct paired contrast, set the optional top-level `contrast_dose` before analysis. Both drugs must have been measured there in every donor on the paired block. Subtract each donor's reference mean from the candidate mean, and then weight donors equally. The 95% paired t interval assumes independent, approximately normal donor differences. The measured-dose estimand remains available under its own gates, including when a high-dose plateau is unsupported. The counts of positive, negative and tied differences describe this sample only.

The EC50 comparison uses the declared concentration basis. A mass-concentration ratio and a molar ratio may differ across molecules of different molecular weights. Record any upstream conversions. Logs in the model are natural logs. The fitted between-donor standard deviations are descriptive ML estimates. The model intervals use marginal observed information and a t critical value with donors minus one degrees of freedom. All endpoints have pointwise intervals with no adjustment for multiple comparisons.

A donor-by-drug lack-of-fit check compares local residual patterns under common and donor-specific drug contrasts at the fitted curves. A flagged or unavailable screen withholds the model contrasts. Its approximate F tail is a diagnostic only. Weaker opposing midpoint effects escaped detection in 3 of 30 registered stress experiments. Read the empirical paired differences alongside the model.

Four donors is a minimum fit-design check. Interval coverage has been assessed in the registered 12-donor simulation designs. In very small studies, interpret uncertainty and descriptive donor SDs with that evidence boundary in view.
