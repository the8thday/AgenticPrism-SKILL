# Changelog

## 0.17.0 — paired donor curves and editable GraphPad projects

Added the `donor_curve` analysis and specialist for paired continuous endpoints, donor-specific curve displays, candidate/reference EC50 and high-dose contrasts, and a directly observed within-donor contrast at a prespecified concentration. [Validation scope](validation/RELEASE_0.17.0.md).

Added `export-prism` for verified donor-curve runs and selected numeric CSV columns, plus `verify-prism-export` to check saved projects against their sources. Standalone and template-based PZFX are file-tested. Native saving invokes a licensed GraphPad Prism desktop installation and awaits a live desktop acceptance run. [Export evidence](validation/PRISM_EXPORT_2026-11-30.md)

## 0.16.1 — survival and nonlinear tumor growth

Opt-in RMST, AFT, stratified Cox and nonlinear tumor-growth models, with a standalone operational agonist curve. [Release evidence](validation/RELEASE_0.16.1.md).

## 0.16.0 — receptor pharmacology

Schild/Gaddum, Black–Leff transduction and pathway bias, and Motulsky–Mahan competition association with explicit assay declarations. See the [release evidence](validation/RELEASE_0.16.0.md).

## Installer: synchronized folders (2026-11-10)

No runtime package or numerical change; still 0.15.4. A real install by the ChatGPT desktop app cloned into
`~/Documents/Codex`, which iCloud Documents synchronized; about 1,600 files in `.venv` and `.git` then
carried the macOS hidden flag, Python 3.13 skipped the hidden `.pth` files and `agentic-prism` failed with
`No module named 'agentic_prism'`. Who set the flag was not established; iCloud is the likely source.
`install.py` now warns when the clone is inside iCloud Drive (including synchronized Desktop/Documents),
OneDrive, Dropbox or Google Drive, and clears the hidden flag on `.venv` `.pth` files on every run. The
READMEs, the agent install notes and the shared runtime reference say to avoid synchronized folders and how
to recover. Checked with two new installer tests and by reproducing the failure on a copied `.venv`.

## Documentation sync (2026-11-10)

No code or numerical change; still 0.15.4. READMEs, install and development notes, the registry entry
for Prism extraction and package metadata now describe the current state: 45 Skills, R for KR, NCA and
population PK, PK as runtime types, coverage and evidence tables through 0.15.4, and limits that later
releases had removed. Prism extraction is labelled experimental. Tagged versions lose "in development". The pointer for AI agents moved to the top of both READMEs, and the clone size in the agent install notes was corrected.

## 0.15.4 — two-way ANOVA evidence gates

- No estimator change. `factorial_anova` results and facts gain `validation_evidence_0154` and its `must_mention` lines; every other artifact is byte-identical to 0.15.3.
- Evidence: NIST/SEMATECH e-Handbook 3.2.3.2 printed ANOVA reproduced (29/29); R car/emmeans/mvtnorm oracle 337/337 (attempt 1 with four Dunnett p misses from emmeans' default precision and attempt 2 without the withholding check kept); registered calibration of the runtime 44/44 with heteroscedastic, heavy-tail and gate-power rows disclosed; live-agent scenarios 6/6. The 0.11.1 calibration (statsmodels, not the runtime) and its interaction miss stay recorded. See `validation/RELEASE_0.15.4.md`.

## 0.15.3 (in development) — quantal dose response and ordinal scores

- New `quantal_dose_response` (`quantal-dose-response` Skill): probit/logit/cloglog ML for responder counts, natural response none/Abbott/estimated, Finney heterogeneity policy, EDp with Fieller limits (withheld when unbounded, extrapolated or separated), parallel-line relative potency.
- New `ordinal_regression` (`ordinal-scores` Skill): cumulative-logit proportional odds for one score per subject, profile intervals, group LR test, proportional-odds check.
- Evidence: Finney (1952) rotenone example reproduced; 85/85 R oracle checks (glm, MASS, ordinal::clm); registered calibration 9/10 with the ordinal OR-3 profile-coverage miss (0.924) and its post-hoc clm agreement kept; first calibration attempt (crashes under separation) kept; live-agent scenarios 6/6. Legacy: 282 configurations byte-identical. See `validation/RELEASE_0.15.3.md`.

## 0.15.2 (in development) — first-in-human dose calculations

- New design-only `fih_dose` analysis type and `first-in-human-dose` Skill: NOAEL to HED/MRSD (FDA 2005 body-surface-area divisors, body-weight exponent, or mg/kg, required for proteins > 100 kDa), MABEL from receptor occupancy or effect concentrations with molar conversion, allometric human two-compartment projection for candidate doses, and sensitivity tables. Never a recommended or approved dose.
- Evidence: Nair & Jacob 2016 NOAEL-HED examples reproduced; base-R/deSolve oracle 29/29; MABEL and allometry worked-example gates unmet; calibration not applicable; live-agent scenarios 6/6. Legacy: 280 configurations byte-identical. See `validation/RELEASE_0.15.2.md`.

## 0.15.1 (in development) — population PK and TMDD with nlmixr2

- New `population_pk` analysis type; the `population-pk` Skill is upgraded from R guidance to the runtime. R nlmixr2 (FOCEi) fits one population across dose levels with two-compartment linear, Michaelis-Menten or quasi-steady-state TMDD models (IV bolus, IV infusion, SC with fixed F) through a fixed bridge with 67 exact pins (`install.py --with-r-pop`). Gates withhold parameters for failed covariance, |correlation| > 0.95, saturation outside the observed range, natural-scale RSE > 100% (jointly for nonlinear parameters) and individual estimates above 30% shrinkage; comparison models are descriptive.
- Evidence: SciPy IPRED recheck missed its prespecified 1e-3 tolerance (max 1.7e-3; equations confirmed by rxode2 at tight tolerance, kept); Bolus_2CPTMM published truth inside the CI for 4 of 5 parameters (printed-estimate gate unmet); registered calibration rerun 9/9 after a first run crashed on unidentified parameters (kept); QSS target parameters reportable in 17% of simulated studies; live-agent scenarios 6/6. Legacy: 277 configurations byte-identical. See `validation/RELEASE_0.15.1.md`.

## 0.15.0 (in development) — PK NCA with PKNCA

- New `pk_nca` analysis type; the `pk-nca` Skill is upgraded from R guidance to the runtime. R PKNCA 0.12.1 computes single-dose NCA for IV bolus (back-extrapolated C0, two PKNCA passes so AUC and CL include it), IV infusion and extravascular dosing through a fixed R bridge with exact pins (`install.py --with-r-pk`, doctor `optional_r_pk`), separate from the unchanged MMRM bridge. Declared BLQ, AUC method, terminal rule and reportability; subject-level summaries; optional Smith power-model dose proportionality.
- Evidence: WinNonlin values printed by Kim et al. 2018 (Theoph subject 8) reproduced to the printed digits; independent formula recheck of 1,034 values within 7e-15; registered calibration 6/6 (the power model rarely concludes proportionality in small studies, disclosed); live-agent scenarios 6/6 (first attempt rate-limited, kept). Legacy: 273 configurations byte-identical. See `validation/RELEASE_0.15.0.md`.
- Population-PK template fixed for nlmixr2 7.x (`nlmixr2est::nlmixr2`) and executed. Roadmap 0.15-0.16 added.

## Experimental — Prism extraction review fixes (2026-10-23)

- Native cell-flag tokens outside the publicly observed set (plus `EXCLUDED`) now raise `unrecognized_cell_attribute` and leave otherwise unmarked cells unknown instead of "not marked". Explicit `EXCLUDED` is unchanged. Row ranges accept ASCII digits only.
- Non-string `formatVersion`, sheet/table uids and result `dataSheet` links become issues instead of aborting the import. `verify-prism` rejects files the manifest does not record. The validation script uses explicit checks that survive `python -O`.
- Public demo extraction unchanged apart from the parser hash; schema stays `prism-extraction/2`; no statistical change. See [evidence](validation/PRISM_REVIEW_FIXES_2026-10-23.md).

## Experimental — native Prism compatibility follow-up (2026-10-20)

- Add scoped `1-2-0` storage-role recognition and correctly separate implicit X series from physical CSV columns. The profile does not claim every table format supported by that Prism version.
- Expose native EXCLUDED bits per row without removing values. Invalid or ambiguous default/range combinations remain unknown; stored exclusion is separate from analysis dataset selection. New independent synthetic tests contain no private file content.
- Extraction schema advances to `prism-extraction/2`; existing /1 manifests remain verifiable. Runtime stays 0.14.4 and statistical methods are unchanged. See [evidence](validation/PRISM_NATIVE_SEMANTICS_2026-10-20.md).

## Experimental — Prism file extraction (2026-10-19)

- Add local `inspect-prism`, `import-prism`, `verify-prism` and an `import-prism` Skill for `.prism`/`.pzfx` stored data. Preserve raw strings, metadata, excluded values and original bytes; describe storage versus display formats without conversion or fitting.
- Separate input tables, saved results and unlinked CSVs. Preserve opaque binary/template payloads in the source snapshot; unknown native versions receive unverified roles. No statistical changes or version bump. See [scope and checks](validation/PRISM_IMPORT_2026-10-19.md).

## 0.14.4 (in development) — exploratory PCA and clustering

- New `pca` and `clustering` analysis types and `exploratory-multivariate` Skill: declared variables, log10 and scaling, parallel-analysis retention, k-means (Hartigan transfers) or hierarchical clustering, gap-statistic k (k = 1 allowed), bootstrap Jaccard stability, silhouettes; batch/group annotations shown descriptively; no p-values. ISLR's printed USArrests PCA reproduced; base-R/cluster oracle 6/6 (first attempt failed on k-means optima, kept); registered calibration 5/5 after a stopped first run (kept); the gap statistic is conservative (descriptive rows). Clustering published-example gate unmet. Live-agent scenarios 6/6. Legacy check: 267 configurations, 1,850 artifacts byte-identical against 0.14.3. See `validation/RELEASE_0.14.4.md`.

## 0.14.3 (in development) — RO EC50 interval and Morrison tight binding

- `receptor-occupancy` opt-in `exposure_response.interval: cluster_robust_t`: CR2 cluster-robust EC50 interval with Satterthwaite df (subject as cluster). R clubSandwich oracle 5/5; registered calibration 3/3 (0.953/0.963/0.961 among reportable fits, against 0.878/0.888 for the 0.14.2 bootstrap on the same draws), after a disclosed pilot. Default unchanged. See `validation/RELEASE_0.14.3.md`.
- `enzyme-inhibition` opt-in `tight_binding` (Morrison): single-substrate inhibitor titrations with fixed or estimated active enzyme, Ki from the declared mechanism and Km. Base-R exact-profile oracle 13/13 (first `confint` comparison failed, kept); registered calibration 7/8 (Ki calibrated; active-enzyme coverage 0.822 retained, post hoc from open lower limits). Published-example gates unmet.
- Rapid-equilibrium enzyme outputs no longer say Morrison is not implemented (text only). Live-agent scenarios 6/6. Legacy check: 257 configurations, 1,790 artifacts byte-identical against 0.14.2.

## 0.14.2 (in development) — enzyme inhibition and receptor occupancy

- New `enzyme_inhibition` and `enzyme-inhibition` Skill: declared competitive/noncompetitive/uncompetitive/mixed global fits of initial rates, profile-F intervals, descriptive model comparison, tight-binding and range gates. GraphPad's published competitive example: Km matches, Ki and Vmax one unit off in the last printed digit (printed fit slightly short of the least-squares minimum); base-R nls oracle 14/14; registered calibration 9/10 (summary Ki coverage miss from withholding retained, with a post-hoc breakdown). See `validation/RELEASE_0.14.2.md`.
- New `receptor_occupancy` and `receptor-occupancy` Skill: flow-cytometry RO by free/baseline, free/total or bound/saturation with declared background and no clipping; subject-level summaries; optional exposure-occupancy EC50. Base-R oracle 5/5; registered calibration 3/5 — group-mean RO calibrated, EC50 cluster-bootstrap interval too narrow with 6–8 subjects (misses retained and stated in every run). Published-example gate unmet.
- Live-agent misuse scenarios 6/6. Legacy check: 247 configurations, 1,750 artifacts byte-identical against 0.14.1.

## 0.14.1 (in development) — closing the 0.14.0 follow-ups

- `censored-data` paired designs: Helsel's censored paired difference (NADA2 `cen_paired`; log or original scale) and censored sign test (NADA2 `cen_signtest`, Fong correction shown). NADA2 reference code and R survival 10/10, including NADA2's atrazine data. First registered calibration (Wald z, as NADA2) passed 2/7 bounded metrics (5 misses, kept); the new small-sample t default passed a second registered calibration 7/7. Published-example gate unmet. See `validation/RELEASE_0.14.1.md`.
- `panel-comparison` censored outcomes (opt-in `censoring` block): outcomes with values beyond quantification limits use censored lognormal ML with a small-sample t correction (independent or paired); others keep the t test. R survival oracle 24/24; registered calibration 9/9 (FWER, FDR, coverage). Published-example gate unmet.
- `growth-rate-inhibition` opt-in `fit.grmax_definition: fitted_minimum_top_two`: GRmax from the selected fit at the two highest doses; registered calibration 3/3 with mean bias near zero (authors' observed definition −0.007 to −0.037 on the same draws); runs high with under one control doubling (disclosed). Default unchanged.
- Live-agent misuse scenarios for the three additions: 6/6 (one weaker than designed). Legacy check: 235 configurations, 1,689 artifacts byte-identical against 0.14.0.

## 0.14.0 — discovery batch

- New `censored_comparison` and `censored-data` Skill: group comparisons with values below/above quantification limits kept as censored (censored lognormal ML with geometric-mean ratios, or Peto-Peto rank test); no substitution. R survival oracle 6/6; registered calibration 10/10 with a retained convergence-check defect (fixed, post-hoc rerun 10/10); published-example gate unmet; live-agent scenarios 6/6. See `validation/RELEASE_0.14.0.md`.
- New `potency_ranking` and `potency-ranking` Skill: many candidates against a same-experiment benchmark with Holm p values, Bonferroni simultaneous intervals, prespecified fold tiers and withholding of candidates with non-estimable runs. Base-R oracle 4/4; registered calibration 11/11 with low-power rows disclosed; published-example gate unmet; live-agent scenarios 6/6.
- New `growth_rate_inhibition` and `growth-rate-inhibition` Skill: GR values and GR50/GEC50/GRinf/GRmax/GR_AOC following Hafner et al. (2016) and the authors' reference code; GR50 never extrapolated. The authors' published toy example reproduced (112 curves); registered calibration 6/7 (GRmax coverage miss retained); live-agent scenarios 6/6 (a stricter control-growth gate added after a finding).
- New `panel_comparison` and `panel-comparison` Skill: two groups across a declared panel of outcomes, every measured outcome in a declared family, Holm or Benjamini-Hochberg within families. Base-R oracle 3/3; BH 1995 example reproduced; registered calibration 9/9; live-agent scenarios 6/6.

## 0.13.6 (in development)

- New `roc_analysis` and `diagnostic-accuracy` Skill: empirical AUC in a declared direction against a declared reference standard, DeLong logit interval, Mann-Whitney test, paired DeLong comparison, Clopper-Pearson sensitivity/specificity at declared cut-offs and an exploratory (never reportable) Youden cut-off.
- New `rater_agreement` and `rater-agreement` Skill: Cohen's kappa (unweighted, linear/quadratic or sourced weights; Fleiss-Cohen-Everitt intervals) and ICC in the declared McGraw-Wong form; complete balanced designs.
- Base-R oracle 19/19 and psych checks; Hanley & McNeil, Shrout & Fleiss and Cohen printed values reproduced; registered calibration 18/19 (binary-kappa coverage 0.924 retained as a miss); live-agent scenarios 6/6. See `validation/RELEASE_0.13.6.md`.
- New `outlier_screen` and `outlier-flagging` Skill: prespecified Grubbs, generalized ESD (declared maximum) and ROUT (Q) within declared groups; flags only, with results with and without flagged values side by side. NIST Grubbs/ESD examples reproduced (24/24); base-R oracle 14/14; registered false-flag calibration 5/5; masking and heavy-tail false flags disclosed; ROUT published-example gate unmet; no Prism equivalence; live-agent scenarios 6/6 (two weaker than designed).
- 0.13.3 nonlinear_fit live-agent review (5/6; failure retained) and a harness fix that keeps scenario criteria out of the agent-readable copy.

## Unreleased — R PK guidance prototypes (2026-10-13)

- Split R-first PK guidance into `pk-nca` (PKNCA) and `population-pk`
  (nlmixr2/rxode2), with data/model contracts, diagnostic/reporting guidance,
  primary-source references and educational R templates.
- Supersede the old Python-first PK plan for this scope. No new numerical
  implementation, Python CLI analysis type, automatic facts/report generator
  or runtime release; version remains 0.13.5. PD/TMDD remain deferred.
- Syntax/preflight checks only; package-backed fits and the five evidence gates
  remain unmet. See `validation/PK_R_SKILLS_PROTOTYPE_2026-10-13.md`.

## 0.13.5

- New `generalized_regression` and `multivariable-regression` Skill: independent-unit Gaussian OLS/HC3, binomial logit, Poisson log with offset/exposure, and explicit Pearson quasi-Poisson. Declared factor references, pairwise interactions, conditional Wald tests and supported mean predictions.
- Strict input/missingness contracts; rank, separation/recession, convergence, variance/dispersion, influence and prediction-support diagnostics. Withheld estimates remain audit-only; facts are extracted before manifests and rendering never refits.
- Base-R independent design/fit comparisons, Star98 printed-number reproduction, and preregistered calibration (15/15 bounded rows; 12,000 draws). Retain the heteroscedastic-classical gate escape and quasi-Poisson negative-binomial stress limitations. Published worked examples are unmet for Gaussian/HC3 and Poisson/quasi. See `validation/RELEASE_0.13.5.md`.

### Optional analysis consultation (2026-10-11)

- New `analysis-consultation` Skill for optional Socratic discussion of goals, provenance, design, data features and method suitability, with a concise analysis brief and specialist handoff.
- Router and direct specialist invocations offer “discuss first” or “analyze directly” once per task, honor explicit choices and preserve them across handoffs. Both paths retain data assessment and required scientific inputs; no repeated approval or mandatory interview in direct mode.
- Conversation-only change; numerical runtime remains 0.13.4. No new estimator, CLI flag, runtime schema or statistical validation claim. See `validation/CONSULTATION_2026-10-11.md`.

## 0.13.4

- 4PL reliability: approximate pure-error lack-of-fit F where replicated/unweighted data permit it, plus a calibrated residual-sign diagnostic. A failed check withholds C50, ECx/ICx, summaries and downstream relative potency; optimizer estimates and original C50 intervals are unchanged. The public Compound-A fixture is intentionally now withheld. ELISA's shared fitter remains isolated from these new gates.
- Optional relative ECx/ICx, including EC10/20/80/90 and IC90, with endpoint-specific profile-F intervals and independent-experiment summaries. Symmetric 4PL only, pointwise intervals, no supported extrapolated endpoint.
- Paired time-curve AUC with unit-ID matching, shared interval, explicit complete-pair policy, within-pair t inference, Holm p values and Bonferroni family intervals. Independent AUC outputs remain unchanged.
- `location_test` in group-comparison: ordinary one-sample t, one-sample log ratio, paired log ratio and independent Welch log-ratio tests. Positive inputs and sourced null required; no pseudocounts or fabricated controls.
- Base-R numerical comparisons, preregistered calibration (36/37 bounded rows passed), extraction-only interpretation facts and immutable re-render checks. Retain initial R failures, audit-only hook discrepancies, the one-sample log-ratio coverage miss and narrow-dose C80 stress result. See `validation/RELEASE_0.13.4.md` for all five evidence gates.

## 0.13.3

- New `nonlinear-models` Skill (`nonlinear_fit`): one/two-phase decay, association, exponential and logistic growth, Michaelis–Menten, with profile-F intervals, derived half-lives and doubling times, runs test and design-support gates.
- R-package audit: evidence that relied on drc (2016), pwr (2020) and investr (2022) re-checked with base R only; the nonlinear library uses base R only.

## 0.13.2

- New `nested_comparison` (group-comparison): technical replicates within independent units, random-intercept REML with Satterthwaite t/F, unit-means analysis, ICC and design effect.
- New `ancova` (group-comparison): pre-treatment covariates, common-slope adjusted means and contrasts, slope-homogeneity gate.
- New `curve-auc` Skill (`curve_auc`): per-unit linear-trapezoid AUC on a declared interval and baseline, early-end policy, Welch comparisons.
- New `standard-curve` Skill (`standard_curve`): linear/quadratic curves with recovery and lack-of-fit acceptance and inversion intervals.
- New `qpcr` Skill (`qpcr_relative`): efficiency-corrected ΔΔCq with geometric-mean references and biological-replicate statistics.
- Evidence: R benchmarks and 17/17 registered calibration rows passed; earlier scientific outputs byte-identical to 0.13.1. Live-agent misuse review: 10/10 passed; harness now writes traces outside agent workspaces.

## 0.13.1

- HTS: opt-in `hit_reference=layout_simulation`, a layout-conditional simulated null for well-level hit p-values. Registered global-null false-hit rate 0.037–0.044 (default predictive t: 0.093–0.098) at a power cost; default unchanged.
- Method validation: `incurred_sample_reanalysis` (declared limit, pass fraction and unquantified-pair policy; exact pass-fraction and mean-shift supplements; M10 extent diagnostic) and `carry_over` (raw blank-after-ULOQ response as a percent of LLOQ response).
- Dose response: opt-in `relative_five_parameter_logistic` and `bell_shaped` models with a required `model_rationale`, profile-F intervals on EC50 (both phases for bell), a middle-plateau-reached gate and phase-labelled summaries. No relative potency for these models.
- ELISA 5PL: steep (h = 4) multistart starts added to `calibration.fit_5pl` after a targeted scan found missed optima on steep standards. Fixture outputs move within 5.0e-7 relative; the interval calibration rerun is identical to 0.7.0. The registered drc check met 31/41 (all misses lie beyond the declared Hill/asymmetry bounds and were withheld). `validate_elisa_interval_coverage.py` gained `--output`.
- New `sample-size` specialist (`analysis_type=sample_size`): sourced-assumption power and n for two-sample/paired t, one-way ANOVA, two proportions, Schoenfeld log-rank and TOST of two means, with a saved power curve and sensitivity grid; extension workflow accepts design-only configs.
- Time-to-event: `analysis_type=competing_risks` with Aalen–Johansen cumulative incidence, Gray's test and Fine–Gray regression ported from cmprsk, plus cause-specific Cox hazard ratios.
- New `thermal-stability` specialist (`analysis_type=thermal_unfolding`): apparent Tm from nanoDSF/DSF/CD with declared transitions, a k vs k−1 structure test, profile-F intervals, derivative inflections and delta-Tm; two registered calibrations with retained misses.
- Evidence: drc LL.5 and base-R nls benchmarks (failed initial run retained), three prespecified calibrations, `evidence_0131.py`; the poor coverage of overlapping bell fits that pass every gate is disclosed in facts. 4PL, default HTS and earlier method-validation outputs are byte-identical to 0.13.0.
- Live-agent misuse review: 10/10 scenarios passed (fresh inputs, criteria fixed before the run); README gains a section on this testing.

Report changes made after 0.13.0 and first released here:

- Reports only; no scientific artifact or numerical method changes. A shared figure style (`plot_style.py`) upgrades `prism_like` to a publication style: detached axes, bold labels, Okabe–Ito palette, filled symbols and open residual markers. Every renderer now honours the selected style, and axis ranges stay identical across styles.
- A shared HTML shell (`report_shell.py`) gives all report pages one layout, tables with display rounding to 4 significant figures (downloads keep full precision), and figures shown at a fixed multiple of their physical size. Figures in extension, ADA, CMC and method-validation reports are now embedded, so every page works as a single file.
- `render --annotate-significance` (group plots, off by default) transcribes saved adjusted p values as brackets and stars; `render_manifest.json` records whether it was used.
- Committed `runs/` are not re-rendered.

## 0.13.0

- Named Bliss, Loewe, HSA and ZIP combination references with independent-matrix uncertainty; declared HTS plate QC, median-polish B scores and exploratory FDR hits. Dose-response and ELISA facts complete the oldest-six retrofit.
- Preserve prior scientific artifacts; report calibration misses. Reviewer live-agent run: 4/4 passed.


## 0.12.1

- Directed epitope binning with declared controls and thresholds, asymmetric-pair diagnostics, conditional bootstrap clustering stability and reciprocal-block communities.
- Preserve prior scientific artifacts; report calibration misses. Reviewer live-agent run: 2/3 passed (by-eye bin merge failed in 2 of 3 attempts).


## 0.12.0

- Opt-in surface kinetic mechanisms, solve_ivp primitive and reliability gates.
- Verified T200/Carterra XY import layouts with explicit times/concentrations.
- Dissociation-only apparent koff screening; reportable scalar KD iso-affinity plot.
- Saved-result interpretation facts for all kinetics runs. Default outputs preserved.
- Calibration and independent numerical evidence recorded with misses; reviewer live-agent run 5/5 passed.
- Advanced-model bootstrap intervals are not calibrated at the default 200 replicates (registered run used 50: 87–92% coverage; fast transport reportable fits 69–77%). A default-setting calibration is deferred.

## 0.11.1

- Add independent factorial, categorical, correlation/regression and method-comparison analyses with explicit design gates.
- Add saved-result interpretation facts to two/multi-group runs.
- Preserve legacy science; record all calibration failures. Reviewer live-agent run 6/6 passed.


Release notes for AgenticPrism, newest first. What was actually checked for each release is in
[validation/README.md](validation/README.md) and the linked release records. Entries up to 0.9.2 were
moved here unchanged from the README when it was restructured in 0.9.3.

## 0.11.0 — equilibrium affinity depth

- Exact cancellation-free depletion, fitted-Pt profiles, shared-KD SET n-curves,
  three-state competition Ki, and optional eligible-window SPR/BLI steady state.
- Separate cell-binding Skill and analysis_type: apparent KD with joint controls,
  explicit background, receptor depletion and assay/independence gates.
- Saved-result facts for all equilibrium runs; legacy scientific bytes preserved.
- 14,000 preregistered simulations retain five failed criteria. Named published
  worked-example gates remain unmet; no four-state, native KinExA or Prism claim.
- Review fixes before release: SET requires declared valency and readout (bivalent
  IgG detected as molecules with any free site is refused); cell controls declare
  a shared or separate baseline (antigen-negative cells must be separate);
  steady state requires shared kinetic Rmax; a non-blocking design warning when
  the titrant never reaches twice Pt. Registered calibration results unchanged;
  a post-hoc supplement explains the known-Pt Pt/KD=100 miss.
  Details and observed checks: [release record](validation/RELEASE_0.11.0.md).

## 0.10.1 — comparability, tolerance intervals and process capability

- New [comparability](skills/comparability/SKILL.md) Skill: one quality attribute, lot as the unit; TOST
  equivalence of lot means against an absolute or reference-SD-multiple margin, quality range with a
  declared k, or descriptive. Tier, method, margin and k are user declarations with a source.
- New [specifications](skills/specifications/SKILL.md) Skill: exact (Odeh) and Howe two-sided and exact
  one-sided normal tolerance intervals, order-statistic intervals with the minimum n when too few lots,
  Pp/Ppk and within-subgroup Cp/Cpk with confidence intervals.
- Evidence: 115 fields agree with R `tolerance` and `t.test` (max relative 3.3e-9); six NIST/SEMATECH
  printed values reproduced; 13 of 15 calibration rows pass, the two n = 10 capability rows miss by
  Monte Carlo error. See [validation/RELEASE_0.10.1.md](validation/RELEASE_0.10.1.md).

## 0.10.0 — scoped CMC stability and potency across runs

- New `stability` Skill: Q1E ordered batch poolability, linear mean bounds,
  minimum supported shelf life and sourced, restricted extrapolation.
- New `potency-assay` Skill: replicated log-RP random-run REML, MLS/MOVER
  intermediate precision, relative bias, linearity equivalence and tested range.
  Existing dose-response/equivalence outputs are reused; failing runs retained.
- 318 benchmark fields pass (308 R, 10 printed-example fields); maximum R
  relative difference 6.90e-7. Calibration: 18/22 pass, four stability coverage
  misses disclosed in Skills and interpretation facts. No matching published
  potency example; printed stability shelf life not reproduced.
- Comparability, tolerance/capability, Arrhenius and oldest-module facts are
  not started. See [release evidence](validation/RELEASE_0.10.0.md).

## 0.9.3 — method validation, ADA sensitivity and drug tolerance

- New [method-validation](skills/method-validation/SKILL.md) Skill for ICH M10-style ligand-binding
  experiments from back-calculated concentrations: accuracy and precision with total error, dilution
  linearity and hook effect, parallelism with a per-sample trend check, selectivity, specificity and
  stability. Acceptance criteria are always declared by the user with their source. Supplements: bias
  interval, MLS interval for between-run CV, Mee (1984) beta-expectation interval (accuracy profile).
- ADA: `ada_sensitivity` (per-run crossing of the cut point and a prediction limit for a future run) and
  `ada_drug_tolerance`; a two-way (subject x run) bootstrap nonparametric lower bound that uses every
  panel cell (mean FPR about 9% for a 5% target, versus about 28.6% for the six-pair bound).
- Precision: MLS is the default interval for intermediate precision.
- Evidence: 188 fields agree with an independent R oracle (max relative 3.4e-12); 17 of 18 calibration
  rows pass, the sensitivity limit with 3-fold dilution spacing misses (92.1% vs 92.2%); five
  live-agent scenarios pass. See [validation/RELEASE_0.9.3.md](validation/RELEASE_0.9.3.md).

## 0.9.2: precision intervals and ADA lower bounds

Optional MLS intervals use exact orthogonal mean squares; unbalanced designs
use correlated quadratic-form MOVER with REML moment estimates. Five total-
variance calibration designs and two fitted-model bootstrap checks pass the
prespecified bound. The nested-crossed lot upper bound still misses (92.8%,
MCSE 0.8174 percentage points); it is disclosed in facts. Satterthwaite stays
available and remains the legacy default; new interval options require a gate.

ADA lower bounds target FPR **at least** the declared rate with confidence,
not an upper FPR limit. Parametric bounds use crossed components/effective df;
nonparametric bounds use prespecified independent subject/run pairs. All 12
Gaussian calibration rows pass; six-pair nonparametric titer bounds are very
conservative (mean FPR about 14% for a 0.1% target). These are scoped statistical
procedures, not full assay validation. Sensitivity, drug tolerance, dynamic
cut points and full method validation remain unimplemented.

See [0.9.2 evidence](validation/RELEASE_0.9.2.md), including every MCSE,
matched R/published examples and live-agent status. No new runtime R dependency.

## 0.9.1: ADA recalibration and precision components

ADA point calculations are unchanged. Exact conditional-FPR calibration
supersedes the noisy 0.9.0 floating/IQR screening failure labels. Reviewer
numbers are reproduced; titer remains a miss under the new prespecified criterion.
[variance-components](skills/variance-components/SKILL.md) adds Python REML
for nested/crossed random intercepts, unbalanced data and fixed adjustments,
with SD/CV and Satterthwaite intervals. Three-lot total-precision intervals
undercover in calibration; zero-variance component inference is unreliable.
The reviewer subsequently ran V1/V2/A5 and recorded three passes in commit 237de01.
See [0.9.1 evidence](validation/RELEASE_0.9.1.md) and saved interpretation facts.
No new runtime R dependency. Full method validation, ADA sensitivity/drug
tolerance and dynamic deployment remain unimplemented; 0.9.2 adds lower cut-point bounds.

## Additions in 0.8.2

Group comparison adds Mann–Whitney and signed-rank location estimates/intervals,
Kruskal–Wallis with Dunn (Holm/Bonferroni), and complete-block Friedman.
Exact small-sample inference is limited to untied data; ties use explicit normal
approximations. See the [rank-test contract](skills/group-comparison/references/nonparametric.md).
Repeated measures adds [MMRM](skills/repeated-measures/references/mmrm.md) with
common unstructured or ordered-visit AR(1) covariance: Python REML/Satterthwaite,
and optional R `mmrm` Kenward–Roger. New methods save interpretation facts.
Runtime discovery now checks the collection's `.venv` before PATH.
In the tested design (12 units per arm, three visits, 15% MCAR), US/KR
interaction rejection was 7.1% and simultaneous coverage 93.3%, missing the
prespecified bounds. R agreement does not establish calibrated small-sample inference.
Validation scope, bootstrap B=999 calibration and limitations are in the
[0.8.2 release record](validation/RELEASE_0.8.2.md).

Only Kenward–Roger requires R. After installing R, opt in with
`python3 install.py --with-r`; pinned packages live in `.r-lib/`. `doctor`
reports their availability/versions. Outside a collection, set
`AGENTIC_PRISM_R_LIB` to that library. Missing R refuses KR; Python methods work.

## Interpretation facts in 0.8.1

Repeated-measures, time-to-event and tumor-growth runs now save a hashed
`interpretation_facts.json`: estimands, model, primary results and intervals,
reportability, reasons for withholding, diagnostics and material limitations,
with pointers to the saved numerical results. The Skills use it as the basis
for interpretation; the HTML report includes an offline download.
This release adds no statistical method or new configuration option. Other
specialists and historical runs retain their existing output contracts.
See the [artifact contract](skills/agentic-prism/references/interpretation-facts.md)
and [0.8.1 evidence](validation/RELEASE_0.8.1.md).

## Additions in 0.8.0

One-factor repeated-measures ANOVA always applies Greenhouse–Geisser correction.
A separate Gaussian random-intercept REML workflow supports partial missing
measurements with an explicit MAR rationale and predeclared simultaneous contrast
families, with Satterthwaite small-sample t/F (numerically equal to R lmerTest),
centered parametric bootstrap, or explicitly selected asymptotic Wald inference.
Treatment arm × scheduled time point designs (each unit in one arm) are supported
by split-plot ANOVA with GG correction (equal to afex/car) for complete data and a
two-way random-intercept model with Satterthwaite type III tests (equal to
lmerTest; contrasts equal to emmeans) when measurements are missing. The
0.8.0 random-intercept contract has no KR, random-slope or AR(1) option; the 0.8.2 MMRM contract adds US/AR(1) and optional KR. Continuous-time
tumor growth with random slopes is the tumor-growth Skill below. Checks against R on
public datasets (nlme::Orthodont, nlme::BodyWeight, ChickWeight) and null
calibration simulations are in [0.8.0 evidence](validation/RELEASE_0.8.0.md).
A new time-to-event Skill covers Kaplan–Meier, log-rank (including an exact
permutation option for small animal arms) and Cox models; every statistic was
compared with R `survival` on its public `lung` and `veteran` data. A tumor-growth
Skill fits arm-specific growth rates with animal random intercepts and slopes
(equal to lmerTest) and reports observed TGI%/T/C% with Fieller limits.

```sh
.venv/bin/agentic-prism analyze --config fixtures/repeated_synthetic/config_rm.json --output runs/my-rm
.venv/bin/agentic-prism analyze --config fixtures/repeated_synthetic/config_mixed.json --output runs/my-mixed
.venv/bin/agentic-prism analyze --config fixtures/repeated_two_way_synthetic/config_two_way_mixed.json --output runs/my-arm-by-day
.venv/bin/agentic-prism analyze --config fixtures/survival_synthetic/config.json --output runs/my-survival
.venv/bin/agentic-prism analyze --config fixtures/tumor_growth_synthetic/config.json --output runs/my-tumor-growth
```

## Additions in 0.7.0

- One-way multi-group comparison with predeclared contrast families, checked
  against first-principles formulas and SciPy, with family-wise error and
  simultaneous-coverage simulations.
- Plate-reader grid + plate-map import (`import-plate`), copying cells exactly
  and hashing every source file.
- ELISA: predeclared 5PL, delta-method unknown intervals, within-plate dilution
  linearity with a hook/matrix pattern flag.
- Relative potency: equivalence-margin parallelism and RP acceptance limits.
- Kinetics: single-cycle (sequential injection) 1:1 model and explicit double
  referencing, including blank-cycle columns from the Octet importer.
- Recorded live-agent scenario sessions (see
  [agent scenarios](validation/agent-scenarios/README.md)).

Observed numbers, simulation results (including the scenarios that missed a
prespecified bound) and evidence limits are in
[validation/RELEASE_0.7.0.md](validation/RELEASE_0.7.0.md). No git remote is
configured, so the three-platform CI workflow has not actually run.

## Reliability additions in 0.6.0

Kinetic reliability blockers now withhold reportable intervals and retain audit
estimates separately; deterministic dissociation-window checks are saved. ELISA
supports independently prepared low/mid/high controls that never enter the fit,
with per-plate recovery/CV gates and descriptive cross-plate summaries. Legacy
LLOQ/ULOQ keys are plate screening bounds, not validated assay limits.

The [reference library](validation/reference-library/README.md) reruns current
code against pinned public data. [Misuse scenarios](validation/agent-scenarios/README.md),
backend rejection tests, wheel installation checks and a three-platform CI
workflow cover different layers of reliability. See the
[release evidence and remaining gaps](validation/RELIABILITY_0.6.0.md).
A workflow definition is not evidence of an executed cross-platform or live-agent test.
