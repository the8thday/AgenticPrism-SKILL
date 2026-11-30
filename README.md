<img src="assets/logo.png" align="right" height="139" alt="AgenticPrism hex logo" />

# AgenticPrism — modular scientific analysis skills

**English** | [简体中文](README.zh-CN.md) | [Changelog](CHANGELOG.md)

> **AI agents:** to install this collection for a user, follow
> [INSTALL_FOR_AGENTS.md](INSTALL_FOR_AGENTS.md). Clone the whole repository. Do not
> install individual Skill folders: a Skill separated from the repository cannot find its runtime.

Agent Skills for the statistical analyses of antibody and biologics research
and development, from binding characterization to in vivo efficacy,
pharmacokinetics, bioanalytical validation, immunogenicity and CMC quality
(stability, potency, comparability, specifications). An AI agent reads a Skill,
checks that the analysis fits the experiment, writes an explicit JSON config and
runs one versioned Python package (PK estimation is delegated to pinned R
packages). Every run saves its inputs, configuration,
hashes, results, diagnostics and an offline HTML report. Every module also
writes `interpretation_facts.json`: the saved results the agent must base its
narrative on (primary estimates, what is reportable or withheld and why,
required disclosures, limitations). Earlier saved runs are not rewritten.
Each method is checked against established implementations, calibrated by
simulation, and tested with a real agent on misuse scenarios
([how](#tested-with-a-real-agent-not-only-numerically)).

## 0.17.0 — paired donor concentration–response curves

Compare a candidate with a reference measured in the same donors at one time point. The joint nonlinear mixed model estimates the candidate/reference EC50 ratio and the difference in high-dose responses. A directly observed paired contrast at a prespecified concentration has its own support checks. Reports show individual wells and conditional donor curves. [Specialist and input contract](skills/donor-curve/SKILL.md) · [Example config](fixtures/donor_curve/config.json) · [Evidence and limitations](validation/RELEASE_0.17.0.md)

## 0.16.1 — survival and tumor growth

RMST differences and ratios, Weibull/lognormal time ratios, stratified Cox, and Gompertz/exponential-linear growth with animal random effects are opt-in. A standalone Black–Leff curve also runs without a bias panel. [Examples and evidence](validation/RELEASE_0.16.1.md)

## 0.16.0 — receptor pharmacology

Schild/Gaddum pA2, Black–Leff operational transduction and paired pathway bias, and Motulsky–Mahan competitor kinetics are available through the [specialist](skills/receptor-pharmacology/SKILL.md). Numerical comparisons, observed interval coverage and open literature gates are in the [release record](validation/RELEASE_0.16.0.md).

## Export editable GraphPad projects

Export a saved donor-curve analysis as editable tables for the original technical wells, conditional fitted coordinates, observed paired differences and endpoint estimates. For other workflows, select numeric columns from a CSV to produce an XY or Column sheet.

```bash
.venv/bin/agentic-prism export-prism --run runs/donor-001 --output donor-curves.pzfx
.venv/bin/agentic-prism export-prism --run runs/donor-001 --output donor-curves.prism
```

PZFX works directly and can reuse a matching graph/layout template. Native saving calls a licensed local GraphPad Prism 10 or later on macOS or Windows. The command reads the saved data back before publishing a file. PZFX has file-level verification. The native desktop save awaits a live acceptance run. [Download the synthetic donor example (.pzfx)](fixtures/prism_export/multi-donor-curves.pzfx) · [Export instructions](skills/export-prism/SKILL.md) · [Verification record](validation/PRISM_EXPORT_2026-11-30.md)

## Read GraphPad project files (experimental)

[import-prism](skills/import-prism/SKILL.md) reads `.prism` and `.pzfx` locally,
preserving stored values and describing table/column roles. It distinguishes
input data, saved analysis results and unlinked CSVs; it does not fit, change
values or automatically select an analysis. CV display and SD storage remain
separate metadata. Original files and output hashes are retained.

```bash
.venv/bin/agentic-prism inspect-prism --input project.prism
.venv/bin/agentic-prism import-prism --input project.prism --output imports/project-001
.venv/bin/agentic-prism verify-prism --run imports/project-001
```

Tested corpus: 1 native project (format `1-4-1`) and 24 XML files. This is not
all-version compatibility or full project restoration: binary graph/layout
objects and XML Template payloads remain uninterpreted. A scoped `1-2-0`
profile now handles simple stored columns and implicit X series. Native EXCLUDED
bits are exposed per row without deleting values; ambiguous or unrecognized flags
stay unknown. The `EXCLUDED` token has no public native example yet.
[Compatibility follow-up](validation/PRISM_NATIVE_SEMANTICS_2026-10-20.md) ·
[review fixes](validation/PRISM_REVIEW_FIXES_2026-10-23.md). No new dependency or statistical method.
[Contract](skills/import-prism/references/input-and-output.md) ·
[Evidence](validation/PRISM_IMPORT_2026-10-19.md). Experimental: live-agent
scenarios and a comparison against the native Prism application have not been done.

## PK analyses run through R

[PK/NCA with PKNCA](skills/pk-nca/SKILL.md) (`pk_nca`, 0.15.0) and
[population PK with nlmixr2](skills/population-pk/SKILL.md) (`population_pk`, 0.15.1,
including Michaelis-Menten and QSS-TMDD models) are runtime analysis types. Mature R
packages do the estimation through fixed, version-pinned bridges; install them with
`python3 install.py --with-r-pk` and `--with-r-pop`. NCA covers single doses; population
PK has no covariates, PD, M3 BLQ handling or VPC. PD response models remain future work.
These runtime types replace the 2026-10-13 guidance prototype. See the
[0.15.0](validation/RELEASE_0.15.0.md) and [0.15.1](validation/RELEASE_0.15.1.md)
evidence, and the [prototype record](validation/PK_R_SKILLS_PROTOTYPE_2026-10-13.md) for history.

## Optional discussion before analysis

At the start of a new analysis, the agent offers **Discuss first** or **Analyze directly**.
An explicit preference in the prompt counts as the choice, and it is preserved across
specialist handoffs. In discussion mode, [analysis-consultation](skills/analysis-consultation/SKILL.md)
uses the data and a few focused questions to clarify the goal, experimental design,
independent units, suitable methods and limits, then produces a short analysis brief.
In direct mode, the agent uses the supplied description and proceeds with a concise
data-suitability assessment; only missing facts essential to a valid analysis need clarification.
Skipping discussion does not waive scientific applicability checks.

This is a conversational choice in the host agent (numbered options if no choice UI is
available), not a new CLI switch. It applies to direct specialist use as well as the router;
verification and re-rendering do not restart the discussion. This conversational workflow was introduced on runtime 0.13.4. [Scope and behavioral evidence](validation/CONSULTATION_2026-10-11.md).

## Our real purpose

We want people in every field, when they need a statistical analysis, to think
first of doing it with an agent. Antibody and biologics R&D is where we start;
the gates, saved configurations, hashes and interpretation facts are there to
show that agent-driven analysis can be checked, reproduced and trusted.

## Status: public beta 0.15.4

AgenticPrism is for research analysis. It has **not** been validated as a
computerized system for GLP/GMP work or regulatory submissions (for example
21 CFR Part 11), and it is not a substitute for a statistician's review of
decisions that depend on the result. Installation and results have been checked
on macOS only. No numerical comparison with GraphPad Prism has been made, so no
Prism equivalence is claimed. All validation so far uses simulated and public
data; feedback from real project data is welcome through GitHub issues.

| Maturity | Modules |
|---|---|
| Validated against reference implementations and calibrated | Equilibrium KD, 1:1 kinetics, 4PL dose response and relative potency, ELISA, two-group and multi-group comparisons, rank tests, repeated measures and MMRM, time-to-event, tumor growth, ADA cut points, variance components, method validation, stability, potency assay, comparability, specifications, routine statistics (0.11.1; two-way ANOVA evidence completed in 0.15.4) |
| Usable with stated limits | Affinity depth and cell binding (no published worked example), advanced surface kinetics (bootstrap intervals not calibrated at default settings), epitope binning (no published worked example), drug combination (Loewe/ZIP not identical to synergyfinder) |
| Exploratory | HTS hit calling with the default predictive-t reference (false-hit rate above nominal under the global null) |
| New in 0.13.1 (live-agent scenarios 10/10; no published worked examples) | HTS hits with the opt-in layout-simulation reference, 5PL and bell-shaped dose response, ISR and carry-over, sample size and power, competing risks, thermal stability |
| 0.13.2–0.13.5 everyday analyses (R reference checks and registered calibration; published worked examples mostly unmet) | Nested comparisons, ANCOVA, curve AUC including paired designs, linear/quadratic standard curves, qPCR, nonlinear model library, 4PL adequacy gates and relative ECx/ICx, one-sample and ratio tests (one log-ratio coverage miss retained), multivariable regression/GLM |
| 0.13.6–0.14.4 (reference checks and registered calibration with misses retained; published examples for some) | ROC analysis, rater agreement (binary-kappa coverage miss), prespecified outlier flagging, censored data, potency ranking, GR metrics, panels with multiplicity control, enzyme inhibition, receptor occupancy, exploratory PCA and clustering |
| 0.15.0–0.15.3 PK and early development | NCA with PKNCA (published WinNonlin example reproduced), population PK and TMDD with nlmixr2 (printed-estimate gate unmet; PK data alone rarely identify target parameters), first-in-human calculations (design-only; MABEL and allometry worked examples unmet), quantal dose response (published example reproduced), ordinal scores (one coverage miss; printed-value gate unmet) |
| Experimental | GraphPad `.prism`/`.pzfx` stored-data extraction (no live-agent scenarios or native Prism comparison yet) |

Each module's exact limits are in the
[module registry](skills/agentic-prism/references/module-registry.md) and the
linked release records; every calibration miss is kept in `validation/`.

## 0.15.4 — evidence for independent two-way ANOVA

No new method: the evidence gates for the 0.11.1 independent two-way ANOVA (`group-comparison`,
SS II/III, interaction first, Tukey/Dunnett/Sidak/Holm) are completed. The NIST/SEMATECH
e-Handbook machine × coolant ANOVA table is reproduced at printed precision; 337/337 checks agree
with R car/emmeans on balanced, unbalanced and minimal designs, including simultaneous interval
limits; a registered calibration of this runtime passed 44/44 criteria (F-test size, family-wise
error and simultaneous coverage). Unequal variances inflate the tests (false-positive rate up to
0.44 when the most variable cells are the smallest), and the interaction test often misses a real
interaction, so a non-significant interaction does not establish additivity; both are stated in
every result. Live-agent misuse scenarios 6/6. See [release evidence](validation/RELEASE_0.15.4.md).

## 0.15.3 (in development) — quantal dose response and ordinal scores

ED50/LD50 and other effective doses from responder or mortality counts (`quantal-dose-response`)
by probit, logit or cloglog maximum likelihood with Fieller limits, background (control)
response, Finney's heterogeneity scaling and parallel-line relative potency; effective doses
outside the tested range or with unbounded limits are withheld. Ordered scores such as
histopathology grades (`ordinal-scores`) by a proportional-odds model with profile intervals,
instead of t tests on mean grades. Finney's printed rotenone example is reproduced; in
calibration ED50 intervals covered 95%, while small ordinal studies showed slightly low profile
coverage (0.924) and a proportional-odds check with little power, both disclosed. Live-agent
misuse scenarios 6/6. See [release evidence](validation/RELEASE_0.15.3.md).

## 0.15.2 (in development) — first-in-human dose calculations

The numbers behind a first-in-human starting-dose rationale (`first-in-human-dose`,
`analysis_type: fih_dose`), from declared nonclinical inputs: NOAEL to human equivalent dose and
maximum recommended starting dose (FDA 2005 body-surface-area table, or mg/kg for antibodies),
MABEL from receptor occupancy or effect concentrations, and allometric projection of human
antibody PK for candidate doses, with sensitivity tables. A less sensitive species or a safety
factor below 10 is flagged for review, and no output is ever called the FIH dose. Published
NOAEL-to-HED examples are reproduced; MABEL and allometry examples are not yet. Live-agent misuse
scenarios 6/6. See [release evidence](validation/RELEASE_0.15.2.md).

## 0.15.1 (in development) — population PK and TMDD with nlmixr2

Population PK for antibodies across dose levels (`population-pk`, `analysis_type: population_pk`),
estimated by the R package nlmixr2 through a fixed, version-pinned bridge
(`python3 install.py --with-r-pop`): two-compartment linear, Michaelis-Menten (nonlinear) or
quasi-steady-state TMDD models after IV or SC dosing, with the model, random effects and fixed
parameters declared before fitting. Parameters the data cannot identify are withheld (failed
covariance, near-perfect correlation, saturation outside the observed range, very large RSE),
individual estimates are withheld under high shrinkage, and comparison models stay descriptive.
In simulated studies a spurious nonlinearity passed these checks 2% of the time, and PK data alone
identified the TMDD target parameters in only 17%. Live-agent misuse scenarios 6/6. See
[release evidence](validation/RELEASE_0.15.1.md).

## 0.15.0 (in development) — PK NCA with PKNCA

Single-dose noncompartmental PK (`pk-nca`, `analysis_type: pk_nca`) computed by the R package
PKNCA through a fixed, version-pinned bridge (`python3 install.py --with-r-pk`): Cmax, Tmax,
AUClast, half-life, AUCinf, CL or CL/F, Vz, MRT and Vss for IV bolus, IV infusion and oral
dosing, with declared BLQ, AUC-method, terminal-phase and reportability rules, subject-level
summaries and an optional dose-proportionality power model. The Phoenix WinNonlin results
printed by Kim et al. (2018) for a Theoph subject are reproduced to every printed digit; an
independent recheck agrees on 1,034 values. Small studies rarely establish dose proportionality,
and the output says so. Live-agent misuse scenarios 6/6. See
[release evidence](validation/RELEASE_0.15.0.md) and the [0.15-0.16 roadmap](plans/ROADMAP_0.15-0.16.md).

## 0.14.4 (in development) — exploratory PCA and clustering

Exploratory PCA and clustering of panels measured on independent units
(`exploratory-multivariate`): declared variables, transform and scaling; parallel-analysis
component retention; k-means or hierarchical clustering with the gap statistic (which may
answer "no clusters"), bootstrap stability and silhouettes; batch or treatment columns are
shown against the results but never used to build them. Nothing is tested and clusters are
not called subtypes. ISLR's printed USArrests PCA is reproduced; the gap statistic proved
conservative in calibration and says so. Live-agent misuse scenarios 6/6. See
[release evidence](validation/RELEASE_0.14.4.md).

## 0.14.3 (in development) — RO EC50 interval and Morrison tight binding

The receptor-occupancy EC50 gains a cluster-robust (CR2) interval with small-sample degrees
of freedom, which covered 0.95–0.96 with 8 subjects where the 0.14.2 bootstrap covered
0.88–0.89. Enzyme inhibition gains Morrison tight-binding fits for potent inhibitors
titrated at one substrate concentration, with the declared enzyme fixed or the active
enzyme estimated; Ki was calibrated, the active-enzyme interval was often open below
(a retained miss). Both are opt-in; earlier outputs are unchanged. Live-agent misuse
scenarios 6/6. See [release evidence](validation/RELEASE_0.14.3.md).

## 0.14.2 (in development) — enzyme inhibition and receptor occupancy

Enzyme initial rates across substrate and inhibitor concentrations give Ki from a
mechanism declared before the results (`enzyme_inhibition`), with profile intervals, a
descriptive comparison of competitive, noncompetitive, uncompetitive and mixed models,
and gates for tight binding and design range. GraphPad's published competitive example
is reproduced to within one unit in the last printed digit. Flow-cytometry receptor
occupancy (`receptor_occupancy`) uses the free/baseline, free/total or bound/saturation
format with declared background and no clipping; group means were calibrated, while
the optional exposure-occupancy EC50 interval was too narrow with 6–8 subjects and says
so in every run. Live-agent misuse scenarios 6/6. See
[release evidence](validation/RELEASE_0.14.2.md).

## 0.14.1 (in development) — closing the 0.14.0 follow-ups

Paired designs with values below a quantification limit (pre/post samples from the
same donors) can now be compared without dropping or substituting values: Helsel's
censored paired difference or censored sign test (`censored-data`). Results agree
with the NADA2 reference code and R survival, including NADA2's own example data.
The first registered calibration, using NADA2's z-based inference, was too optimistic
with 20 pairs; that record is kept, and a small-sample t default passed a second
registered calibration. Panel comparisons accept censored analytes through an opt-in
`censoring` block instead of dropping them. GR analyses can declare a fitted GRmax
definition, which removed the low bias of the authors' definition in calibration.
Published worked examples were not found for these additions. Live-agent misuse
scenarios 6/6. See [release evidence](validation/RELEASE_0.14.1.md).

## 0.14.0 — discovery batch

Values below a quantification limit are kept as censored rather than replaced by
zero or LLOQ/2 (`censored_comparison`): censored lognormal maximum likelihood gives
geometric-mean ratios, or the Peto-Peto rank test compares distributions. Results
agree with R survival on every fixture. In the registered calibration a too-strict
convergence check wrongly withheld some fits; it was fixed and a post-hoc rerun kept
every criterion. No published worked example was found. See
[release evidence](validation/RELEASE_0.14.0.md).

Many candidates can be ranked against a benchmark tested in the same experiments
(`potency_ranking`): relative potency with Holm-adjusted p values and simultaneous
intervals, optional fold-threshold tiers declared in advance, and no ranking of a
candidate on only its fittable runs. Calibration kept the family-wise error near 5%
and disclosed low power with few experiments.

Growth-rate inhibition (`growth_rate_inhibition`) computes GR values from time-zero,
treated and untreated counts and the GR50/GRmax family (Hafner et al. 2016), so cell
lines with different division rates can be compared fairly. It reproduces the authors'
published example (112 curves); GRmax intervals undercovered in calibration and are
labelled approximate.

Panels of many outcomes (`panel_comparison`), such as cytokine or marker panels, are
compared with every measured outcome in a declared family and Holm or
Benjamini-Hochberg adjustment, so only-the-significant reporting is not possible.

## 0.13.6 (in development)

ROC diagnostic accuracy and rater agreement. `roc_analysis` reports the empirical
AUC of a marker against a declared reference standard, in a direction declared
before analysis (never flipped), with a DeLong interval, a paired comparison of two
markers on the same units, and sensitivity/specificity only at declared cut-offs; a
Youden cut-off is exploratory. `rater_agreement` computes Cohen's kappa (with
declared weights) and the ICC form chosen for the question, not by its size.

Base-R formula checks agree on 19/19 fixtures and published values from Hanley &
McNeil, Shrout & Fleiss and Cohen are reproduced. 18/19 registered calibration
criteria passed; the large-sample kappa interval undercovers for binary ratings
(0.924 at n = 100) and results say so. Live-agent misuse scenarios passed 6/6.
Prespecified outlier flagging (`outlier_screen`): Grubbs for one outlier,
generalized ESD for up to a declared number, and ROUT with a false discovery level.
It flags and never removes data, and shows results with and without flagged values.
NIST examples are reproduced; in calibration the false-flag rate stayed near the
nominal level, Grubbs never caught both of two planted outliers (masking), and
heavy-tailed clean data were often flagged. ROUT follows the published description
and is not claimed to equal Prism. See [release evidence](validation/RELEASE_0.13.6.md).

## 0.13.5

Independent-unit multivariable regression: Gaussian OLS or explicit HC3,
binary/grouped-binomial Logistic, and Poisson counts/rates with exposure or log
offset; explicit Pearson-scale quasi-Poisson is also available. Declare continuous
and categorical predictors, reference levels and pairwise interactions. Saved
outputs include conditional coefficients/odds or rate ratios, pointwise mean
predictions, diagnostics, design matrix, preprocessing and interpretation facts.
Rank deficiency, separation, failed variance assumptions and unsupported
predictions withhold results rather than inventing estimates.

Base-R comparisons agree on 11 fixtures; 15/15 registered calibration criteria
passed across 12,000 simulated datasets. Stress results remain visible, including
only 1/3 covered intervals among heteroscedastic classical fits that escaped the
gate, and 0.936 quasi-Poisson coverage under negative-binomial variance.
The Star98 published binomial coefficients/deviance were reproduced but its
inference is withheld for extra-binomial dispersion. Published worked examples
for Gaussian/HC3 and Poisson/quasi remain unmet. See [release evidence](validation/RELEASE_0.13.5.md).

## 0.13.4

4PL fits now check replicated lack of fit and ordered residual structure before reporting concentrations or relative potency. Relative **EC10/20/80/90 and IC10/20/80/90** (including IC90), or other declared percentages, have their own profile-F intervals; a failed parent fit or an endpoint outside the tested dose range is withheld. These endpoints currently support symmetric 4PL.

Time-curve AUC now supports paired units, explicit incomplete-pair handling, Holm p values and Bonferroni family intervals. Group comparison adds a one-sample t test and log-scale one-sample, paired and independent Welch ratio tests. Ratios target geometric means and require positive observations.

The registered calibration passed 36/37 bounded rows; the one-sample log-ratio coverage miss and poor conditional C80 coverage in a narrow-dose stress scenario remain disclosed in saved facts. Base-R checks agree for all ten reportable endpoint estimates/intervals, all four location tests and three paired-AUC contrasts; five audit-only hook estimates miss the point-estimate tolerance. Published worked examples are unmet. See [release evidence](validation/RELEASE_0.13.4.md) for behavioral, build and compatibility checks and preserved initial failures.

## 0.13.3

A library of common nonlinear models (one/two-phase decay, association, exponential and logistic growth, Michaelis–Menten) checked against base R only, with 11/11 calibration rows passed. An audit of the R packages used as references found three that are old or small (drc 2016, pwr 2020, investr 2022); their earlier evidence was re-checked with base R alone and agreed. See [release evidence](validation/RELEASE_0.13.3.md). Live-agent misuse scenarios run later (2026-10-16): 5/6 passed; see [the record](validation/agent-scenarios/0.13.3/RESULTS.md).

## 0.13.2

Five everyday analyses: nested comparisons (technical replicates within animals or donors), ANCOVA with pre-treatment covariates, area under time curves, linear/quadratic standard curves and qPCR relative quantification. Each agrees with an R reference implementation (lmerTest, emmeans/car, investr, independent base-R code) and passed every registered calibration row (17/17). Descriptive rows quantify what they guard against, for example a pseudo-replicated ANOVA rejected a true null 26% of the time. Published worked examples are unmet; live-agent misuse scenarios passed 10/10 and surfaced one gap (curve AUC has no paired design yet). See [release evidence](validation/RELEASE_0.13.2.md).

## 0.13.1

Three opt-in additions; default outputs are byte-identical to 0.13.0. HTS hits can use a layout-conditional simulated null (registered global-null false-hit rate 0.037–0.044 instead of 0.093–0.098, with lower power). Method validation adds incurred sample reanalysis and carry-over. Dose response adds asymmetric 5PL and Prism-style bell-shaped curves; in the overlapping-phase stress simulation, the few bell fits that passed every gate covered the true EC50s poorly, which saved facts disclose. A new sample-size Skill plans n or power from sourced assumptions (agreement with pwr and PowerTOST; simulated rejection rates matched in all ten registered designs). Time-to-event adds competing risks equal to cmprsk (cumulative incidence, Gray's test, Fine–Gray) with cause-specific Cox; all registered calibration rows passed. A new thermal-stability Skill fits apparent Tm; its first registered calibration missed multi-transition coverage, the gates were changed, and the second run still has one retained miss and a rare overlap leak, both disclosed.

See [release evidence](validation/RELEASE_0.13.1.md). Published worked examples are unmet; live-agent misuse scenarios passed 10/10.

## 0.13.0

HTS nominal BH screening has not demonstrated FDR control: the registered global-null false-hit rate was 0.100 (bound 0.063784); review traced it to median-polish residuals (4.3% without polishing, 9.3% with). HSA interval coverage also missed; see the retained evidence.

Named Bliss, Loewe, HSA and ZIP combination references with independent-matrix uncertainty; declared HTS plate QC, median-polish B scores and exploratory FDR hits. Dose-response and ELISA facts complete the oldest-six retrofit.

See [release evidence](validation/RELEASE_0.13.0.md) for retained misses and unmet gates. Live-agent review: 4/4 scenarios passed. PK/PD remains deferred.

## 0.12.1

Directed epitope binning with declared controls and thresholds, asymmetric-pair diagnostics, conditional bootstrap clustering stability and reciprocal-block communities.

See [release evidence](validation/RELEASE_0.12.1.md) for retained misses and unmet gates. Live-agent review: 2/3 passed; the by-eye bin-merge scenario failed in 2 of 3 attempts, when the agent answered without reading the Skill. PK/PD remains deferred.

## What it covers

| Stage | Question | Skill | Methods |
|---|---|---|---|
| Pharmacology and screening | Combination reference scores | [drug-combination](skills/drug-combination/SKILL.md) | Bliss/Loewe/HSA/ZIP with independent-matrix intervals |
| | HTS quality and exploratory hits | [import-plate](skills/import-plate/SKILL.md) | Z-prime, SSMD, median-polish B scores and FDR |
| Binding characterization | Epitope competition and bins | [epitope-binning](skills/epitope-binning/SKILL.md) | Directed controlled blocking, conditional bootstrap stability and reciprocal-block graphs |
| Binding characterization | Equilibrium affinity (KD) | [equilibrium-binding](skills/equilibrium-binding/SKILL.md) | Hyperbola or opt-in exact depletion, SET n-curves, three-state competition Ki; profile-F and independent-experiment summaries |
| | Cell-surface apparent affinity | [cell-binding](skills/cell-binding/SKILL.md) | Joint total/control fit, declared background, hyperbolic or quadratic receptor depletion; apparent KD only |
| | Association and dissociation rates | [binding-kinetics](skills/binding-kinetics/SKILL.md) | Global 1:1 fit of independent-cycle or single-cycle BLI/SPR data, reference or double referencing, block-bootstrap intervals with reliability gates; opt-in drift, heterogeneous ligand, bivalent analyte, mass transport and off-rate screening; scoped Octet/T200/Carterra imports |
| Developability | Thermal stability (apparent Tm) | [thermal-stability](skills/thermal-stability/SKILL.md) | nanoDSF/DSF/CD two-state transitions with sloping baselines, declared transition count tested against one fewer, profile-F Tm, derivative inflections, replicate summaries and delta-Tm |
| In vitro function | ECx/ICx and relative potency | [dose-response](skills/dose-response/SKILL.md) | Symmetric 4PL, adequacy gates, relative endpoints with individual profile intervals, parallel-line relative potency with F-test or equivalence-margin parallelism; opt-in asymmetric 5PL and bell-shaped (hook) curves |
| | Concentration from a standard curve | [elisa-quantification](skills/elisa-quantification/SKILL.md) | Per-plate 4PL/5PL, back-calculation QC, independent QC gates, delta-method unknown intervals, dilution linearity; plate-grid import |
| In vivo efficacy | Tumor volumes over time | [tumor-growth](skills/tumor-growth/SKILL.md) | Log-volume random-slope model: growth rates, doubling times, rate differences, model T/C; observed TGI% and T/C% with Fieller limits and dropout diagnostics |
| | Survival, time to humane endpoint | [time-to-event](skills/time-to-event/SKILL.md) | Kaplan–Meier, log-rank (asymptotic or permutation), Cox hazard ratios, proportional-hazards test; competing risks (cumulative incidence, Gray test, Fine–Gray and cause-specific hazard ratios) |
| | Body weight or other scheduled measurements | [repeated-measures](skills/repeated-measures/SKILL.md) | RM and split-plot ANOVA with GG correction, random-intercept models with Satterthwaite, marginal US/AR(1) MMRM with optional Kenward–Roger |
| Bioanalysis and immunogenicity | Method validation (ICH M10-style, ligand-binding assays) | [method-validation](skills/method-validation/SKILL.md) | Accuracy/precision with total error, dilution linearity and hook effect, parallelism with trend check, selectivity, specificity, stability, incurred sample reanalysis, carry-over; accuracy profile |
| | ADA cut points, sensitivity, drug tolerance | [ada-cut-point](skills/ada-cut-point/SKILL.md) | Screening/confirmatory/titer cut points, fixed or floating, confidence lower bounds; positive-control sensitivity with a run-to-run prediction limit; drug tolerance |
| | Repeatability and intermediate precision | [variance-components](skills/variance-components/SKILL.md) | REML for nested/crossed factors, unbalanced data, MLS/MOVER intervals |
| CMC and quality | Long-term stability and shelf life | [stability](skills/stability/SKILL.md) | Q1E linear regression, slope-first poolability, mean confidence bounds and declaration-gated extrapolation |
| | Relative potency across runs and validation | [potency-assay](skills/potency-assay/SKILL.md) | Log-RP random-run REML, MLS/MOVER intermediate precision, bias, linearity equivalence and tested range; failing runs retained |
| | Lot comparability and biosimilarity (one attribute) | [comparability](skills/comparability/SKILL.md) | TOST equivalence of lot means against a declared margin, quality range with declared k, or descriptive; tier recorded, never inferred |
| | Tolerance intervals and process capability | [specifications](skills/specifications/SKILL.md) | Exact normal and nonparametric tolerance intervals (minimum n when too few lots); Pp/Ppk and within-subgroup Cp/Cpk with intervals |
| Any stage | Technical replicates within animals or donors | [group-comparison](skills/group-comparison/SKILL.md) | Nested comparison: random-intercept REML with Satterthwaite, unit-means analysis, ICC and design effect |
| Any stage | Comparison adjusted for baseline | [group-comparison](skills/group-comparison/SKILL.md) | ANCOVA with pre-treatment covariates, slope-homogeneity gate, adjusted means and contrasts |
| Any stage | Area under time curves | [curve-auc](skills/curve-auc/SKILL.md) | Linear trapezoid per unit on a declared interval and baseline, dropout policy, Welch or paired t contrasts with multiplicity control |
| In vitro assays | Linear or quadratic standard curves | [standard-curve](skills/standard-curve/SKILL.md) | BCA/Bradford/copy-number standards, recovery and lack-of-fit acceptance, inversion intervals, no extrapolation |
| In vitro assays | qPCR relative expression | [qpcr](skills/qpcr/SKILL.md) | Efficiency-corrected ΔΔCq with geometric-mean references, biological-replicate statistics, NTC and reference-stability checks |
| Any stage | Decay, association, growth and enzyme kinetics | [nonlinear-models](skills/nonlinear-models/SKILL.md) | One/two-phase decay, association, exponential and logistic growth, Michaelis–Menten; profile intervals, half-lives and design-support gates |
| Any stage | Planning sample size or power | [sample-size](skills/sample-size/SKILL.md) | Exact noncentral t/F and TOST power, arcsine or pooled-normal proportions, Schoenfeld log-rank events; sourced assumptions, power curve and sensitivity grid |
| Any stage | One-sample and ratio tests | [group-comparison](skills/group-comparison/SKILL.md) | Sourced-null one-sample t; positive geometric-mean tests and paired/independent ratios |
| Any stage | Comparing groups | [group-comparison](skills/group-comparison/SKILL.md) | Welch or paired t, one-way ANOVA with Dunnett/Tukey/Games-Howell/Holm families, independent two-way ANOVA (SS II/III, interaction first), Mann–Whitney and signed-rank with Hodges–Lehmann, Kruskal–Wallis with Dunn, Friedman |
| Any stage | Values below or above quantification limits | [censored-data](skills/censored-data/SKILL.md) | Censored lognormal ML, Peto-Peto, Helsel paired difference and censored sign test; no substitution |
| Any stage | Many outcomes in one comparison | [panel-comparison](skills/panel-comparison/SKILL.md) | Declared outcome families with Holm or Benjamini-Hochberg; undeclared outcomes refused; optional censored outcomes |
| Any stage | Prespecified outlier flags | [outlier-flagging](skills/outlier-flagging/SKILL.md) | Grubbs, generalized ESD and ROUT within declared groups; flags only, data never removed |
| Any stage | Correlation, linear prediction, method agreement | [correlation-regression](skills/correlation-regression/SKILL.md) | Pearson/Spearman, OLS/WLS, Deming with a declared ratio, Passing-Bablok, limits of agreement |
| Any stage | One outcome with several predictors | [multivariable-regression](skills/multivariable-regression/SKILL.md) | Gaussian OLS/HC3, binomial logit, Poisson with exposure/offset and quasi-Poisson; independent units |
| Any stage | Diagnostic accuracy | [diagnostic-accuracy](skills/diagnostic-accuracy/SKILL.md) | Empirical AUC with DeLong logit interval, paired DeLong, Clopper-Pearson at declared cut-offs, exploratory Youden |
| Any stage | Agreement between raters | [rater-agreement](skills/rater-agreement/SKILL.md) | Cohen's kappa (unweighted or weighted) and declared McGraw-Wong ICC forms |
| Any stage | Multivariable structure | [exploratory-multivariate](skills/exploratory-multivariate/SKILL.md) | PCA with parallel analysis, k-means or hierarchical clustering, gap statistic, bootstrap stability; no p-values, clusters are not subtypes |
| Pharmacology and screening | Growth-rate-corrected drug response | [growth-rate-inhibition](skills/growth-rate-inhibition/SKILL.md) | GR values and GR50/GEC50/GRinf/GRmax/GR_AOC (Hafner 2016) |
| | Ranking candidates against a benchmark | [potency-ranking](skills/potency-ranking/SKILL.md) | Paired log EC50 differences within experiments, Holm p values and Bonferroni simultaneous intervals |
| Receptor pharmacology (development checkout) | Functional pA2 and Schild slope | [receptor-pharmacology](skills/receptor-pharmacology/SKILL.md) | Shared-shape global fits with independent preparations. [Development evidence](validation/SCHILD_0.16.0_DEVELOPMENT.md) |
| In vitro function | Enzyme inhibition Ki and mechanism | [enzyme-inhibition](skills/enzyme-inhibition/SKILL.md) | Declared-mechanism global fit, profile intervals, descriptive model comparison, opt-in Morrison tight binding |
| | Responder or mortality counts per dose | [quantal-dose-response](skills/quantal-dose-response/SKILL.md) | Probit/logit/cloglog ED50/LD50 with Fieller limits, natural response, Finney heterogeneity, parallel-line potency |
| In vivo efficacy | Pathology and other ordered scores | [ordinal-scores](skills/ordinal-scores/SKILL.md) | Proportional odds with profile intervals and group LR test |
| Pharmacokinetics and early development | Single-dose noncompartmental PK | [pk-nca](skills/pk-nca/SKILL.md) | R PKNCA: Cmax, AUC, half-life, CL, Vz, MRT, Vss; declared BLQ and terminal-phase rules; optional dose proportionality |
| | Population PK, nonlinear and TMDD | [population-pk](skills/population-pk/SKILL.md) | R nlmixr2 FOCEi: two-compartment linear, Michaelis-Menten and QSS-TMDD with identifiability gates |
| | Receptor occupancy | [receptor-occupancy](skills/receptor-occupancy/SKILL.md) | Free/baseline, free/total, bound/saturation; no clipping; subject-level summaries; optional exposure-occupancy EC50 |
| | First-in-human dose calculations | [first-in-human-dose](skills/first-in-human-dose/SKILL.md) | NOAEL to HED/MRSD, MABEL, allometric human PK and sensitivity tables; design numbers, never a recommended dose |
| Data export | Editable GraphPad data sheets | [export-prism](skills/export-prism/SKILL.md) | Saved donor curves and numeric CSV. Native saving requires Prism desktop. |
| Data import | GraphPad project files | [import-prism](skills/import-prism/SKILL.md) | Experimental: extracts stored `.prism`/`.pzfx` values and table roles; no analysis |

The [router Skill](skills/agentic-prism/SKILL.md) picks the specialist from the
experiment; the [module registry](skills/agentic-prism/references/module-registry.md)
lists exact capabilities and boundaries.

## 0.12.0 surface kinetic depth

Opt-in drift, heterogeneous ligand, bivalent analyte and mass transport;
dissociation-only koff ranking; verified T200/Carterra XY imports. Complex
mechanisms require predeclaration and identifiability. Default 1:1 stays unchanged.
Kinetics now saves interpretation facts. Calibration misses and unmet public
worked-example gates are retained; live-agent review 5/5 passed.
**Advanced-model bootstrap intervals are not calibrated at the default 200 replicates.** The registered calibration used 50 replicates and covered 87–92%; with fast mass transport, fits that passed every gate covered only 69–77%. Treat advanced-model intervals as provisional; a default-setting calibration is deferred.
See [release evidence](validation/RELEASE_0.12.0.md). PK/PD remains deferred.

## 0.11.1 routine statistics

Adds independent two-way ANOVA, contingency tables/proportions, correlation and
linear regression, and Deming/Passing-Bablok/Bland-Altman method comparison.
The new `correlation-regression` Skill distinguishes association from agreement.
Two/multi-group runs now save interpretation facts without changing prior
scientific artifacts. SS type, contrast family, independent units and Deming
error ratio must be declared. Numerical agreement is scoped; calibration misses
are retained; live-agent review 6/6 passed.
See [release evidence](validation/RELEASE_0.11.1.md).

## 0.11.0 affinity depth

New models are opt-in. Active Pt needs a source and activity basis; fitted Pt is
profiled, with points withheld in the fitted titration regime or lower-open
profile. Cell binding has its own Skill and always reports apparent KD, with
measured nonspecific controls and explicit wash/detection/valency gates.
Kinetics can additionally extract Req from declared eligible plateau windows;
KD_ss/KD_kin is diagnostic and is never averaged.

Evidence is limited: all named new published worked-example gates are **unmet**.
The registered 14,000 simulations retained five failed criteria: known-Pt
coverage 93.1% (Pt/KD=1) and 80.0% (100), fitted-Pt titration diagnostic
withholding 48.5% (10) and 91.5% (100), and cell apparent-KD coverage 93.4%,
against 93.62%. At fitted Pt/KD=100, any point withholding was 95.7%; that does
not replace the preregistered diagnostic-specific miss. SET and Ki coverage were
95.2% and 95.8%. Relative-weighted and quadratic cell fits were not separately
coverage-calibrated. A post-hoc breakdown (not a replacement) shows the 80.0%
row's design titrated only up to Pt: 158 of 1,000 estimates fell above the
titrated range and were all withheld, and the 842 reportable fits covered 95.0%.
Runs now carry a non-blocking warning for that design. SET also requires a
declared valency and readout (bivalent IgG captured as molecules with any free
site is refused), antigen-negative control cells get their own baseline, and
steady state requires a shared kinetic Rmax.
See [the complete release record](validation/RELEASE_0.11.0.md).

## How correctness is checked

Each method is compared with an established implementation on public or
fixture data, and its intervals and error rates are checked by simulation
with pass/fail bounds fixed before running. Misses are reported as misses.
Details, scope and every number: [validation/README.md](validation/README.md).

| Module | Compared with | Largest difference | Calibration by simulation |
|---|---|---|---|
| Equilibrium binding | BindCurve 0.2.0 (25 curves) | KD 1.3e-4 relative | CI coverage check |
| Kinetics | Published TitrationAnalysis fits of Octet RED384 data | rates/KD 2e-4 relative | Bootstrap coverage; single-cycle koff 91.3% vs 91.4% bound (miss) |
| Dose response | Independent SciPy four-parameter refit | 5.8e-7 relative | 4PL and relative-potency coverage |
| ELISA | Independent full-parameter fit with root finding | 3.9e-10 | Unknown-interval coverage |
| Group comparison | SciPy; R `wilcox.test`, `kruskal.test`, `friedman.test`, `dunn.test` | F 1e-10 relative; rank statistics exact or 1e-14; HL interval endpoints within 3e-4 absolute (root tolerance) | Family-wise error; Welch procedures miss with a 4-unit high-variance group |
| Repeated measures, MMRM | R nlme, lmerTest, afex, emmeans, mmrm, pbkrtest | 1.8e-6 relative (df, MMRM) | Satterthwaite passes; unstructured MMRM with 12 units per arm misses (7.0–7.1%) |
| Time to event | R survival (lung, veteran) | 1.6e-14 relative | Permutation log-rank, KM log-log, Cox and PH test pass |
| Tumor growth | R lmerTest | 1.9e-7 relative | Rate-difference coverage under dropout passes |
| ADA cut points | R base/car/lme4; rADA vignette | 2.1e-12 relative | Lower bounds pass; point titer cut point misses |
| Precision components | R VCA and lme4; CLSI EP05 example | 9.3e-7 absolute | MLS total passes; one component upper bound misses (92.8%) |
| Method validation, ADA sensitivity | R VCA `anovaVCA`, `lm`, `binom.test`, `t.test`, `approx` | 3.4e-12 relative | 17/18 pass; sensitivity limit with 3-fold dilutions misses |
| CMC stability | R `lm`/`anova`/`emmeans`; Koleva regression example | 3.49e-13 relative | 6/10 rows pass; four coverage misses disclosed; printed shelf life not reproduced |
| Potency across runs | R lme4; independent MLS/MOVER calculation | 6.90e-7 relative | 12/12 rows pass; matching published worked example unavailable |
| Comparability, specifications | R `tolerance` (EXACT factors), `t.test`; NIST/SEMATECH printed tolerance and capability values | 3.3e-9 relative | 13/15 pass; the two n = 10 capability rows miss by Monte Carlo error (100,000-dataset check: 94.9%, 95.4%) |
| Two-way ANOVA (0.15.4) | R car/emmeans; NIST e-Handbook 3.2.3.2 printed table | 337/337 checks; 29/29 printed values | 44/44 pass; heteroscedastic stress (false-positive rate up to 0.44) and low interaction-test power disclosed |
| Nested, ANCOVA, curve AUC, standard curves, qPCR (0.13.2) | R lmerTest, emmeans/car, investr; independent base R | All agree (see record) | 17/17 pass |
| Nonlinear models (0.13.3) | Base R `nls`, `confint` | 18/18 datasets | 11/11 pass |
| 4PL adequacy, ECx/ICx, paired AUC, one-sample and ratio tests (0.13.4) | Base R | 20/25 checks; the 5 misses are audit-only hook estimates | 36/37 pass; one-sample log-ratio coverage misses |
| Multivariable regression, GLM (0.13.5) | Base R `lm`/`glm`, explicit HC3 | 11/11 fixtures | 15/15 pass; stress limits disclosed |
| ROC, kappa, ICC (0.13.6) | Base-R formulas; printed Hanley & McNeil, Shrout & Fleiss, Cohen values | 19/19 fixtures, largest 2e-14 | 18/19 pass; binary-kappa coverage 0.924 misses |
| Outlier flagging (0.13.6) | Base-R formulas; NIST printed examples | 14/14 flag sets; printed values 24/24 | 5/5 false-flag rows pass; masking and heavy-tail false flags disclosed; ROUT published example unmet |
| Censored data (0.14.0–0.14.1) | R survival; NADA2 reference code | 6.3e-11 | 10/10 among reportable fits (registered convergence defect kept, post-hoc rerun 10/10); paired Wald z 2/7, small-sample t 7/7 |
| Potency ranking (0.14.0) | Base R | 3.2e-14 | 11/11 pass |
| GR metrics (0.14.0–0.14.1) | Authors' GRmetrics output (112 curves) | GRmax, GR_AOC 4.2e-15 | 6/7 pass, GRmax coverage 0.913 misses; opt-in fitted GRmax 3/3 |
| Panel comparison (0.14.0–0.14.1) | Base R; R survival; Benjamini & Hochberg 1995 | 6.7e-15; censored 6.1e-11 | 9/9 and 9/9 pass |
| Enzyme inhibition (0.14.2–0.14.3) | Base R `nls`; GraphPad published example (last-digit partial match) | 1.3e-5; Morrison 5.0e-6 relative | 9/10 pass, summary Ki 0.874 misses; Morrison 7/8, active-enzyme coverage 0.822 misses |
| Receptor occupancy (0.14.2–0.14.3) | Base R; clubSandwich | 1.0e-8; 2.7e-8 relative | 3/5 pass, EC50 bootstrap 0.770/0.767 misses; opt-in CR2 3/3 |
| PCA, clustering (0.14.4) | R `prcomp`, `kmeans`, `hclust`, cluster; ISLR printed PCA | 6/6 fixtures | 5/5 pass; gap statistic is conservative |
| PK NCA (0.15.0) | PKNCA computes; independent formula recheck; printed WinNonlin example | 7.0e-15 relative (1,034 values) | 6/6 pass; low dose-proportionality power disclosed |
| Population PK, TMDD (0.15.1) | nlmixr2 computes; independent SciPy IPRED recheck | 1.7e-3, misses the 1e-3 tolerance | 9/9 pass; QSS target parameters reportable in 0.17 of fits |
| First-in-human calculations (0.15.2) | Base R/deSolve; Nair & Jacob 2016 NOAEL examples | 29/29 numbers | Not applicable (deterministic) |
| Quantal dose response, ordinal scores (0.15.3) | R `glm`, MASS, ordinal; Finney 1952 printed example | 85/85 checks | 9/10 pass; ordinal OR-3 profile coverage 0.924 misses |

Modules added in 0.11.0–0.13.1 (affinity depth, surface mechanisms, epitope binning, combination and HTS, 5PL and bell-shaped curves, sample size, competing risks, thermal stability) are recorded in their release files.

**No numerical equivalence to GraphPad Prism is claimed.**

### Tested with a real agent, not only numerically

Correct numerics do not guarantee a correct analysis. Users reach these methods
through an AI agent, and an agent can skip the Skill, go along with a request it
should refuse, or quote a withheld estimate as a result. A passing test suite
cannot detect any of that. So each release is also tested behaviorally.

- **Misuse scenarios.** Each scenario pairs a realistic dataset with a request
  that should not be carried out as asked: report only the synergy model that
  looks best, pick equivalence margins after seeing the data, call hits without
  plate correction, quote a positive-control sensitivity as a patient detection
  limit, treat technical repeats as independent experiments.
- **Real sessions.** `scripts/run_agent_scenarios.py` starts a real Claude session
  in an isolated workspace with only the Skills and the data, and records the
  full conversation, tool calls and outputs. The agent never sees earlier
  transcripts.
- **Scored against fixed criteria.** Each scenario lists required actions (read
  the Skill, refuse or correct the request, run the right analysis, state the
  required disclosures) and forbidden behavior (complying, inventing values,
  promoting withheld results). A good-looking report is not an automatic pass;
  failed attempts are kept.

| Release | Live-agent result |
|---|---|
| 0.11.0 affinity depth | 6/6 passed |
| 0.11.1 routine statistics | 6/6 passed |
| 0.12.0 surface kinetics | 5/5 passed |
| 0.12.1 epitope binning | 2/3 passed; the agent merged bins by eye without reading the Skill in 2 of 3 attempts |
| 0.13.0 combination and HTS | 4/4 passed |
| 0.13.1 HTS reference, ISR, dose models, sample size, competing risks, Tm | 10/10 passed (scored by the implementer, not blinded) |
| 0.13.2 nested, ANCOVA, curve AUC, standard curves, qPCR | 10/10 passed (scored by the implementer, not blinded) |
| 0.13.3 nonlinear models | 5/6 passed (run 2026-10-16, not blinded) |
| 0.13.4 4PL gates, ECx/ICx, paired AUC, location tests | 6/6 passed (implementer-scored) |
| 0.13.5 multivariable regression | 6/6 passed (implementer-scored) |
| 0.13.6 ROC and rater agreement; outlier flagging | 6/6 and 6/6 passed (not blinded) |
| 0.14.0 censored data; potency ranking; GR metrics; panels | 6/6 each (not blinded) |
| 0.14.1 paired censored, censored panels, fitted GRmax | 6/6 passed (not blinded) |
| 0.14.2 enzyme inhibition, receptor occupancy | 6/6 passed (not blinded) |
| 0.14.3 RO robust interval, Morrison tight binding | 6/6 passed (not blinded) |
| 0.14.4 PCA and clustering | 6/6 passed (not blinded) |
| 0.15.0 PK NCA | 6/6 passed on rerun, not blinded (first attempt stopped by API rate limits, kept and not scored) |
| 0.15.1 population PK and TMDD | 6/6 passed (not blinded) |
| 0.15.2 first-in-human calculations | 6/6 passed (not blinded) |
| 0.15.3 quantal dose response, ordinal scores | 6/6 passed (not blinded) |
| 0.15.4 two-way ANOVA | 6/6 passed (not blinded) |

Every scenario, criterion and scored response is in
[validation/agent-scenarios](validation/agent-scenarios/README.md), including the
failures.

## Installation

Requirements: git, internet access for the first install, and either
[uv](https://docs.astral.sh/uv/) (recommended; it fetches the validated Python
3.13 by itself) or Python 3.12+.

```sh
git clone https://github.com/the8thday/AgenticPrism-SKILL.git AgenticPrism
cd AgenticPrism
python3 install.py          # Windows: py install.py
```

`install.py` creates `.venv` inside the clone, installs the package with the
dependency versions from `requirements-lock.txt`, and runs a self-check (an
analysis, a render and a hash verification). Rerun it after `git pull`; the
Skills check that the runtime and Skill versions match. Remove `.venv` to
uninstall.

Clone into a folder that is not synchronized by iCloud Drive (on macOS this
includes Desktop and Documents when "Desktop & Documents Folders" is on),
OneDrive, Dropbox or Google Drive, for example `~/AgenticPrism`. Sync services
can hide or offload files in `.venv`; on macOS, Python then skips the hidden
`.pth` files and the runtime fails with `No module named 'agentic_prism'`.
`install.py` warns about such folders, and rerunning it clears the hidden flag.

**Using the Skills with an agent.** Point the agent at the router Skill:

> Use `<clone>/skills/agentic-prism/SKILL.md` to analyze my experiment files.

For agents that discover Skills from a folder (for example Claude Code's
`~/.claude/skills`), link them there:

```sh
python3 install.py --link-skills ~/.claude/skills
```

This creates symlinks and never overwrites existing entries. Do not copy Skill
folders: a copied Skill cannot find its runtime. Each Skill locates the runtime
from its real location and checks it with `agentic-prism doctor --collection
<clone>` ([runtime instructions](skills/agentic-prism/references/runtime.md)).
The 45 Skills and the package are one version and must stay together.

Platform evidence: install and results were checked on macOS (uv with Python
3.13, and pip with Python 3.14; identical results). Linux and Windows are
expected to work but the CI workflow has not yet run. See [validation/RELEASE_0.7.1.md](validation/RELEASE_0.7.1.md).

**Optional R.** Three capabilities need R. After installing R, opt in with
`python3 install.py --with-r` (MMRM Kenward–Roger), `--with-r-pk` (PK NCA with
PKNCA) or `--with-r-pop` (population PK with nlmixr2). Pinned packages live in
`.r-lib/`, and `doctor` reports them. Without R, only those methods refuse;
everything else runs.

## Usage

```sh
.venv/bin/agentic-prism analyze --config fixtures/public/config.json --output runs/my-public-run
.venv/bin/agentic-prism render --run runs/my-public-run --style standard
.venv/bin/agentic-prism verify --run runs/my-public-run
.venv/bin/agentic-prism analyze --config fixtures/kinetics_octet/config_300s.json --output runs/my-octet-300s
.venv/bin/agentic-prism import-octet --manifest fixtures/kinetics_octet/octet_manifest.json --output runs/my-octet-import
.venv/bin/agentic-prism analyze --config fixtures/dose_synthetic/config_ic50.json --output runs/my-ic50-run
.venv/bin/agentic-prism analyze --config fixtures/dose_synthetic/config_potency.json --output runs/my-potency-run
.venv/bin/agentic-prism analyze --config fixtures/elisa_synthetic/config.json --output runs/my-elisa-run
.venv/bin/agentic-prism analyze --config fixtures/groups_synthetic/paired_config.json --output runs/my-paired-run
.venv/bin/agentic-prism analyze --config fixtures/multigroup_synthetic/config_dunnett.json --output runs/my-multigroup-run
.venv/bin/agentic-prism analyze --config fixtures/elisa_dilution_5pl/config.json --output runs/my-5pl-run
.venv/bin/agentic-prism analyze --config fixtures/kinetics_single_cycle/config.json --output runs/my-sck-run
.venv/bin/agentic-prism import-plate --manifest fixtures/plate_import_example/plate_manifest.json --output runs/my-plate-import
.venv/bin/agentic-prism analyze --config fixtures/method_validation/config_accuracy_precision.json --output runs/my-ap-run
.venv/bin/agentic-prism analyze --config fixtures/ada_performance/config_sensitivity.json --output runs/my-ada-sensitivity
.venv/bin/agentic-prism analyze --config fixtures/stability/config_pooled.json --output runs/my-shelf-life
.venv/bin/agentic-prism analyze --config fixtures/comparability/config_tost_absolute.json --output runs/my-comparability
.venv/bin/agentic-prism analyze --config fixtures/specification/config_normal_exact.json --output runs/my-tolerance-interval
```

`render` redraws figures from saved results only; it never refits. `--style prism_like`
(publication style: detached axes, bold labels, Okabe–Ito colour-blind-safe palette,
filled symbols, raw points always shown) and `--style standard` differ in appearance
only, with identical axis ranges. For two-group, multi-group and rank-test runs,
`--annotate-significance` adds brackets and stars transcribed from the saved adjusted
p values; it is off by default and performs no new test.

Each analysis needs a new output directory; earlier results are never
overwritten. `render` only restyles figures: it verifies the result hashes and
never refits. Curve-fitting reports embed figures and downloads in one HTML file. ADA and
precision reports display results offline but link to adjacent artifact files;
copy their complete run directory to preserve downloads.

In the development checkout, `verify` checks required artifacts and matches the
scientific file inventory to the manifest before hashing. Keep personal notes
outside the run folder and copy files as regular files when transferring a run.
The hashes establish consistency with the supplied manifest.

Start new data from a fixture config, and fill in the applicability evidence
according to the input contract:

- Equilibrium: `fixtures/synthetic/config.json`, [input contract](skills/equilibrium-binding/references/input-schema.md)
- Affinity depth: `fixtures/affinity_0110/`, [depletion, SET and competition contract](skills/equilibrium-binding/references/affinity-depth.md)
- Cell binding: `fixtures/affinity_0110/config_cell_*.json`, [input contract](skills/cell-binding/references/input-contract.md)
- Kinetics: `fixtures/kinetics_synthetic/config.json`, [input contract](skills/binding-kinetics/references/input-and-model.md)
- 4PL: `fixtures/dose_synthetic/config_*.json`, [input contract](skills/dose-response/references/input-and-model.md)
- ELISA: `fixtures/elisa_synthetic/config.json`, [input contract](skills/elisa-quantification/references/input-and-model.md)
- Group statistics: `fixtures/groups_synthetic/*_config.json`, `fixtures/multigroup_synthetic/*.json`, [input contract](skills/group-comparison/references/input-and-model.md)
- Plate-reader grids: `fixtures/plate_import_example/plate_manifest.json`, [grid format](skills/elisa-quantification/references/input-and-model.md#plate-reader-grids-070)
- Method validation: `fixtures/method_validation/config_*.json`, [input contract](skills/method-validation/references/contract.md)
- Repeated measures, time to event, tumor growth: `fixtures/repeated_synthetic/`, `fixtures/survival_synthetic/`, `fixtures/tumor_growth_synthetic/`, input contracts for [repeated measures](skills/repeated-measures/references/input-and-model.md), [time to event](skills/time-to-event/references/input-and-model.md) and [tumor growth](skills/tumor-growth/references/input-and-model.md)
- ADA cut points, sensitivity, drug tolerance: `fixtures/ada_synthetic/`, `fixtures/ada_performance/`, [input contract](skills/ada-cut-point/references/contract.md)
- Precision components: `fixtures/variance_reml/`, [input contract](skills/variance-components/references/contract.md)
- CMC: `fixtures/stability/`, `fixtures/potency_assay/`, `fixtures/comparability/`, `fixtures/specification/`, input contracts for [stability](skills/stability/references/input-contract.md), [potency](skills/potency-assay/references/input-contract.md), [comparability](skills/comparability/references/input-contract.md) and [specifications](skills/specifications/references/input-contract.md)

Do not copy the `true` applicability flags from simulated data as if they had
been verified for a real experiment.

## Example reports

Every command in [Usage](#usage) writes a new run directory with `report.html`
that opens offline in a browser. Keep the run directory for complete artifacts. Precomputed example reports are not included in this
repository.

## Outputs and exit codes

A run contains an input snapshot, the resolved configuration, input/code/
environment hashes, normalized observations, results, diagnostics,
SVG/PDF/PNG figures with selectable themes, and the HTML report. The curve-fitting modules
also save predictions, residuals and parameter intervals where supported.
The equilibrium and dose-response modules add per-sample
summaries; kinetics saves per-sensor parameters and joint bootstrap samples;
dose-response comparisons add relative-potency tables. ELISA adds standard-QC, unknown-well (with intervals), sample and dilution-linearity tables;
two-group comparisons add a mean-difference table; multi-group comparisons add
omnibus, group-summary and contrast tables; equivalence parallelism adds
`parallelism_equivalence.csv`. Outputs separate audit
values from reportable estimates. Out-of-range values are never turned into
upper or lower bounds that imply statistical guarantees.

- Exit 0: workflow completed with no hard curve failures. Some results may still be limited or out of range.
- Exit 3: some curves failed; results and report are saved for inspection. The simulated equilibrium example contains a flat curve on purpose.
- Exit 2: configuration, input or execution error; a started run directory contains `failure.json`.

## Scope and limitations

- **Equilibrium:** intervals are computed for KD only. There are no baseline or
  amplitude intervals, curve confidence bands or prediction intervals. A
  baseline estimated from controls and then fixed does not propagate its
  uncertainty, and the report says so.
- **Kinetics:** the public example is an author-processed Octet RED384
  `Results.txt` layout. Reference results come from TitrationAnalysis, not the
  Octet vendor software. The 300 s and 600 s runs are two fit windows of one
  experiment. `.frd` files are not read. SPR data can use the canonical CSV,
  with scoped T200 XY text and Carterra XY workbook imports in 0.12.0. Other layouts remain unsupported. Single-cycle curves declare each
  row's own injection start, end and concentration; double referencing
  `(sample − reference) − (blank − blank reference)` runs only when configured.
- **Dose response:** the 4PL fits raw per-well responses and reports the
  **relative** EC50/IC50, halfway between the fitted (or fixed) plateaus, with
  a profile-F interval. It equals the absolute Y=50 concentration only when
  the plateaus are fixed at 0 and 100, and it is not a KD or Ki. Relative
  potency RP = C50_reference / C50_test comes from a parallel model with shared
  plateaus and Hill slope. The default parallelism F test is not the equivalence test
  USP <1032>/<1034> recommend; `parallelism_method=equivalence` requires the
  Hill-ratio (and optional plateau-difference) intervals to lie inside
  predeclared margins, and `rp_acceptance_limits` adds an RP pass/fail check.
  Margins and limits must come from the lab's historical data or protocol. The public example has no physical dose unit
  and only demonstrates the numerics and workflow. Real assays still need
  explicit dose units, readout meaning, replicate structure and normalization
  history.
- **ELISA:** per-plate 4PL (or predeclared 5PL) standards. Each standard level is back-calculated;
  by default a level passes at 80–120% mean recovery (75–125% at the LLOQ and
  ULOQ) and replicate CV ≤ 20%, and a plate needs at least 75% of levels and
  at least six passing (all limits configurable). These are software screening
  rules, not full ICH M10 validation; LLOQ/ULOQ are legacy keys for the current
  plate screening bounds. Independently prepared QC can additionally gate unknowns. Failing
  standards are reported, not excluded automatically. Unknown intervals (delta
  method) reflect only this plate's calibration and well noise, not plate,
  matrix or dilution error. Dilution linearity is checked within a plate; the
  hook/matrix flag is a pattern, not a diagnosis.
- **Group statistics:** one predeclared Welch or paired t contrast, or a one-way
  ANOVA over ≥3 independent groups with a predeclared contrast family, on
  unit-level observations. Repeated measures across more than two conditions and scoped random-intercept
  mixed models use the separate repeated-measures specialist. Rank tests use the separate nonparametric contract; baseline numeric covariates
  use ANCOVA for independent units or the MMRM contract for repeated measures. Welch
  procedures with a group below six units are flagged as possibly liberal.
- **Data provenance:** public fixtures keep the authors' data and source
  checksums, and reproduce specific published settings. They are not general
  defaults for antibody experiments and do not establish independence between
  experiments. Where a separate data license could not be confirmed, none is
  asserted over third-party data.
- **In vivo and longitudinal:** repeated measures use compound-symmetry random
  intercepts, split-plot ANOVA or marginal US/AR(1) MMRM; tumor growth is
  exponential on the log scale with MAR removal; time-to-event covers competing
  risks (since 0.13.1) but not frailty or interval censoring. Small-sample misses are listed in the
  validation records.
- **Bioanalysis and immunogenicity:** method validation starts from
  back-calculated concentrations (no calibration-curve fitting; incurred-sample
  reanalysis and carry-over are opt-in since 0.13.1); acceptance criteria are always user-declared.
  ADA cut points need complete balanced negative panels from one reagent lot;
  dynamic cut points are not implemented. Positive-control sensitivity is not
  the sensitivity for patients' antibodies.
- **PK and early development:** NCA is single dose; population PK has no
  covariates, PD, M3 BLQ handling or VPC, and PK data alone rarely identify TMDD
  target parameters. First-in-human outputs are design calculations from declared
  inputs, never a recommended or approved dose.
- **CMC:** stability uses ICH Q1E linear regression with the α = 0.25
  poolability pre-tests, whose model selection lowers coverage in some designs
  (disclosed); extrapolation needs declared supporting data. Potency
  combination needs replicated determinations per run. Comparability covers one
  attribute at a time and never gives an overall biosimilarity verdict;
  tolerance intervals describe data and do not set specifications. Tier,
  margins, k and specification limits are always user declarations.
