---
name: donor-curve
description: Compare paired candidate and reference concentration–response curves across independent donors at one time point, including EC50 ratio, high-dose response difference and paired differences at a measured concentration. Use for continuous functional assay readouts from individual wells.
---

# Paired donor concentration–response

Follow the shared [analysis entry](../agentic-prism/references/analysis-entry.md). Preserve a direct-analysis or discussion choice already made. Start from the actual well table and plate map. Identify the biological donor, confirm that the same donors received both agents in a shared day/plate block, and establish a common continuous endpoint, time point and direction. When a drug and its plate or day always vary together, their contributions cannot be separated. Technical wells contribute measurement precision. Donors supply biological replication.

Use the [input contract](references/input.md) and the [example config](../../fixtures/donor_curve/config.json) to run `agentic-prism analyze --config CONFIG --output NEW_DIRECTORY`, then `agentic-prism verify --run NEW_DIRECTORY`. Read the [runtime instructions](../agentic-prism/references/runtime.md) for locating the project CLI.

Read each endpoint's status and reasons in `interpretation_facts.json`:

- EC50 ratio is candidate divided by reference. A value below one means the candidate reaches half of its own response span at a lower concentration. A different asymptote changes the biological meaning of that midpoint.
- High-dose difference is candidate minus reference in response units, including for a decreasing response. An unresolved plateau withholds the asymptote comparison. Use the paired contrast at a **prespecified, actually measured** concentration when supported on both arms in every donor.
- The model shares donor shifts across drugs. The fitted EC50 ratio and high-dose difference are common across donors by construction. Donor-specific fitted curves borrow information from other donors. Report measured differences and their signs separately. A response prevalence, a donor-specific treatment ranking or a responder cutoff requires a different estimand and design.
- Each interval is pointwise. Review the raw wells, the saved conditional curves, their support diagnostics, and [the simulation and reference comparisons](../../validation/RELEASE_0.17.0.md) before interpreting a contrast.

For already fitted EC50 values from matched experiments, consult [potency-ranking](../potency-ranking/SKILL.md).

To hand off editable wells, conditional curve coordinates and observed paired differences, use [export-prism](../export-prism/SKILL.md) with the saved run directory.
