# Operational agonism and competitive association

Both routes use equal-weight independent endpoint responses, explicit source and a new output directory. CSV columns include experiment, unit_id and response. A unit contributes one endpoint per experiment. Supply design.endpoint, response_unit, concentration_unit, independent_unit = independent_endpoint_per_row and independence_rationale. Linear M, mM, uM, µM, nM and pM are supported. Concentration conversions are recorded in the resolved design and original CSV. Preserve technical replicates, exclusions and transformations in source records. The fit expects a positive-going readout and error variance approximately constant across its range.

## Black–Leff

Use analysis_type operational_bias. Additional columns are pathway, ligand and dose. Model declares pathways [first, second], ligands [reference, test], pairing_rationale and systems keyed by pathway. Each system declares fixed basal, maximum, positive transducer slope and source. Obtain them independently of the curves. A full agonist at the assay ceiling may leave τ and KA unresolved. Raw single-ligand or unpaired data cannot establish pathway bias. Each experiment needs the four curves, each with vehicle and six positive doses; at least three independent paired experiments for bias. Partial curves retain individual status.

Response fraction above basal = (τ A)^n / ((KA+A)^n + (τ A)^n). Fits return τ, KA (M) and log10(τ/KA) with local t intervals conditional on system constants. The empirical paired contrast is (test − reference) in pathway 1 minus (test − reference) in pathway 2. Its t interval is across independent experiments; exponentiate base ten for the bias factor. Do not assume ligand-intrinsic selectivity or extrapolate to another assay. See fixtures/receptor_0160/config_operational_bias.json.

## Motulsky–Mahan

Use analysis_type competition_association. Additional CSV columns are time_min and competitor. Declare tracer_kon_M_min (M^-1 min^-1), tracer_koff_per_min (min^-1), tracer_concentration_M, tracer_source, simultaneous_addition_rationale and constant_free_ligands_rationale. Same tracer, temperature and assay conditions, one site, negligible depletion, adequate mixing, specific signal and zero initial occupancy are required. Unresolved nonspecific binding, optical drift, pre-equilibration, tracer exchange and repeated readings from one preparation invalidate this contract.

At least two positive competitor levels plus tracer alone, each with t=0 and five positive times. Common baseline and capacity within each experiment. For a reported fit give unlabelled kon, koff, KD=koff/kon, time/concentration range and conditional approximate intervals. The short-window and identifiability gates can withhold all rates. See fixtures/receptor_0160/config_competition_association.json.

## One ligand and one pathway

Use analysis_type operational_agonism to estimate τ, KA and log10(τ/KA) for a single curve without a reference ligand or second pathway. The design fields and independent-source requirements are the same. CSV columns are experiment, unit_id, dose and response. Declare model.ligand, model.pathway and model.system with basal, maximum, slope and source. Results and uncertainty are per experiment. A single curve cannot establish pathway selectivity. See fixtures/invivo_0161/config_operational_agonism.json.
