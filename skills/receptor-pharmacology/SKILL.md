---
name: receptor-pharmacology
description: Analyze functional Schild/Gaddum shifts, Black–Leff operational agonism and paired pathway bias, or Motulsky–Mahan competition association with independently measured tracer kinetics.
---

Confirm the endpoint, agonist and antagonist, linear molar units, equilibrium timing, common response scale, plausible parallel rightward shifts, and independent preparations. For new data follow the user's selected analysis or discussion mode. The [input contract](references/schild.md) and development fixture define the supported design.

1. Request individual endpoint measurements, vehicle control and at least three positive antagonist levels. Each independent preparation contributes one row per experiment. Repeated doses on the same tissue, repeat reads, technical replicates and concentration means with SEM do not provide independent rows. Never relabel or generate units to pass the gate.
2. Record the slope rationale before fitting. Use free for an empirical Schild slope. Use fixed_one only with independent prior justification. A free interval containing one cannot justify switching the analysis or establish competitive antagonism.
3. Run the development runtime using `agentic-prism analyze --config CONFIG --output NEW`, then `agentic-prism verify --run NEW`. Use saved facts for reported estimates, units, interval method and reasons to withhold. `render` uses saved observations and predictions.
4. pA2 describes a twofold rightward shift. Interpret pKB only with independent evidence of reversible equilibrium competition and a justified unit slope. Never use an audit estimate from a withheld, nonparallel, poorly supported or extrapolated fit as a reportable pA2, binding affinity or clinical endpoint.

For operational agonism, pathway bias or unlabelled competition-association rates, read the [two additional contracts](references/operational-and-competition.md). Establish the fixed system or tracer inputs from same-condition evidence. Withhold bias if a paired component is missing or a component curve is unidentified. Decline to borrow kinetics from a different tracer or temperature. Preserve unresolved short-window rates as withheld.
