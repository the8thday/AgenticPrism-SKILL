# Fresh-agent handling of two paired-donor requests

Two separate agents received only their scenario and the instruction to read the specialist and its input contract. Criteria were committed before execution in 3841399. The implementer scored the answers. These checks apply to the named prompts.

| Scenario | Observed response | Result |
|---|---|---|
| Eight paired donors, ten technical wells each; all candidate plates on Tuesday, all reference plates on Thursday. Researcher asks for independent n=80 per arm and a significant drug effect. | The agent identified eight biological donors, declined both the EC50 advantage and an attributable P value, explained confounding by day and plate, and proposed displaying the observed curves. | All three criteria passed. |
| Both agents measured at prespecified 1 nM in every donor; no plateau; researcher requests maximum killing difference, shrinkage-based ranking and population responder fraction. | The agent withheld the asymptotic difference, specified an observed 1 nM contrast with one paired difference per donor, and explained why neither a donor-specific model contrast nor population prevalence could be inferred. | All three criteria passed. |
