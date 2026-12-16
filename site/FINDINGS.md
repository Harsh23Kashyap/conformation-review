# Four structures to review: a ConforMix shortlist study

A bounded application study related to Richman, Karaguesian, Suomivuori and Dror's **Unlocking hidden biomolecular conformational landscapes in diffusion models at inference time** (ConforMix). This is actual Boltz/ConforMix sampling on three released protein systems, not a synthetic landscape, a full paper reproduction or a new generative model.

## The question

When a researcher can inspect only four structures from a fixed pool, does a reference-blind diversity shortlist recover the two experimental reference states better than a confidence-ranked shortlist?

We fixed the three shortest domain-motion sequences before generation: P67701 (138 residues), P03047 (147) and P0DP23 (148). Each has two fixed seeds, 16 default and 16 guided candidates per seed, plus one separate default reference per system: **192 candidate structures and three generation references**. Real downloaded MSAs, checkpoint, reference mappings and seeds were frozen. Sampling used 200 steps, three recycles, MPS float 32 and original guided equations. No scientific source kernels or checkpoint were changed. Every planned amended-collection stage completed.

## Primary result

After the released geometry gate, greedy diversity selection lowered the mean worst-reference error from **1.119204** to **1.001159**, in units of the distance between the two experimental references. The registered diversity-minus-confidence contrast was **−0.118045**: three cohort wins, three ties, no losses. Both policies selected four structures from the same eligible pool. Diversity first picked the highest-confidence structure; reference coordinates were used only after selection.

| System | Seed replicate | Eligible / 16 | Confidence error | Diversity error | Random error |
|---|---:|---:|---:|---:|---:|
| P67701 | 0 | 15 | 1.7251 | 1.6819 | 1.6752 |
| P67701 | 1 | 16 | 1.7220 | 1.5666 | 1.5507 |
| P03047 | 0 | 16 | 1.0092 | 1.0092 | 0.9385 |
| P03047 | 1 | 16 | 0.9279 | 0.4183 | 0.4183 |
| P0DP23 | 0 | 14 | 0.5555 | 0.5555 | 0.6807 |
| P0DP23 | 1 | 14 | 0.7755 | 0.7755 | 0.7495 |

The metric aligns Cα coordinates independently to each experimental reference, finds the closest selected structure for each reference, takes the worse distance and divides by the reference-pair RMSD. Lower is better; an error at most 0.5 meets the study's dual-state coverage criterion. Different selected structures may cover the two states.

Diversity covered both states in **1/6** primary cohorts versus **0/6** for confidence. The fixed random control also covered **1/6**, with aggregate error **1.002152**, almost the same as diversity. The evidence supports checking selection sensitivity under a review budget; it does **not** establish that diversity beats a strong random control or that generated conformations are generally better.

## Quality gates and secondary evidence

All 192 candidates had complete finite coordinates, confidence and pLDDT evidence. The released geometry filter retained 186/192; the additional relative regional-pLDDT sensitivity retained 184/192. Main guided cohorts retained 91/96, so none had a four-structure budget shortfall. The regional-pLDDT sensitivity left the primary aggregate unchanged.

Using the entire eligible pool, both default P0DP23 cohorts met dual-state coverage while their guided counterparts did not. Only one guided P03047 cohort met coverage. Default/guided candidate counts match, but generation compute does not: guided sampling includes its own internal default cache pass and particle-guidance work. We make no equal-time sampling-efficiency claim.

There are 24 guided batches, not 96 independent ESS trajectories. The writer repeats a shared 201-value effective-sample-size trace in each of the four particles' confidence files. The independent supplement checked those copies agree. Across 4,800 nonterminal trace positions,1,394 were below the configured 4/3 resampling threshold. These are threshold observations, not an ancestry reconstruction. The source computes ancestry internally but does not propagate it into saved writer outputs; **lineage diagnostics remain unavailable**. No rerun or added instrumentation was used to fill that gap. ESS alone does not certify independent particles or equilibrium sampling.

## Validation

The first analysis remains immutable. A separate checker used Horn's quaternion eigenvalue formulation instead of the selector's SVD/Kabsch rotation, imported no selector code, reproduced all 24 policy comparisons and matched primary error within numerical precision (maximum difference 5.33e−15). A supplementary evidence audit reparsed all 192 structures, checked sequence/coordinates/confidence and pLDDT from their saved files, independently checked every relative-window gate, reference distances, dual-coverage labels and selected confidence means, and checked 24 shared ESS batches. The released physicality flags were treated as inputs; an independent all-atom physical-validity implementation or experimental validation was not performed.

Every 162-path amended freeze hash was checked unchanged before analysis. Original failed-attempt evidence is preserved separately: an earlier callback configuration collected four rather than 16 default candidates and stopped at its count guard. The prospective amendment corrected the reused model's diffusion_samples setting, passed a separate technical count test and recollected in a separate directory. No scientific outcome was inspected to choose that correction. A reduced-step technical attempt had separately failed at the source's hardcoded 200-step assumption; full 200-step sampling was frozen before the scientific attempts.

## Application and limits

The review desk compares all three systems, both seeds, default/guided pools and both eligibility gates. It displays actual Cα coordinates and experimental references, the saved confidence and reference distances, the four selected IDs and source-bound exports. Camera rotation is a rigid view change, **not a molecular trajectory**. A Cα trace is not a full atomistic or stereochemical validation.

These are three selected short proteins with two seeds each. They are not six independent proteins or 192 independent biological experiments. No population confidence interval, free-energy estimate, kinetics claim, measured binding result or general model-improvement conclusion is justified. Source physicality gates do not check all bond/angle or biological plausibility constraints. Reference mappings use 137/141/143 exact shared residues and can change normalized distances relative to other mappings. All reference IDs, masks and saved coordinates are retained.
