# ConforMix — source reading and feasibility

Read on16December2026. Main proceedings PDF21pages/1228layoutlines and supplement23pages/2006layoutlines read to EOF. Figures1–5 and S1–S11 visually inspected in26 rendered pages; dense PCA panels reviewed qualitatively, not digitized. Source hashes and exact reading coverage are in READING_PROGRESS.json. No author results have been reproduced yet.

## What the source establishes

Inference-time twisted sequential Monte Carlo conditions a pretrained structural diffusion model. RMSD-guided exploration masks secondary-structure elements to avoid only moving flexible loops. The filter compares each10-residue pLDDT window to default prediction and checks clashes. These are distinct from free-energy estimation: MBAR combines overlapping conditional ensembles; correct reconstruction requires accurate conditional samples and overlap. The source explicitly warns about finite-particle approximation error, model-landscape error and statistical uncertainty.

Domain motion38, membrane transport15, cryptic pockets31 in main table, fold switching15. The supplement describes33 cryptic proteins and one unavailable region definition, which alone does not reconcile the final31; do not invent a resolution. ConforMix improves alternate-state coverage in the first three tasks but not fold switching. Default and guided samples may align to a transition direction without covering both endpoints. PCA alignment is therefore insufficient as a coverage claim. BioEmu and Boltz have different training information; the comparison is qualified in the source.

TableS2 reports bond-length outliers0.00296default vs0.0912filteredConforMix; angle outliers0.000214 vs0.0142. These are pooled bonds/angles across samples, not protein failure fractions. The source calls most structures usable, but our review must retain the actual rates rather than calling the filtering a full physical-validity guarantee.

Free-energy task uses trp-cage-helix, reference-based RMSD, centers2.0–8.5Å every0.5Å,60samples/center and approximately5-step denoised estimates. Figure5uses90% bootstrap bands from50bootstraps, distinct from95% coverage bands elsewhere. Main Figure3 caption/text differ on dppA first-PC variance94%/96%; do not treat either as our measurement. Section4.1 runtime approximately3x; supplement benchmark A40GPU and research cluster8A40s, not Mac timing.

## Released code and data

Repository https://github.com/drorlab/conformix pinned d0fd34cb2e967e1ec5cd826afe2ad38d9fe33e05, MIT DrorLab2025. Root README and LICENSE read to EOF. Full run_conformixrmsd_boltz.py read; pyproject dependencies inspected. The root README examples use underscore options while the actual argparse script declares hyphenated options. The parser exposes accelerator cpu/gpu; CPU feasibility is not disproved just because original measurements used GPUs. No model imported or executed yet. No entire-repository code-review claim.

Released CSVs provide reference pairs and sequences. Full generated ensembles are not tracked as research results; main checklist says large generated data available upon request. No request was sent. Local disk18GiB at preflight; model size and dependencies need checking before download. Preserve existing environments; use isolated environment and a bounded prospective run.

## Next required work

Inspect loader/checkpoint/download behavior and CPU/MPS paths; acquire reference inputs and verify their license; define a substantive paired experiment with both physical quality and alternate-state coverage, at equal sample/compute budgets where appropriate. Freeze exact inputs, controls, inclusion/exclusion, primary outcome, seeds and stop conditions before collecting outcomes. If full sampling cannot run locally, document the concrete limitation and keep that reproduction incomplete; do not substitute a synthetic landscape and label it a protein replication. Build the useful review application only from actual saved measurements.
