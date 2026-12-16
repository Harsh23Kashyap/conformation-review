# Conformation Review

[Interactive review desk](https://harsh23kashyap.github.io/conformation-review/) · [Findings](FINDINGS.md) · [Frozen amended protocol](attempt-2/PROTOCOL.md)

A reference-blind four-structure shortlist study using actual pinned Boltz/ConforMix generation. Related work: Richman, Karaguesian, Suomivuori and Dror, [Unlocking hidden biomolecular conformational landscapes in diffusion models at inference time](https://papers.nips.cc/paper_files/paper/2025/hash/f501955a5d98997ea4cc622089cba7ca-Abstract-Conference.html). The complete main paper and supplement were read; historical reading and feasibility records are preserved in SOURCE_READING.md and READING_PROGRESS.json.

Three released short protein systems, two seeds each, 192 candidates plus three generation references. Diversity selection lowered mean worst-reference error from 1.119204 to 1.001159; the fixed random control was 1.002152. Dual-state coverage was 0/6 confidence, 1/6 diversity and1/6 random. This supports investigating review-budget sensitivity; it does not show general biological improvement or an advantage over a strong random control. The original paper's broader ensemble/free-energy experiments were not reproduced.

## Evidence

- `attempt-2/results/`: every emitted amended-collection file, including 195CIFs, confidence/pLDDT, shared ESS traces and execution receipt.
- `attempt-2/analysis/`: retained first analysis and separate supplementary evidence audit.
- `first-results/`: original failed count-guard attempt, excluded from amended analysis.
- `STUDY_FREEZE_V2.json`: 162 prospective input hashes, including private checkpoint/source paths. `SCIENTIFIC_SEAL_V2.json`: 910 saved-output/analysis/receipt hashes.
- `qa/independent-validation-v2.json`: separate quaternion-based selection/metric check. Supplementary evidence reparses all 192 structures and checks all 24 shared ESS batches. No independent all-atom physicality implementation is claimed.

The source computes ancestry indices but does not emit them through its writer. They remain unavailable; ESS is not used to fabricate lineage or sample independence. Default and guided compute differ, including internal guided cache passes. No equal-walltime comparison is claimed.

## Check the saved release

Python3 standard library and Node suffice; no model download or GPU is needed:

```sh
python3 scripts/check_saved.py
node --check site/app.js
python3 scripts/build_site.py
python3 -m http.server 4734 --directory _site
```

The checker verifies all scientific seals, available frozen files, exact metadata/cohort projections, every pairwise distance in the rigid visual projections, and reference-A alignment. Private upstream/checkpoint paths are explicitly absent, not silently treated as checked. Publication CI performs these saved-evidence checks; it does not rerun model inference.

## Reproduce the full sampling on an Apple MPS machine

Use a separate clone, Python3.11, sufficient memory and at least 12GiB free disk before setup. Model/CCD downloads total about 3.94GB, before dependencies. The original complete collection took about 1.24hours on this machine; this is a receipt, not a general runtime prediction or performance benchmark. Source code and model are fetched separately; no checkpoint or virtual environment is redistributed.

```sh
python3.11 -m venv .venv
.venv/bin/python -m pip install --upgrade pip
git clone https://github.com/drorlab/conformix upstream
git -C upstream checkout d0fd34cb2e967e1ec5cd826afe2ad38d9fe33e05
.venv/bin/python -m pip install -c qa/resolved-constraints.txt ./upstream/conformix_boltz
.venv/bin/python qa/check_installed_source.py
.venv/bin/python qa/download_model.py
mkdir reproduction-reference
mv attempt-2/results reproduction-reference/
mv attempt-2/analysis reproduction-reference/
mv qa/independent-validation-v2.json reproduction-reference/
.venv/bin/python study/collect_v2.py
.venv/bin/python study/analyze_v2.py
.venv/bin/python study/validate_v2.py
.venv/bin/python study/audit_secondary_v2.py
```

The three frozen real MSAs and six experimental reference CIFs are included, so no new MSA-server request is needed. The collector checks all frozen files, installed upstream source and committed Git blobs, requires MPS, and refuses an existing attempt-2/results directory. It uses the prospective sample-count correction; it does not resume the original failed attempt. Do not alter source/checkpoints or fallback to another device while calling it the same protocol. Platform/package availability or nondeterministic differences can prevent an identical run; report them rather than overwriting the saved reference or tuning seeds.

Keep the published scientific seal and reference evidence unchanged. New outputs are a separate reproduction and may not satisfy the historical output seal. Analysis refuses an existing directory; the independent checker refuses to overwrite its first receipt. The source license is retained in CONFORMIX_LICENSE.txt; references are attributed to their RCSB IDs and source-download receipts.

## Application

Choose system, seed, pool, gate and shortlist policy. Inspect any saved Cα trace, overlay either experimental reference, rotate the camera and follow its source CIF. The display uses rigid alignment to reference A and matched Cα atoms; errors independently align to each reference. Camera motion is not a trajectory or an atomistic validation. Compare the actual shared guidance ESS trace and export a source-bound shortlist with a local note.

Native desktop/390px phone checks covered representative selectors, candidate inspection, notes and downloads. Download events were observed but file contents were unavailable. Spoken-reader output, OS motion emulation, exhaustive 24cohort interaction coverage, all-atom validity and performance scores remain unclaimed. See qa/UI_REVIEW.json.
