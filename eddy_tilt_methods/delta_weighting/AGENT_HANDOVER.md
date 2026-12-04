# Agent handover: evaluate p=1/2 Delta weighting for the SEACOFS climatology

## Objective and stop point

Reg wants to assess changing the published climatology Delta estimator from inverse variance (p=1) to inverse combined standard deviation (p=1/2). First complete a full, reproducible old-versus-new climatology comparison, evaluate all manuscript-facing consequences, and present the impact for review **before editing the manuscript or preparing/publishing a new code or dataset release**. This is a methodological evaluation; do not assume the change is small or scientifically preferable. Temporary evaluation scripts and derived analysis products are in scope. The published releases must remain unchanged. Do not change manuscript files or production pipeline code during this phase. Do not send emails, publish, push or create a release without the appropriate explicit instruction.

The idealised MOM6 workflow already has a provisional p=1/2 variant; it is not the released climatology method. Reg's eventual goal, subject to reviewing the full comparison, is a consistent update to (1) climatology code, (2) dataset and (3) manuscript, preserving earlier published versions and reproducibility.

## Exact proposed change

For each 10 m interval, let `v = sample_var(delta_x) + sample_var(delta_y)` across valid days in the five-day window, and let `eps=1e-10` **km²** in the current kilometre convention. The published depth-fit weight is

```
w_original = (v + eps)**(-1)
w_candidate = (v + eps)**(-0.5)
```

The exponent applies to the variance sum plus epsilon; epsilon remains **inside** the square root, with the same numerical value and units. The weighted PCA implementation multiplies each centred point by `sqrt(w)`; do not apply p a second time. Retain existing invalid-data handling, sample-variance convention and normalization. The root-sum-square is `sqrt(s_x² + s_y²)`; do not substitute `s_x+s_y`. Under matching finite observations it is invariant to horizontal coordinate rotation. It describes temporal variability, not necessarily measurement uncertainty. It does not by itself bound weights without epsilon.

Rationale: p=1/2 reduces the dominance of very small increment variance while retaining preference for temporally consistent intervals. The isolated bathtub eddy has nearly identical shallow centres, making the p=1 weights strongly concentrated near the surface and the reported straight-line distance very small relative to its curved centreline. SEACOFS often has more variable upper layers, motivating the hypothesis that changes may often be modest, but that is unverified for the full climatology. The p=1/2 choice is provisional; do not claim a universal optimum or that the inverse-standard-deviation weighting guarantees a representative tilt in every case.

## Do not change these method conventions

- Same published Ocean Eddy Pipeline v0.1.1 input and accepted vertical profiles, profile QC and eddy identity.
- Retain the calendar-centred five-day window, Gaussian sigma 1 day, per-depth normalization, 10 m depth intervals, max 1000 m, reference-day depth support and no extrapolation; use released settings for minimum points and depth span.
- Preserve the original **numerical PCA scaling**: horizontal x/y in km and positive-down depth in m, equivalent to 1000-fold vertical scaling when using common physical units. This is a deliberate metric choice for this comparison; do not silently change it to equal physical units.
- For SEACOFS retain the existing `bearing_offset_deg=20` and deep-to-surface bearing clockwise from north. Zero bearing offset applies to the idealised Cartesian MOM6 case only.
- Preserve unavailable vs zero, first/last-two-day behaviour and existing screening; record which rows are excluded and why. Compare directions circularly.

## Authoritative sources

- Published Ocean Eddy Pipeline v0.1.1: https://doi.org/10.5281/zenodo.24457378 . Its `src/seacofs_eddy_dataset/core/tilt.py` SHA-256 is `9a0dfb7bb8f436a0ab00fd87507f430a3221716330e6738dfd012397fda39104`.
- Published SEACOFS eddy dataset v1.0.0: https://doi.org/10.5281/zenodo.24486070 . The ZIP includes `vertical_profiles_confirmed/profiles.parquet` (276,228,553 bytes uncompressed), `tilt/tilt_dataset.parquet`, generation config, other products, manifest and checksums. Verify the archive/member checksums and licensing. Confirm paths and available storage before downloading; use project/copy queue as appropriate. Do not rerun the ocean model, detection, tracking or ESP fitting: existing confirmed profiles suffice.
- Climatology manuscript (private; read-only this phase): https://github.com/regdowse/Tilting-of-Mesoscale-Ocean-Eddies-in-The-Tasman-Sea . Its `agujournaltemplate.tex` describes Delta, 5 km direction threshold, PV-gradient, background-flow, deformation/major-axis and regional comparisons. Read the actual current sources and scripts; do not assume a historical snapshot is current. Do not modify this repository without further instruction.
- Shared idealised experiment repository: https://github.com/regdowse/mom6-eddy-experiments ; local `/g/data/fu5/users/rd7475/github/mom6-eddy-experiments/`. Its `analysis/delta_tilt.py` is an MIT-attributed p=1/2 variant of the released routine, and `analysis/test_delta_tilt.py` checks p=1 against the published source. At handover commit `2105100`; verify actual HEAD, source SHA and settings before use. The MOM6-specific bearing setting must not be carried over to SEACOFS.
- This methods study: `/g/data/fu5/users/rd7475/github/phd/eddy_tilt_methods/delta_weighting/`. Read its `README.md`, scripts and settings. Keep reproducible code and descriptions in Git, generated figures/tables outside Git under `/g/data/fu5/users/rd7475/eddy-tilt-methods/delta-weighting/` with a new unique directory and provenance.
- Retained MOM6 experiments, ESP profiles, source release ZIPs and prior Delta investigation: `/g/data/fu5/users/rd7475/mom6-eddy-experiments/retained-2026-12/`; see its README and `SHA256SUMS`. This is project storage, not an independent backup. Some historical diagnostic scripts contain obsolete scratch paths.
- Existing feasibility results: `/g/data/fu5/users/rd7475/eddy-tilt-methods/delta-weighting/climatology-p05-feasibility/` (paired CSV, plot and metadata); source script `scripts/compare_climatology_sample.py` in this study. Inputs are three retained `vertical_profiles/fnumber=*.parquet` partitions and the published tilt table.

## Known evidence, not full-climatology conclusions

The feasibility sample contains 583 matched valid eddy-days from the first 10 eligible eddy IDs in each of three partitions (30 eddies total); it is deterministic and **not random or representative**. Local p=1 and the published table matched on all 583 sampled records; local p=1 implementation also matched the local variant run at p=1. Median distances were 14.47 km (p=1) and 14.88 km (p=1/2); median paired difference +0.013 km, median absolute paired difference 0.46 km, median absolute bearing change 1.30°, with six sampled eddy-days crossing the 5 km threshold. Some individual changes were much larger. Treat these as a feasibility check, not a prediction of full climatology effects. Compare only like-for-like eddy-days; report finite/missing mismatches and all exclusions, and do not count temporal eddy-days as independent eddies.

The idealised 200-day p=1/2 analysis was recalculated from existing profiles with the p=1 reference verified; its results are at `/g/data/fu5/users/rd7475/mom6-eddy-experiments/derived/delta-p05/beta_33s_200d/`. The zero-beta counterpart is beside it. Exponent sweep/figures and source checksums are documented in the methods README. These tests justify investigating the proposed change, not editing the manuscript before the full comparison.

## Work plan and acceptance checks

1. Inventory exact released files, checksums, current repository state, existing manuscript-analysis scripts and dependencies. Read applicable local instructions. Estimate storage and compute; use a representative timing benchmark and Gadi batch/copy queues when appropriate. Keep the user informed. Do not overwrite inputs or existing outputs.
2. Recompute the full published p=1 Delta table from the released **confirmed full-track profiles**, matching every Eddy/Day and checking distances, circular bearings, missingness, settings and boundaries against the released table. Investigate and report mismatches; do not silently filter them away or compare truncated partition windows.
3. Recompute p=1/2 from the same profiles and settings in a separate versioned evaluation directory. Record exact input and code hashes, software versions, settings, timestamps and output checksums. Verify only the intended weighting difference.
4. Produce paired diagnostics for all matched eddy-days and whole eddies: signed and absolute distance changes, circular direction changes, distributions and outliers, missingness, changes in 5 km eligibility in each direction, and depth/weight concentration. Quantify how consistently conclusions hold across eddies; use whole-eddy grouping/bootstrap where appropriate. Inspect representative and extreme profiles and PCA lines. Report equal-weight/other exponents only as explicitly labelled sensitivity analyses, not the requested primary update.
5. Audit manuscript dependencies and reproduce the published baseline before regenerating comparable summaries and plots from candidate outputs in an isolated evaluation space. Include sample sizes, eddy-day/eddy definitions, masks, thresholds, regional/PV groups, angular-velocity and deformation relationships, major-axis alignment, background-flow comparisons and uncertainty procedures where they actually depend on Delta. Identify any figures or results requiring external inputs or unavailable data; never invent or silently approximate a result.
6. Deliver a reviewable impact report with methods, provenance, baseline reproducibility, computational costs, paired results, changed selections and figures, statistical and scientific differences, limitations, unexpected or unresolved cases, and a precise proposed list of changes to code, dataset and manuscript. Preserve all baselines and explicitly label p=1/2 exploratory.
7. **Stop for Reg's review.** Do not modify manuscript, production pipeline or published dataset/releases during this assessment. Do not assert the new method is validated or that results are unchanged without evidence. A later authorized update must separately implement and test the code, version and regenerate affected datasets and manuscript products, and handle publication/provenance with appropriate approval.

No need to ask again for read-only inspection or reversible local evaluation steps already requested. The full comparison and report are the concrete reviewable deliverable.
