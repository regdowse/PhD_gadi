# Delta tilt: depth-weight sensitivity

This is a methods investigation shared by the SEACOFS climatology and idealised MOM6 eddy study. Its initial question is whether weaker dependence on the temporal variance of depth increments can produce a representative Delta axis for the isolated beta-plane eddy, while keeping the original five-day reconstruction and PCA scaling. The appropriate exponent is **not yet selected**. Diagnostic outcomes are not validated replacements for the published method, and appearance of agreement with fitted ESP centres alone is not independent truth.

## Published reference and inputs

- Reference: Ocean Eddy Pipeline v0.1.1, DOI `10.5281/zenodo.24457378`, `src/seacofs_eddy_dataset/core/tilt.py` SHA-256 `9a0dfb7bb8f436a0ab00fd87507f430a3221716330e6738dfd012397fda39104`.
- Experiment: 200-day nonzero-beta MOM6 eddy, UUID `e8d342e6-2723-42fd-84b4-e882a1442537`; model and ESP provenance in `https://github.com/regdowse/mom6-eddy-experiments` and the retained archive.
- Retained files: `/g/data/fu5/users/rd7475/mom6-eddy-experiments/retained-2026-12/`. This is a project-storage copy, not an independent backup. The copy job compared files to their sources and created `SHA256SUMS`.
- Inputs in `analysis/results-beta_33s_90d-continuous-fixed/` below that directory: `profiles.csv` SHA-256 `6683f65f939aae254635636a20e021c8a24fb1d60eb645ce5ab50758686f5c53`; `delta_tilt.csv` SHA-256 `380841c63f07a7476792c763369560205bbc0e1eb56b970f6a568280cf62fa3e`.
- Earlier exploratory tables, figures, scripts and small climatology sample are retained in `analysis/delta-audit/` below that directory. Some earlier scripts use scratch paths and should be treated as a research record, not portable production code.

## Bathtub sweep

`scripts/power_sweep.py` reproduces the previous exploratory sweep with weights `w=(var(dx)+var(dy)+epsilon)^(-p)` and settings in `settings/bathtub.json`. It retains the published 5-day Gaussian mean, reference-day support, 10 m interpolation intervals, 1000 m limit, unweighted sample variance, epsilon `1e-10` in km², and mixed numerical PCA coordinates `(x_km, y_km, depth_m)`. It uses zero bearing offset for Cartesian MOM6. Shallow-weight fraction is the fraction of summed weights above 200 m, not a direct measurement of fitted-slope influence. Bearings describe deep to shallow, and are unreliable for near-zero displacement.

The script checks that p=1 reproduces the retained published estimates for every calculated day before writing output. It writes a CSV, two plots and metadata (input and script SHA-256, settings and environment versions) to a **new** output directory. It is purpose-built for this complete 200-day profile record; its selected-day plots assume days 30, 60, 120, 180 and 197 exist. It is not a general-purpose replacement for the pipeline. Requirements: Python, NumPy, pandas and Matplotlib.

From this directory on Gadi:

```bash
module load python3/3.11.7
python scripts/power_sweep.py \
  --profiles /g/data/fu5/users/rd7475/mom6-eddy-experiments/retained-2026-12/analysis/results-beta_33s_90d-continuous-fixed/profiles.csv \
  --reference /g/data/fu5/users/rd7475/mom6-eddy-experiments/retained-2026-12/analysis/results-beta_33s_90d-continuous-fixed/delta_tilt.csv \
  --output /scratch/fu5/rd7475/tmp/my-delta-sweep
```

Use a suitable environment with the listed dependencies. The exploratory environment previously used was `/scratch/fu5/rd7475/tmp/esp-release-audit/venv` and can be purged; it is not a durable dependency. Export or retain useful result directories on `/g/data`, rather than relying on scratch. `settings/bathtub.json` allows explicit powers and epsilon; changing epsilon or horizontal units changes the estimator and must be recorded and independently justified.

The initial regenerated results reproduce the published estimator on all 196 complete-window days. In this one eddy, reducing the power substantially changes fitted distance and shallow-weight concentration; this is not by itself a rationale for a universal exponent. Next work: assess sensitivity across this eddy's time evolution, fit residuals and sensitivity to supported depth range; check independent centre definitions and controlled profiles, then evaluate representative SEACOFS profiles before proposing a method or manuscript change.

## Regenerated figures

The following figures were generated from the retained 200-day profiles with the settings above. Each line fit uses the same five-day centreline and retains the fitted intercept; the reconstruction is placed relative to the reference-day shallow centre for visual comparison. The first and last two days have no complete five-day window.

- [`figures/bathtub-200day/bathtub_weight_power_fits.png`](figures/bathtub-200day/bathtub_weight_power_fits.png): fitted lines for p=1, 1/2, 1/3, 1/4 and 0 on four days.
- [`figures/bathtub-200day/bathtub_p_sweep_selected.png`](figures/bathtub-200day/bathtub_p_sweep_selected.png): distance, direction and upper-200 m weight fraction across p on five selected days.
- [`figures/bathtub-200day/bathtub_p_sweep_time.png`](figures/bathtub-200day/bathtub_p_sweep_time.png): the same diagnostics through time. Bearings at very small displacement are unstable, even where plotted.
- `figures/bathtub-200day/bathtub_power_sweep.csv` and `metadata.json`: numerical data and source checksums for the figures.

To regenerate without replacing these files, use a new `--output` directory with `scripts/power_sweep.py` as above, and then run:

```bash
python scripts/plot_power_fits.py \
  --profiles /g/data/fu5/users/rd7475/mom6-eddy-experiments/retained-2026-12/analysis/results-beta_33s_90d-continuous-fixed/profiles.csv \
  --sweep /scratch/fu5/rd7475/tmp/my-delta-sweep/bathtub_power_sweep.csv \
  --output /scratch/fu5/rd7475/tmp/my-delta-sweep/bathtub_weight_power_fits.png
```

The previous unit-scaling, weight-profile and climatology-sample figures are preserved in the retained `analysis/delta-audit/` research record described above; their original scripts have not all been made portable yet.
