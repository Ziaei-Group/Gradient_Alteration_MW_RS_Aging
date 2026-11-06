# Connectivity gradients across resting-state and movie-watching fMRI

MATLAB analysis of functional-connectivity gradients, gradient metrics, and
associations with age, cognition, participation coefficients, and segregation.

`connectivity_gradients.m` is the canonical, reviewable source.
`connectivity_gradients_live.mlx` contains the same analysis without saved outputs.
The `functions/` directory contains the custom helpers used by the script.

## Requirements

- MATLAB R2023b or later, with Statistics and Machine Learning Toolbox.
- BrainSpace, including when loading cached `GradientMaps` objects.
- npy-matlab when computing gradients from `.npy` connectivity matrices.

External dependencies are not bundled. Add them to the MATLAB path, or set
`BRAINSPACE_DIR` and `NPY_MATLAB_DIR` before running the script.

## Private inputs

Set `GRADIENT_DATA_DIR` to a private input directory. If unset, the script uses
`data_local/` beside the source file. This directory is ignored by Git.

```text
data_local/
  behavior.csv
  structural_covariates.mat
  network_labels.mat
  cache/fd30/gm.mat
  auxiliary/pc_fd30.mat
  auxiliary/seg_fd30.mat
  auxiliary/meanFC_fd30.mat
  fc/rest/*.npy
  fc/movie/*.npy
```

- `behavior.csv`: numeric columns `Age`, `Gender`, `income`, `BMI`, `Edu`,
  `rs_fdpower`, `mv_fdpower`, `Order_rs`, `Order_mv`, `Cattle`, `Priming`,
  `Recog`, and `Recall`. `Cattle` retains the original input-field spelling.
- `structural_covariates.mat`: table `T`, including `TIV`. Its rows must already
  match the behavioral table, and its variable names must not duplicate the
  behavioral columns. Verify participant alignment privately before export.
- `network_labels.mat`: 1000-element vector `netindex1000`, with labels 1–7.
- `gm.mat`: `gm_rs` and `gm_mv`, with `aligned` and `lambda` cell arrays in
  filtered participant order. At least 10 aligned components are needed.
- Participation and segregation files: column vectors `pc_rs`, `pc_mv`,
  `Seg_rs`, and `Seg_mv`, each in filtered participant order.
- `meanFC_fd30.mat`: vector `meanFC`, ordered as resting-state participants,
  then movie-watching participants. Needed only when using a gradient cache.
- `.npy` files: symmetric, finite, 1000-by-1000 raw correlation matrices.
  `Order_rs` and `Order_mv` are one-based indices into the corresponding MATLAB
  `dir('*.npy')` listing. Verify that listing against participant IDs privately.

`fd30` corresponds to a motion threshold of 0.30. Changing `hd_screen` selects
the matching cache and auxiliary filenames. Counts can be checked in code;
participant identity and ordering cannot be inferred from counts alone.

## Run

Configure the environment in MATLAB, then run either source format:

```matlab
setenv('GRADIENT_DATA_DIR', fullfile(pwd, 'data_local'));
% Add external toolboxes to the MATLAB path before running.
run('connectivity_gradients.m');
```

The defaults reuse cached gradients (`grad_cal = 0`) and disable data exports
(`write_table_for_r = 0`). Set `grad_cal = 1` to compute gradients from FC inputs.
Results are written under `results/fd30/`; the caller's working directory is
unchanged. Cached objects must be compatible with the installed BrainSpace.
The retained pipeline analyzes three metric components (`g_temp = 3`).

## Analysis conventions retained from the original

- Normalized-angle kernel, diffusion maps, 30 components, and Procrustes alignment.
- Separate reference gradients for the two states. Components across states are
  therefore not guaranteed to share ordering or orientation.
- Younger participants are under 30; older participants are over 60.
- Income and BMI are mean-imputed. Other missing data use complete cases in
  partial correlations. Confirm the original `9999` outcome code in your data.
- The former top-10% helper actually used the largest **20%** of lower-triangle
  values. The 20% calculation is retained and explicitly named.
- Infinite Fisher-z values, including perfect off-diagonal correlations, are
  replaced with zero as in the original. Review this choice for new datasets.
- Group-average plots reverse components 1 and 3. Network-mean exports retain
  the original reversals of components 1 and 2. These distinct conventions are
  preserved, not reconciled; inspect orientation before interpreting signs.
- Network paired tests use capped Bonferroni adjustment across 21 tests.
  Behavioral tables retain their original separate BH correction families.
- Histogram KS tests compare ROI-level summaries. Spatial dependence is not
  addressed by those tests; the script does not add an unrequested spin test.
- The script prepares downstream GAM tables; it does not fit GAMs.

## Public sharing

This release contains code and documentation only. It excludes participant
data, derived tables, figures, saved Live Script outputs, personal paths, and
author metadata. Keep private data and output directories outside commits.
The ignore file helps prevent accidental additions but does not anonymize data
created by running the script. Do not force-add private files.

See `CHANGELOG.md` for corrections. No software license is assigned in this
release; choose an appropriate license before distributing it as open source.
