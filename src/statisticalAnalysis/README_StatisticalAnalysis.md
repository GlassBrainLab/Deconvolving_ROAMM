# Statistical analysis (`src/statisticalAnalysis/`)

MATLAB helpers for group-level tests on fixation-related potentials (FRPs) and nested-model likelihood-ratio tests (LRT) between unfold GLMs.

Two main workflows:

| Workflow | Entry point | Input | Output |
|----------|-------------|-------|--------|
| FRP component / ROI stats | `FRP_statistical_analysis` / `_grouped` | `all_subjects_results` + `chanlocs` | `.mat`, CSV, text summary under `statisticalAnalysis/` |
| Nested unfold model LRT | `run_unfold_nested_model_lrt` | per-subject continuous EEG + base/complex unfold `.set` | channel × time LRT maps (+ optional `.mat`) |

## Recommended usage order

```
all_subjects_results.mat  (+ chanlocs from any subject .set)
    → FRP_statistical_analysis            (broad ROI set + MAD outlier removal)
    → FRP_statistical_analysis_grouped    (literature ROIs + component topomaps)

Data/s*/eeg/base_model/*_all.set
Data/s*/eeg/unfold_analysis/*_unfolded*.set
    → run_unfold_nested_model_lrt         (epoched residual SSE → group LRT + FDR)
```

```matlab
addpath(genpath('src'));
load('all_subjects_results.mat');
EEG = pop_loadset('filename', 's10014_all.set', ...
    'filepath', 'Data/s10014/eeg/unfold_analysis');

results = FRP_statistical_analysis(all_subjects_results, EEG.chanlocs);
results_roi = FRP_statistical_analysis_grouped(all_subjects_results, EEG.chanlocs);

lrt_group = run_unfold_nested_model_lrt('/path/to/Data', 'EpochWindow', [-0.4 0.8]);
```

Run from the **repository root** so relative save folders (`statisticalAnalysis/`) land where you expect.

## Function reference

### FRP statistics

| Function | Role |
|----------|------|
| `FRP_statistical_analysis` | **Primary** — ROI × component t-tests on MW − on-task difference; MAD outlier removal; FDR; CSV + summary |
| `FRP_statistical_analysis_grouped` | Literature ROIs (posterior / central / parietal); component topomaps; FDR matrix CSV |
| `analyze_by_groups` | Standalone ROI × component tests (helper; not required by the mains above) |
| `analyze_per_channel` | Per-channel × component t-tests with FDR across channels |
| `filter_significant_groups` | Keep ROIs with FDR < 0.05 or mean \|effect\| > 0.1 µV |
| `average_across_groups` | Pool filtered ROI results across groups per component |
| `export_results_to_csv` | Write `grouped_results.csv` (+ related tables) from an `FRP_statistical_analysis` results struct |
| `generate_summary_report` | Write `FRP_statistical_summary.txt` |

### Nested-model LRT

| Function | Role |
|----------|------|
| `run_unfold_nested_model_lrt` | **Primary** — end-to-end group LRT via epoched residual SSE |
| `compare_unfold_models_lrt` | Mass-univariate LRT from log-likelihood or SSE grids + BH-FDR |
| `lrt_resolve_subject_files` | Locate continuous EEG and base/complex unfold `.set` paths |
| `lrt_get_unfold_struct` | Normalize access to `EEG.unfold` / `EEG.ufresult` |
| `lrt_predict_continuous_from_unfold` | Continuous prediction (`uf_predictContinuous` or `Xdc * beta_dc`) |
| `lrt_find_valid_fs_event_indices` | FS events inside valid reading pages (condition 10 → 30/40/5) |
| `lrt_epoch_continuous_residuals` | Epoch continuous residuals at those FS events |
| `lrt_sse_from_epoched_data` | Per-channel/time sum of squared residuals across trials |

## FRP component / ROI analysis

### What is tested

For each subject, difference waveforms `y_mw − y_nomw` are averaged over a component time window and over channels in an ROI. Across subjects, a two-tailed t-test against zero is run. FDR (Benjamini–Hochberg via `mafdr`) corrects across all ROI × component tests.

`FRP_statistical_analysis` also removes MAD outliers (`isoutlier(..., 'median')`) within each ROI × component before the t-test.

### Default component windows

**`FRP_statistical_analysis`**

| Name | Window (s) |
|------|------------|
| P1 | 0.08–0.12 |
| N1 | 0.13–0.20 |
| P2 | 0.20–0.25 |
| N2 | 0.25–0.30 |
| P3 | 0.30–0.50 |
| Late | 0.50–0.80 |

**`FRP_statistical_analysis_grouped`** (aligned with FRP visualization defaults)

| Name | Window (s) |
|------|------------|
| P1_Lambda | 0.06–0.12 |
| N1 | 0.12–0.20 |
| P2 | 0.20–0.30 |
| P3 | 0.30–0.50 |
| Late | 0.50–0.80 |

Pass a custom cell array `{'Name', [t0 t1]; ...}` as the third argument to override.

### Default ROIs

**`FRP_statistical_analysis`:** Central, Left/Right Temporal, Left/Right Parieto-Temporal, Parietal, Parieto-Occipital, Occipital.

**`FRP_statistical_analysis_grouped`:**

| ROI | Channels (approx.) | Typical focus |
|-----|--------------------|---------------|
| Posterior_ROI | PO\*, O\*, Iz, POz | P1 / N1 |
| Central_ROI | C\*, FC\*, FCz | P2 / vigilance |
| Parietal_ROI | P\*, CPz, CP5/6 | P3 / Late |

Edit the `channel_groups` cell arrays at the top of each file to change ROIs.

### Outputs (`FRP_statistical_analysis`)

Written under `./statisticalAnalysis/` (created if missing):

| File | Contents |
|------|----------|
| `FRP_statistical_results.mat` | Full `results` struct (`grouped_results`, windows, `n` subjects) |
| `FRP_statistical_summary.txt` | Human-readable significance summary |
| `grouped_results.csv` | Mean, SEM, p, FDR-p, t, df per ROI × component |
| `data_matrix_*.csv` | Subject × component matrices per ROI (when exported) |

`FRP_statistical_analysis_grouped` additionally writes `FRP_FDR_PValues_Matrix.csv`, `FRP_Mean_Differences.csv`, and a component topomap figure (`FRP_Component_Topomaps.png` when `save_dir` is set).

Example results from prior runs also live under repo-level `statisticalAnalysisResults/` — that folder is a convenience snapshot, not what the scripts write by default.

### Helper chain (optional post-processing)

```matlab
filtered = filter_significant_groups(results.grouped_results);
averaged = average_across_groups(filtered, results.component_windows);
```

`analyze_per_channel` / `analyze_by_groups` are useful when you already have a `[subjects × channels × time]` difference tensor and want channel- or ROI-level tests without going through the main wrappers.

## Nested-model LRT

### Idea

Compare a **restricted** unfold GLM (e.g. `y ~ 1 + is_mw`) to a **larger** nested model (e.g. MW + oculomotor splines) at every channel and deconvolution time. Under Gaussian errors, the LRT uses residual sums of squares: (I would recommend expirementing with the models and testing them using statistical pipeline)

\[
D = N \bigl(\log\mathrm{SSE}_{\mathrm{base}} - \log\mathrm{SSE}_{\mathrm{complex}}\bigr)
\]

with FDR across channel × time.

### `run_unfold_nested_model_lrt(data_path, ...)`

Per subject:

1. Load continuous EEG `Y` from `eeg/base_model/<subj>_all.set` (fallback: unfold subdir)
2. Load uncondensed base and complex `*_unfolded*.set` from `eeg/unfold_analysis/`
3. Predict \(\hat Y\) for each model; residuals \(\varepsilon = Y - \hat Y\)
4. Epoch residuals at valid reading fixations (`FS`), default `[-0.4, 0.8]` s
5. Accumulate SSE across trials; sum across subjects
6. Call `compare_unfold_models_lrt` with `'Metric','sse'`

```matlab
lrt_group = run_unfold_nested_model_lrt('/path/to/Data', ...
    'EpochWindow', [-0.4 0.8], ...
    'OutputFile', 'statisticalAnalysis/nested_model_lrt_results.mat');
```

**Useful name-value options**

| Option | Default | Meaning |
|--------|---------|---------|
| `EpochWindow` | `[-0.4 0.8]` | Residual epoch limits (s) |
| `ContinuousSubdir` | `'base_model'` | Folder under `eeg/` for continuous data |
| `UnfoldSubdir` | `'unfold_analysis'` | Folder for unfold `.set` files |
| `BaseModelPattern` | `'%s_all_unfolded_1_plus_is_mw.set'` | Restricted model filename |
| `ComplexModelPattern` | `'%s_all_unfolded_1_plus_spl_ampdeg_5_plus_spl_dt_onset_5.set'` | Larger model |
| `SkipSubjects` | `{'s10052'}` | Subjects to skip |
| `DfDiff` | auto from `Xdc` columns | Extra parameters in complex model |
| `FilterReadingPages` | `true` | Only FS inside page start→end windows |
| `OutputFile` | `''` | Optional path to save `lrt_group` |

**Output fields:** `D_statistic`, `p_uncorrected`, `p_fdr`, `significant_mask`, `time`, `chanlocs`, `df_diff`, `n_trials_total`, `sse_base_total`, `sse_complex_total`, `subject_log`.

### `compare_unfold_models_lrt(base_stats, complex_stats, df_diff, ...)`

Lower-level API if you already have `[channels × time]` log-likelihood or SSE matrices:

```matlab
lrt = compare_unfold_models_lrt(sse_base, sse_complex, df_diff, ...
    'Metric', 'sse', 'n_obs', n_trials);
imagesc(lrt.p_fdr);
```

Supports `'Metric','loglikelihood'` (default) or `'sse'` (requires `'n_obs'`).

### Data layout for LRT

```
Data/s10014/eeg/
  base_model/          s10014_all.set              (continuous Y)
  unfold_analysis/     s10014_all_unfolded_*.set   (uncondensed fits with Xdc, beta_dc)
```

Filename patterns and search tokens are configurable; if exact names are missing, `lrt_resolve_subject_files` searches for `*unfolded*` files matching base/complex tokens.

## Dependencies

- **[EEGLAB](https://sccn.ucsd.edu/eeglab/download.php)** — load `.set`, `pop_epoch`, `topoplot` (grouped FRP maps)
- **[unfold](https://github.com/unfoldtoolbox/unfold)** — preferred for `uf_predictContinuous` in the LRT path (manual `Xdc * beta_dc` fallback exists)
- **Statistics and Machine Learning Toolbox** — `ttest`, `mafdr`, `isoutlier`; LRT uses `chi2cdf`

```matlab
addpath(genpath('src'));
addpath('/path/to/eeglab');
addpath('/path/to/unfold-main');
```

## Notes

- Difference polarity is **MW − on-task** (`y_mw − y_nomw`).
- FDR threshold throughout is **q < 0.05**.
- Subject **`s10052`** is skipped by default in the LRT pipeline (same as `run_all_unfold`).
- Uncondensed unfold fits are required for LRT prediction (`beta_dc` + `Xdc`); condensed-only `.set` files are not enough.
- For FRP figure generation after stats, see [`../visualizationFunctions/README_Visualization.md`](../visualizationFunctions/README_Visualization.md). For building `all_subjects_results`, see [`../unfoldAnalysis/README_Unfold.md`](../unfoldAnalysis/README_Unfold.md).
