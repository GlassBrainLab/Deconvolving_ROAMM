# Unfold analysis (`src/unfoldAnalysis/`)

MATLAB helpers for the fixation-related potential (FRP) pipeline: insert unfold events from group-level eye-tracking tables, merge runs, exclude non-reading periods, fit unfold GLMs, reconstruct condition waveforms, compute residuals, and run induced-alpha analyses.

The main entry point is **`run_all_unfold`** in the parent `src/` folder; it calls most of the functions below in sequence. Use the helpers here individually when you need to rerun or debug a single step.

## Recommended pipeline order

```
ICAPruned/*.set
    → insert_events_unfold_temp     (per-run .set with FS events + predictors)
    → merge_runs                    (s*_all.set)
    → uf_designmat / uf_timeexpandDesignmat / exclude_artifacts / uf_glmfit / uf_condense
    → save per-subject unfold .set + group all_subjects_results.mat
```

Optional downstream steps:

```
all_subjects_results.mat
    → combine_across_participants   (rebuild group file from existing unfold outputs)
    → run_visualization_pipeline    (alpha + FRP figures)
    → calculate_unfold_residuals      (raw − model prediction)
    → run_induced_alpha_analysis      (residuals → page-locked induced alpha)
```

## Function reference

| Function | Role |
|----------|------|
| `insert_events_unfold_temp` | **Primary** — add fixation (`FS`) and task events + model predictors from `Data/Files/` CSVs |
| `insert_events_unfold` | **Legacy** — same goal using per-subject eye-feature CSVs; overwrites `ICAPruned/` |
| `run_insert_events_all_subjects` | Batch wrapper: run `insert_events_unfold_temp` for every `s*` subject |
| `merge_runs` | Concatenate per-run `MR_s*_r*.set` into `s*_all.set` |
| `check_empty_rows` | Remove events with empty `latency` (used by `merge_runs`) |
| `exclude_artifacts` | Mark pre-task, self-report, and comprehension periods for unfold exclusion |
| `unfold_analysis` | Minimal single-file unfold GLM wrapper (design mat → fit → residual variance) |
| `combine_across_participants` | Load existing unfold `.set` files and rebuild `all_subjects_results` without refitting |
| `get_median_spline` | Predict ERP at the median value of a continuous eye-tracking regressor |
| `median_betas` | Older helper for median-spline prediction (superseded by `get_median_spline`) |
| `calculate_unfold_residuals` | Subtract `uf_predictContinuous` from raw merged EEG → `s*_residuals.set` |
| `calculate_alpha_power_epochs` | Epoch fixations on `s*_all.set`, split MW vs on-task, compute induced alpha |
| `run_alpha_power_epochs` | Example script calling `calculate_alpha_power_epochs` |
| `run_induced_alpha_analysis` | Full induced-alpha pipeline (residuals → power → diagnostics → group plots) |
| `run_visualization_pipeline` | Drive alpha and FRP plots in `src/visualizationFunctions/` |

## Event insertion

### `insert_events_unfold_temp(subject_eeg_path, additional_variables, output_subdir)`

Loads ICA-pruned runs from `eeg/ICAPruned/`, aligns eye-tracking events to EEG sample points, and writes new `.set` files under `eeg/<output_subdir>/` (default `unfold_analysis`). **Does not modify** the original `ICAPruned` files.

**Inputs**

- `subject_eeg_path` — path to a subject's `eeg/` folder (e.g. `Data/s10014/eeg`)
- `additional_variables` — cell array of event-field names to attach to each inserted event (optional; defaults are added automatically)
- `output_subdir` — folder name under `eeg/` for outputs (default `'unfold_analysis'`)

**Group-level CSVs** (under `Data/Files/`):

- `group_event_label.csv` — MW onsets/offsets, self-reports, control events, page timing
- `fixation_events.csv` — fixation onsets/offsets and oculomotor features
- `saccade_events.csv` — saccade timing and amplitude

**Events inserted per run**

| Event type | Description |
|------------|-------------|
| `FS` | Fixation onset (primary unfold locking event) |
| `MW_onset` / `MW_offset` | Estimated mind-wandering window boundaries |
| `self_report` | Participant MW button press |
| `control_onset` / `control_sr` | Control fixation and self-report baselines |

**Default predictors** (added to `additional_variables` if missing): `is_mw`, `ampDeg`, `prev_sacc_in_word_reg`, `fix_rate_2s`, `sacc_freq_2s`, `pupil_change_rate_2s`, `dt_onset`. For `FS` events, `is_mw` is set from whether the fixation falls inside an MW window; continuous predictors are looked up from fixation/saccade tables or computed in a 2 s lookback window.

### `insert_events_unfold(path)`

Earlier version that reads per-subject `*_R_features_default.csv` (or `*_mono_features_whole.csv`) and **overwrites** files in `ICAPruned/`. Kept for reference; `run_all_unfold` uses `insert_events_unfold_temp` instead.

### `run_insert_events_all_subjects(data_path, additional_variables, output_subdir)`

Loops over all `s*` folders under `data_path` and calls `insert_events_unfold_temp` for each. Default output subfolder is `unfold_analysis_insert_events` so you can regenerate events without overwriting an existing unfold run.

```matlab
addpath(genpath('src'));
run_insert_events_all_subjects('/path/to/Data');
run_insert_events_all_subjects('/path/to/Data', {'ampDeg','dt_onset'}, 'unfold_analysis');
```

## Merging runs

### `merge_runs(path)`

Loads all `MR_s*_r*.set` files in `path`, concatenates them with `pop_mergeset`, strips events with empty latencies via `check_empty_rows`, and saves `s*_all.set` in the same folder. Called automatically by `run_all_unfold` when no merged file exists or when required predictors are missing.

### `check_empty_rows(EEG_in)`

Utility: removes `EEG.event` entries whose `latency` field is empty. Prevents merge failures from malformed event structures.

## Unfold fitting helpers

### `exclude_artifacts(EEG)`

Before `uf_glmfit`, marks continuous samples for exclusion via `uf_continuousArtifactExclude`:

1. Time before the first task start (`condition 1`)
2. Interval from each self-report to the next page display (`condition 10`)
3. Two seconds preceding each self-report
4. Comprehension-question blocks (`condition 5`)

Returns an updated EEG struct with exclusion windows in the unfold design matrix.

### `unfold_analysis(eegFilePath, formulaString)`

Lightweight single-subject wrapper: load `.set` → `uf_designmat` (all events) → `uf_timeexpandDesignmat` (`[-0.3, 0.8]` s) → `uf_glmfit` → `uf_checkmodelfit` (residual variance). Useful for quick tests; the full pipeline uses fixation-locked design matrices in `run_all_unfold`.

### `get_median_spline(subject_unfolded, variable_prefix)`

For continuous regressors (e.g. `ampDeg`, `duration`), aggregates values across run-level eye CSVs under `eye/*_data/`, computes the median, and calls `uf_predictContinuous` at that value. Used when reconstructing `y_mw` / `y_nomw` from condensed betas so spline terms are evaluated at a typical oculomotor level rather than zero.

### `median_betas(subject_unfolded, table, variable_name)`

Earlier variant of median-spline prediction tied to a table column. Prefer `get_median_spline` for new work.

## Group results

### `combine_across_participants(base_data_path, saveString)`

Scans `Data/s*/eeg/unfold_analysis/` for per-subject unfold `.set` files, condenses betas, reconstructs MW and on-task waveforms (intercept + `is_mw` + median spline effects), and saves `all_subjects_results` to `saveString`. Use this when unfold fits already exist and you want to rebuild the group `.mat` without refitting.

```matlab
combine_across_participants('/path/to/Data', 'all_subjects_results.mat');
```

## Residuals and induced alpha

### `calculate_unfold_residuals(data_path, unfold_output_subdir, unfolded_filename_suffix)`

For each subject: load merged raw `*_all.set` and the uncondensed unfold model, generate continuous prediction with `uf_predictContinuous`, subtract from raw data, save `s*_residuals.set`. Reports variance reduction as a sanity check.

### `calculate_alpha_power_epochs(data_path, epoch_window, alpha_band)`

Loads `s*_all.set` from each subject's `eeg/unfold_analysis/`, keeps fixation (`FS`) events inside valid reading pages, splits epochs by `EEG.event.is_mw`, and computes induced alpha power (default band 8–12 Hz, window `[-0.5, 0.8]` s). Returns an `all_subjects_results`-like struct with `y_mw`, `y_nomw`, and `time` per subject.

### `run_induced_alpha_analysis(data_path, all_subjects_results)`

End-to-end induced-alpha workflow:

1. Subtract group FRP template from raw EEG (sliding-window residuals; requires `all_subjects_results`)
2. Epoch residuals and compute alpha power over reading pages
3. Per-subject PSD diagnostic plots
4. Group bar and time-course figures

```matlab
load('all_subjects_results.mat');
run_induced_alpha_analysis('/path/to/Data', all_subjects_results);
```

### `run_alpha_power_epochs.m`

Example script (not a function): sets `data_path`, calls `calculate_alpha_power_epochs`, saves results to `Data/Files/alpha_power_epochs_results.mat`, and optionally calls `plot_alpha_topo_bars`.

## Visualization

### `run_visualization_pipeline(all_subjects_results, chanlocs)`

Orchestrates plotting functions under `src/visualizationFunctions/`:

- Alpha topography bars and time courses (standard and grouped)
- Scalp topography movies
- FRP group plots and control topography time series

```matlab
load('all_subjects_results.mat');
EEG = pop_loadset('filename', 's10014_all.set', 'filepath', 'Data/s10014/eeg/unfold_analysis');
run_visualization_pipeline(all_subjects_results, EEG.chanlocs);
```

For FRP-specific figures (component overlays, difference topomaps, asymmetry), use **`run_all_FRP_visualizations`** in `src/visualizationFunctions/FRPvisualization/`.

## Integration with `run_all_unfold`

`src/run_all_unfold.m` wires the core unfold path together:

1. `insert_events_unfold_temp` — event insertion into `insert_events_subdir` (defaults to `unfold_output_subdir`)
2. `merge_runs` — build `s*_all.set` if missing or stale
3. `uf_designmat` — fixation-locked formula (`eventtypes`, `{'FS'}`)
4. `uf_timeexpandDesignmat` — default `[-0.31, 0.8]` s
5. `exclude_artifacts`
6. `uf_glmfit` / `uf_condense`
7. Reconstruct `y_mw` and `y_nomw` using `get_variable_effect_at_median` (internal helper; uses median-spline logic)
8. Save per-subject unfold `.set` and group `all_subjects_results`

```matlab
addpath(genpath('src'));
formula = 'y ~ 1 + is_mw + ampDeg + sacAmp + dt_onset';
all_subjects_results = run_all_unfold(formula, 'all_subjects_results.mat', ...
    '/path/to/Data', 'unfold_analysis');
```

Existing outputs for the same formula can be reused; you are prompted before overwriting. Subject **`s10052`** is skipped automatically due to known fitting instability.

## Data requirements

Per-subject layout (see the [main README](../../README.md)):

```
s10000/eeg/
  ICAPruned/           MR_s10000_r1.set, …   (input to insert-events)
  unfold_analysis/     MR_s10000_r*.set, s10000_all.set, s10000_unfolded*.set
```

Group tables under `Data/Files/`:

| File | Used by |
|------|---------|
| `group_event_label.csv` | `insert_events_unfold_temp` |
| `fixation_events.csv` | `insert_events_unfold_temp` |
| `saccade_events.csv` | `insert_events_unfold_temp` |

## Dependencies

- **[EEGLAB](https://sccn.ucsd.edu/eeglab/download.php)** — load/save `.set`, epoching, merging
- **[unfold](https://github.com/unfoldtoolbox/unfold)** — `uf_designmat`, `uf_timeexpandDesignmat`, `uf_glmfit`, `uf_condense`, `uf_predictContinuous`, `uf_continuousArtifactExclude`

Add unfold and this repo to the MATLAB path before running:

```matlab
addpath(genpath('src'));
addpath('/path/to/unfold-main');
```

## Notes

- Fixation onsets for unfold are typed as **`FS`** in the insert-events scripts.
- `insert_events_subdir` and `unfold_output_subdir` can differ if you want separate folders for merged event files vs. unfold model outputs; by default both are `unfold_analysis`.
- `run_visualization_pipeline` and `run_induced_alpha_analysis` depend on functions in `src/visualizationFunctions/`; add that folder to the path if plots fail with "undefined function" errors.
