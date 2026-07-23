# Visualization (`src/visualizationFunctions/`)

MATLAB plotting helpers for group-level FRPs, induced alpha, scalp topographies, and EEG diagnostics. Most figures take the group results struct from the unfold pipeline (`all_subjects_results`) plus EEGLAB `chanlocs`.

Two orchestrators cover the common cases:

| Entry point | Location | What it runs |
|-------------|----------|--------------|
| `run_all_FRP_visualizations` | `FRPvisualization/` | Publication-style FRP figures → `FRP_Group_Plots/` |
| `run_visualization_pipeline` | `src/unfoldAnalysis/` | Mixed alpha + topo + FRP group plots |

Use individual functions when you only need one figure type.

## Folder layout

```
visualizationFunctions/
├── visualize_subjects.m          # General ERP / scalp / diagnostic explorer
├── FRPvisualization/             # Fixation-related potential figures
├── AlphaPower/                   # Induced alpha bars and time courses
├── ScalpVisualization/           # Topography time series and GIF movies
└── miscVisualizationFunctions/   # Continuous EEG scroll, MW-locked eye metrics, etc.
```

## Quick start

```matlab
addpath(genpath('src'));   % includes all visualization subfolders
addpath('/path/to/eeglab');
eeglab nogui;

load('all_subjects_results.mat');
EEG = pop_loadset('filename', 's10014_all.set', ...
    'filepath', 'Data/s10014/eeg/unfold_analysis');
chanlocs = EEG.chanlocs;

% Full FRP figure set (recommended for paper figures)
run_all_FRP_visualizations(all_subjects_results, chanlocs, {'Oz', 'Fz'});

% Broader mix (alpha + topo + FRP groups)
run_visualization_pipeline(all_subjects_results, chanlocs);
```

Figures are written relative to the **current MATLAB working directory**. FRP scripts create/use `FRP_Group_Plots/`; grouped alpha scripts default to `res/figures/`. Change directory to the repo root (or pass a custom `save_dir` where supported) before running.

## Expected data

### `all_subjects_results`

Struct array (one element per subject) produced by `run_all_unfold` or `combine_across_participants`. Typical fields:

| Field | Used by | Description |
|-------|---------|-------------|
| `time` | All FRP / alpha / scalp plots | Time vector (seconds) |
| `y_mw` | Most plots | Condition waveform / power: MW (channels × time) |
| `y_nomw` | Most plots | On-task / no-MW counterpart |
| `intercept`, `mw` | Control FRP / control topo | Unfold beta maps (when present) |
| `subject_id` | Optional | Subject label (used if chanlocs must be auto-loaded) |

For **FRP** figures, `y_mw` / `y_nomw` are reconstructed fixation-locked potentials. For **alpha** figures, the same field names hold induced alpha power time series (from `calculate_alpha_power_epochs` / `run_induced_alpha_analysis`).

### `chanlocs`

EEGLAB channel-location struct (e.g. `EEG.chanlocs` from any subject’s 64-channel montage). Labels must match the channel order in `y_mw`.

## Function reference

### Orchestrators

| Function | Role |
|----------|------|
| `run_all_FRP_visualizations` | Run all FRP paper figures (groups, components, topomaps, asymmetry) |
| `run_visualization_pipeline` | Alpha bars/timecourses, topo timeseries, FRP groups, control topo (if betas exist) |
| `visualize_subjects` | Interactive-style ERP grids, optional static topomaps, diagnostics, difference-wave movie |

### `FRPvisualization/`

| Function | Role |
|----------|------|
| `plot_FRP_groups` | Grand-average FRPs by spatial ROI; PNGs + scalp layout summary |
| `plot_control_FRPs` | Intercept vs MW beta waveforms for two highlight channels |
| `plot_FRP_with_components` | MW, on-task, and difference butterflies with component topomaps |
| `plot_FRP_diff_topos` | Difference (MW − on-task) topomaps only; posterior ROI marked for N1/Late |
| `plot_FRP_posterior` | “Hero” posterior-ROI overlay (on-task vs MW + SEM + N1/Late highlights) |
| `plot_hemispheric_asymmetry` | Right − left lateral-posterior asymmetry (Broadway et al. 2015 style) |
| `plot_temporoparietal_asymmetry` | Temporoparietal left/right FRPs + P1/N1 asymmetry bars |

### `AlphaPower/`

| Function | Role |
|----------|------|
| `plot_alpha_topo_bars` | Pre- vs post-fixation alpha bars per channel (MW vs on-task) |
| `plot_alpha_topo_bars_grouped` | Same, grouped by ROI; also saves per-channel PNGs |
| `plot_alpha_topo_bars_norm` | Alpha bars with dB baseline normalization |
| `plot_alpha_timecourse` | Per-channel alpha time courses with FDR-marked time points |
| `plot_alpha_timecourse_grouped` | Grouped alpha time courses + per-channel saves |

### `ScalpVisualization/`

| Function | Role |
|----------|------|
| `plot_topo_timeseries` | Static multi-frame difference topomaps + p / FDR-p rows |
| `plot_control_topo_timeseries` | Intercept vs MW beta topography time series |
| `plot_expanded_topo_movie` | Waveforms + statistical topography frames in one figure |
| `save_topo_movie` | GIF: difference topo + uncorrected + FDR p-maps (5 ms frames) |
| `save_control_topo_movie` | GIF of intercept beta topography |
| `save_sig_difference_movie` | GIF of MW − on-task topo with FDR-significant electrodes highlighted |

### `miscVisualizationFunctions/`

| Function | Role |
|----------|------|
| `plot_eeg_book` | Continuous EEG “book” view; highlights periods matching `exclude_artifacts` logic |
| `plot_channel_scroll` | Paginated multi-channel scroll over a time window |
| `plot_power_spectrum` | FFT power of FRPs (MW vs on-task) + band bar plots |
| `plot_fixation_variable_locked_to_mw_onset` | Grand-average eye metrics (e.g. `ampDeg`) locked to MW onset from `Data/` |

## FRP figures

### `run_all_FRP_visualizations(all_subjects_results, chanlocs, channels_of_interest)`

Runs the full FRP set and writes PNGs under `FRP_Group_Plots/`. Arguments are optional if `all_subjects_results` / `chanlocs` (or `EEG`) already exist in the caller workspace. Default highlight channels: `{'Oz', 'Fz'}`.

Order of calls:

1. `plot_FRP_groups`
2. `plot_control_FRPs`
3. `plot_FRP_with_components`
4. `plot_FRP_diff_topos`
5. `plot_FRP_posterior`
6. `plot_hemispheric_asymmetry`
7. `plot_temporoparietal_asymmetry`

Failures are caught per function so one bad plot does not stop the rest.

### Default ERP component windows

Used by `plot_FRP_with_components`, `plot_FRP_diff_topos`, and related helpers (seconds):

| Name | Window |
|------|--------|
| P1 | 0.06–0.12 |
| N1 | 0.12–0.20 |
| P2 | 0.20–0.30 |
| P3 | 0.30–0.50 |
| Late | 0.50–0.80 |

`plot_FRP_posterior` highlights N1 and Late only over the posterior ROI:

`{'PO3','PO4','PO7','PO8','POz','O1','Oz','O2','Iz'}`.

### ROI groupings (`plot_FRP_groups`)

Frontal polar, frontal, left/right fronto-temporal, fronto-central, central, left/right temporal, left/right parieto-temporal, parietal, parieto-occipital, occipital. Edit the `channel_groups` cell array at the top of the file to change ROIs.

```matlab
plot_FRP_groups(all_subjects_results, chanlocs);
plot_FRP_with_components(all_subjects_results, chanlocs, {'Oz', 'Fz'});
plot_FRP_posterior(all_subjects_results, chanlocs);
```

## Alpha power figures

Expect `all_subjects_results` from the induced-alpha path (`y_mw` / `y_nomw` as power × time), not raw FRP volts.

```matlab
% After run_induced_alpha_analysis or calculate_alpha_power_epochs
plot_alpha_topo_bars(all_subjects_results, chanlocs);
plot_alpha_timecourse(all_subjects_results, chanlocs);

% ROI panels + individual channel PNGs under res/figures/
plot_alpha_topo_bars_grouped(all_subjects_results, chanlocs);
plot_alpha_timecourse_grouped(all_subjects_results, chanlocs, 1.5, 'res/figures');
```

- **Pre / post** for bar plots: time `< 0` vs `0–0.8` s.
- **Grouped** functions accept optional `y_shrink_factor` (y-axis zoom) and `save_dir`.
- **`plot_alpha_topo_bars_norm`**: dB baseline normalization (`[-0.5, -0.1]` s) before pre/post bars.

## Scalp topographies and movies

```matlab
% Static frames every 50 ms with FDR row
plot_topo_timeseries(all_subjects_results, chanlocs, 50, true);

% Requires .intercept / .mw beta fields
plot_control_topo_timeseries(all_subjects_results, chanlocs, 50);

% GIFs
save_topo_movie(all_subjects_results, chanlocs, 'diff_topo.gif');
save_sig_difference_movie(all_subjects_results, chanlocs, 10, 'sig_diff.gif');
save_control_topo_movie(all_subjects_results, chanlocs, 50, 'intercept.gif');
```

Paired t-tests across subjects drive p-value maps; FDR uses MATLAB’s `mafdr` when available (Statistics and Machine Learning Toolbox).

## General and diagnostic tools

### `visualize_subjects(all_subjects_results, channels, chanlocs, ...)`

Flexible explorer: ERP waveform grids, optional static scalp maps over time windows, per-channel diagnostics, and an optional difference-wave topography movie.

```matlab
visualize_subjects(all_subjects_results, {'Oz','Pz','Cz'}, EEG.chanlocs, ...
    [0.3 0.5], true, 20, 0.05);
```

### Continuous EEG and eye metrics

```matlab
plot_eeg_book(EEG, 10);                    % 10 s pages; artifact windows highlighted
plot_channel_scroll(EEG, 2, 75, [60 120]); % 2 s rows, 60–120 s only

plot_power_spectrum(all_subjects_results, [0 0.5], chanlocs);

results = plot_fixation_variable_locked_to_mw_onset('/path/to/Data', ...
    'window_seconds', 10, 'value_vars', {'ampDeg'}, 'bin_width_seconds', 0.25);
```

`plot_fixation_variable_locked_to_mw_onset` reads group tables under `Data/Files/` and subject epochs; it does not require `all_subjects_results`.

## Output directories

| Directory | Produced by |
|-----------|-------------|
| `FRP_Group_Plots/` | All `FRPvisualization/` plotters and `run_all_FRP_visualizations` |
| `res/figures/` | Default for `plot_alpha_*_grouped` (override with `save_dir`) |
| Working directory | GIF filenames passed to `save_*_movie` |

Example FRP outputs: `Central_FRPs.png`, `FRP_Components_Difference.png`, `FRP_Diff_Topomaps.png`, `Posterior_ROI_Hero.png`, `Hemispheric_Asymmetry_FRPs.png`, `Temporoparietal_Asymmetry_FRPs.png`.

## Dependencies

- **[EEGLAB](https://sccn.ucsd.edu/eeglab/download.php)** — `topoplot`, channel labels, loading `.set` for `chanlocs`
- **Statistics and Machine Learning Toolbox** — `ttest`, `mafdr` (FDR-corrected maps and significance overlays)
- Upstream **unfold** group results (see [`../unfoldAnalysis/README_Unfold.md`](../unfoldAnalysis/README_Unfold.md))

```matlab
addpath(genpath('src'));
addpath('/path/to/eeglab');
```

Use `addpath(genpath('src'))` (or `genpath` on this folder) so subfolders are on the path. Adding only `visualizationFunctions/` without recursion will miss `FRPvisualization/`, `AlphaPower/`, etc.

## Notes

- Run plotting from the **repository root** so relative save paths (`FRP_Group_Plots/`, `res/figures/`) land in the expected place.
- `run_visualization_pipeline` is a lighter, mixed set; for the full FRP paper panel set prefer `run_all_FRP_visualizations`.
- Control / intercept plots need `intercept` and `mw` fields on each subject; reconstructed `y_mw` / `y_nomw` alone are not enough.
- Channel label casing should match `chanlocs` (e.g. `Afz` vs `AFz`); mismatches drop channels from ROI averages.
- Asymmetry helpers follow Broadway et al. (2015) lateral-posterior / temporoparietal contrasts; adjust channel lists at the top of those files if your montage differs.
- Alpha power stuff is yet to be reliably proven.
