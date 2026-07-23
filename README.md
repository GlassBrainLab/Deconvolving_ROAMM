# ROAMM FRP Deconvolution Analysis

This repo contains all of the code written for deconvolution analysis for the ROAMM dataset! Massive thanks to Haorui Son for writing the original eye and eeg analysis code as well as building this great dataset. This readme will hopefully serve as a guide for the heaps of code I've written. It contains  eye-tracking feature extraction, EEG preprocessing, fixation-related potential (FRP) deconvolution with [unfold](https://github.com/unfoldtoolbox/unfold), group-level statistics, and publication figures.

## Repository layout


| Path                          | Role                                                                                                                                                                                   |
| ----------------------------- | -------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `src/EyeAnalysisCode/`        | Python — parse EyeLink/PsychoPy logs and extract gaze/pupil features                                                                                                                   |
| `src/EEGAnalysisCodeHS/`      | MATLAB — load BioSemi BDFs, preprocess, ICA, epoching, classical ERSP workflows. This contains the original EEG analysis code written by Haorui Sun.                                   |
| `src/unfoldAnalysis/`         | MATLAB — insert unfold events, merge runs, residuals, induced alpha power. This directory is the majority of the "heavy lifting" using unfold.                                         |
| `src/statisticalAnalysis/`    | MATLAB — FRP group stats, ROI summaries, nested-model LRT. This directory is where all statistical analysis happens. FDR correction and p value analysis lies here.                    |
| `src/MachineLearning/`        | Preliminary and exploratory machine learning analysis for MW classification.                                                                                                           |
| `src/visualizationFunctions/` | MATLAB — FRP, alpha, scalp movies, diagnostics                                                                                                                                         |
| `src/run_all_unfold.m`        | Main entry point for the unfold / FRP pipeline across subjects. I highly recommend that you base most of your analysis through this piece of code. This should be your starting point. |


This README is the project overview and recommended pipeline order. **Each major** `src/` **module also has its own README** with function-level detail, inputs/outputs, and usage examples:


| Module                        | Guide                                                                                    |
| ----------------------------- | ---------------------------------------------------------------------------------------- |
| `src/unfoldAnalysis/`         | `[README_Unfold.md](src/unfoldAnalysis/README_Unfold.md)`                                |
| `src/statisticalAnalysis/`    | `[README_StatisticalAnalysis.md](src/statisticalAnalysis/README_StatisticalAnalysis.md)` |
| `src/visualizationFunctions/` | `[README_Visualization.md](src/visualizationFunctions/README_Visualization.md)`          |
| `src/MachineLearning/`        | `[README_MachineLearning.md](src/MachineLearning/README_MachineLearning.md)`             |




## Data and folder organization

Subject data must follow this layout (under a top-level `Data` folder):

```
s10000/
  eeg/
    MR_s10000_r1.bdf          # BioSemi recording (per run)
    Preprocessed/             # created by load_and_preprocess_eeg
    ICAPruned/                # ICA-cleaned .set files (per run)
    unfold_analysis/          # per-run insert-events .set, merged s*_all.set, unfold outputs
  eye/
    s000_r1_time.asc          # EyeLink (convert .edf → .asc with EDFConverter)
  log/
    10000_R1_MindlessReading_time.csv   # PsychoPy log
```

Place subject folders in `Data`. Put this analysis repo and a clone of **[MindlessReading](https://github.com/GlassBrainLab/MindlessReading)** (reading images and word-coordinate files) in a parallel `GitHub` folder next to `Data`, as in the diagram below. You need to make sure that the fixation/saccade event files are present in the Data directory. 

Specifically, the pipeline expects group-level CSVs under `Data/Files/` (e.g. `group_event_label.csv`, `fixation_events.csv`, `saccade_events.csv`) for event insertion in `insert_events_unfold_temp.m`.

## Python environment

For any python machine learning analysis, create a conda env (e.g. `mindless_reading`) and install dependencies from `src/EyeAnalysisCode/requirements.txt`:

```bash
conda activate mindless_reading
pip install -r src/EyeAnalysisCode/requirements.txt
```

For **textblob**, you may also need:

```bash
pip install openpyxl --upgrade
```

Then in Python:

```python
import nltk
nltk.download('punkt')
```



## Analysis pipeline (recommended order)



### 1. Eye-tracking features (Python)

From `src/EyeAnalysisCode/`, run `extract_eye_features.py`. Uncomment the calls at the bottom (`Call function` section) for single-subject or group extraction:

- `extract_subject_eye_features(subject_id)` — one participant
- `extract_group_features(mono_dataset=[...])` — all `s*` folders under `Data`

Outputs are saved under each subject folder (e.g. `*_R_features_default.csv`). These features feed MATLAB event insertion for the classical EEG path (`insert_events.m`) and support MW onset/offset timing.

`READING_DIR` in that script should point at your local **MindlessReading/Reading** clone.

### 2. EEG preprocessing (MATLAB, Haorui Suns original pipeline)

In `src/EEGAnalysisCodeHS/`, use `main.m` as a script notebook: pick sections to run for one subject or the full group.

Typical preprocessing chain per subject (`eeg/` path):

1. `load_and_preprocess_eeg` — BDF → resample, filter, rereference → `Preprocessed/`
2. `clean_eeg_withICA` — ICA → `ICAPruned/`
3. `insert_events` — align EEG to eye-derived events (uses `*_features_default.csv`)
4. `epoch_eeg` — epoch locked to reading/MW/control events

`main.m` also contains optional group epoch merging (`append_epochs`), per-channel time–frequency plots, and ERSP comparisons vs. control epochs. Edit hard-coded `path` variables before running.

### 3. FRP / unfold pipeline (MATLAB, primary analysis)

Add to the MATLAB path: **EEGLAB**, the **unfold** toolbox, and this repo’s `src/` (or run from the repo root with `addpath(genpath('src'))`). You also need to run **init_unfold** before running any unfold analysis. This assumes that unfold-main is in your working directory. 

Call `run_all_unfold` from the repo root. For each subject under `Data/s*`, it:

1. `insert_events_unfold_temp` — load ICA-pruned runs from `eeg/ICAPruned/`, add fixation (`FS`) events and model predictors (from `Data/Files/` tables), write per-run `MR_s*_r*.set` under `eeg/unfold_analysis/` (or your chosen subfolder)
2. `merge_runs` — concatenate runs into `s*_all.set`
3. **Unfold GLM** — `uf_designmat` → `uf_timeexpandDesignmat` (default `[-0.31, 0.8]` s) → `exclude_artifacts` → `uf_glmfit` → `uf_condense`
4. **Condition waveforms** — reconstruct `y_mw` and `y_nomw` from condensed betas (intercept + `is_mw` and other formula terms)
5. **Save** — per-subject unfold `.set` and a group `.mat` with `all_subjects_results`

Example:

```matlab
addpath(genpath('src'));
data_path = '/path/to/Data';
formula = 'y ~ 1 + is_mw + ampDeg + sacAmp + dt_onset';  % adjust to your model
saveString = 'all_subjects_results.mat';
unfold_output_subdir = 'unfold_analysis';
all_subjects_results = run_all_unfold(formula, saveString, data_path, unfold_output_subdir);
```
NOTE: for splines you need to specify how many splines to use in the formula via spl(ampDeg, n_splines) 

Existing unfold outputs for the same formula can be reused; you are prompted before overwriting.

**Alternative:** If unfold `.set` files already exist, use `combine_across_participants(data_path, 'group_results.mat')` to rebuild `all_subjects_results` without refitting.

### 4. Statistical analysis (MATLAB)

With `all_subjects_results` and `chanlocs` (from any subject’s EEGLAB `.set`):

- `FRP_statistical_analysis` — per-channel tests in component windows (P1, N1, P2, …), channel groups, FDR
- `FRP_statistical_analysis_grouped` — ROI-focused analysis (posterior / central / parietal)
- `compare_unfold_models_lrt` — mass-univariate likelihood-ratio tests between nested unfold models (e.g. MW-only vs. MW + oculomotor covariates)
- `run_unfold_nested_model_lrt` — full pipeline: continuous EEG in `eeg/base_model/`, base/complex `*_unfolded*.set` in `eeg/unfold_analysis/`, epoched residual SSE, group LRT + FDR → `statisticalAnalysis/nested_model_lrt_results.mat`

Results and CSV exports are written under `statisticalAnalysis/` when those scripts are run with save paths configured. See `[src/statisticalAnalysis/README_StatisticalAnalysis.md](src/statisticalAnalysis/README_StatisticalAnalysis.md)` for the full guide.

Example (nested-model LRT):

```matlab
addpath(genpath('src'));
data_path = '/path/to/Data';
lrt_group = run_unfold_nested_model_lrt(data_path, 'EpochWindow', [-0.4 0.8]);
```



### 5. Visualizations (MATLAB)

After loading `all_subjects_results` and `chanlocs`:

- `run_all_FRP_visualizations` — group FRPs by ROI, control traces, component overlays, difference topomaps, posterior hero plot, hemispheric asymmetry → `FRP_Group_Plots/`
- `run_visualization_pipeline` — alpha topography bars, alpha time courses, scalp time-series movies. This one is not fully working, but exploring this function is still good to do.
- `run_induced_alpha_analysis` — unfold residuals → page-locked induced alpha power and group plots (see `src/unfoldAnalysis/run_induced_alpha_analysis.m`)

Other plotting utilities live under `src/visualizationFunctions/` (alpha power, scalp movies, fixation-locked covariates, etc.). See `[src/visualizationFunctions/README_Visualization.md](src/visualizationFunctions/README_Visualization.md)` for the full guide.

## MATLAB dependencies

- **[EEGLAB](https://sccn.ucsd.edu/eeglab/download.php)** — required for all EEG steps
- **[unfold](https://github.com/unfoldtoolbox/unfold)** — required for `run_all_unfold`, `combine_across_participants`, and unfold helpers in `src/unfoldAnalysis/`
- **EEGLAB plugins** — install as needed when errors appear ([extension guide](https://eeglab.org/others/EEGLAB_Extensions.html))



## EEG event codes (reference)

Used across preprocessing and plotting scripts:


| Code | Meaning                 |
| ---- | ----------------------- |
| 1    | Reading start           |
| 10   | Reading page displayed  |
| 30   | Reading page end        |
| 40   | MW reported             |
| 5    | Comprehension questions |


Fixation onsets for unfold are typed as `FS` in the insert-events scripts.

## Notes

- Subject `s10052` is skipped automatically in `run_all_unfold` due to known fitting instability.
- Further, I would recommend going through any subject with strange numbers of iterations when fitting. Sometimes subjects for some reason will take forever to fit. So I would review that. 
- Exploratory ML notebooks live under `src/MachineLearning/` (`MW_5s_Classification.ipynb`, `EEG_DataFormat.ipynb`); they are not required for the core pipeline. See `[src/MachineLearning/README_MachineLearning.md](src/MachineLearning/README_MachineLearning.md)`.

