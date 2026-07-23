# Machine learning (`src/MachineLearning/`)

Exploratory Jupyter notebooks for mind-wandering (MW) classification from EEG/FRPs and fixation-level features. These are **not** part of the core MATLAB unfold / stats / plotting pipeline; use them for prototyping models and data layouts.

| Notebook | Focus |
|----------|--------|
| `MW_5s_Classification.ipynb` | End-to-end MW vs on-task classifiers on unfold FRPs + fixation RF |
| `EEG_DataFormat.ipynb` | How to reshape single-trial EEG for MLP / 1D CNN / 2D CNN (tutorial) |

## Setup

From the repo root (or with paths adjusted in the notebooks):

```bash
conda activate mindless_reading   # or your env
pip install numpy scipy pandas scikit-learn matplotlib torch jupyter
```

Apple Silicon can use MPS; NVIDIA uses CUDA when available. Both notebooks fall back to CPU.

Open notebooks from the **repository root** working directory so relative paths like `Data/` and auto-discovery of `all_subjects_results*.mat` resolve correctly:

```bash
cd /path/to/MindlessReadingAnalysis
jupyter lab src/MachineLearning/MW_5s_Classification.ipynb
```

## Recommended reading order

```
1. EEG_DataFormat.ipynb          — tensor shapes, z-score, downsample, toy training
2. MW_5s_Classification.ipynb    — real unfold FRPs + fixation RF on project CSVs
```

## `EEG_DataFormat.ipynb`

Teaching notebook (Deep Learning course context) on formatting **single-trial** fixation epochs for deep learning.

**Important:** Prefer raw epoched EEG (many trials). Do **not** feed unfold deconvolved grand averages when you need data volume — those are subject-level summaries.

### Base tensor

| Dim | Name | Example |
|-----|------|---------|
| N | Trials (fixations) | ~10³–10⁴ |
| C | Channels | 32 or 64 |
| T | Timepoints | e.g. 500 Hz × 1 s → 500 |

Shape: `(N, C, T)`. Labels: MW = 1, on-task = 0.

### Preprocessing checklist (in notebook)

1. **Z-score** across time per trial
2. **Downsample** (e.g. 500 → 100 Hz) before MLP flatten
3. Assign binary labels

### Model input shapes

| Model | Operation | Shape |
|-------|-----------|-------|
| MLP | Flatten | `(N, C*T)` |
| 1D CNN | Keep channels × time | `(N, C, T)` → `Conv1d` |
| 2D CNN | Add image channel | `(N, 1, C, T)` → `Conv2d` |

Later cells define simple `MLP_EEG`, `CNN1D_EEG`, and `CNN2D_EEG` PyTorch modules and a shared train/val loop. The notebook currently uses **synthetic** `np.random` tensors as placeholders — swap in real epochs when ready.

## `MW_5s_Classification.ipynb`

Practical classification notebook built on this project’s unfold outputs and group CSVs.

### What it does

1. Load `all_subjects_results` from a `.mat` file (auto-picks first matching file if path blank)
2. Build samples from per-subject `y_mw` and `y_nomw` (≈ 2 samples per subject)
3. Z-score FRPs over time; subject-wise train / val / test split (`GroupShuffleSplit`)
4. Train a 1D CNN; report F1, AUC, classification report, confusion matrix
5. Diagnostics: ROC, PR, calibration, score histograms
6. Re-train after **temporal pooling** into bins (configurable ms widths)
7. **Random forest** on fixation rows from `Data/Files/fixation_events.csv`, labeled MW if the fixation falls inside an MW interval from `group_event_label.csv` (same timing convention as `insert_events_unfold_temp.m`)

> Dataset size for the FRP CNN path is small (roughly two waveforms per subject), so metrics can be noisy. The fixation RF path has far more samples.

### Configuration (edit near top of notebook)

| Setting | Role |
|---------|------|
| `UNFOLD_RESULTS_MAT` | Path to `.mat` with `all_subjects_results`; empty → auto-search |
| `BATCH_SIZE`, `NUM_EPOCHS`, `LEARNING_RATE`, … | CNN training |
| `TEMPORAL_BIN_MS` | Bin widths for pooled FRP experiments (e.g. 5…500 ms) |
| `DATA_ROOT` / `FIXATION_EVENTS_CSV` / `GROUP_EVENT_LABEL_CSV` | Fixation RF inputs |

### Data requirements

**FRP CNN path**

- Group file from `run_all_unfold` / `combine_across_participants` with fields `y_mw`, `y_nomw`, `time` per subject

**Fixation RF path**

```
Data/Files/fixation_events.csv      # sub_id, run, tStart, oculomotor features, …
Data/Files/group_event_label.csv    # MW_onset / MW_offset (and task_start for alignment)
```

MW label rule: fixation `tStart` lies inside any `[mw_onset, mw_offset]` for the same `sub_id` and `run`, with times relative to `task_start` (matches the MATLAB insert-events scripts).

### Splits and leakage

Subject IDs are used as groups so the same participant never appears in both train and test. Default split is ~70% / 15% / 15% by subject.

## Relation to the MATLAB pipeline

```
run_all_unfold / combine_across_participants
        ↓
all_subjects_results.mat  ──►  MW_5s_Classification (FRP CNN / pooling)
        │
Data/Files/*.csv          ──►  MW_5s_Classification (fixation RF)
        │
single-trial epochs       ──►  EEG_DataFormat patterns (when you export trials)
```

For building unfold results see [`../unfoldAnalysis/README_Unfold.md`](../unfoldAnalysis/README_Unfold.md). Group FRP stats (not ML) live in [`../statisticalAnalysis/README_StatisticalAnalysis.md`](../statisticalAnalysis/README_StatisticalAnalysis.md).

## Dependencies

| Package | Used for |
|---------|----------|
| `numpy`, `scipy` | Arrays, `loadmat` |
| `pandas` | Fixation / event CSVs |
| `scikit-learn` | Splits, metrics, `RandomForestClassifier` |
| `matplotlib` | Diagnostics plots |
| `torch` | CNN / MLP training |

Optional: JupyterLab or VS Code / Cursor notebook UI.

## Notes

- These notebooks are exploratory; they are not required to reproduce the core FRP / alpha / LRT analyses.
- Prefer **subject-wise** splits whenever samples are derived from the same participant.
- For production deep learning on EEG, plan an export of **single-trial** fixation epochs (with MW labels), not only subject-level `y_mw` / `y_nomw`.
- The main repo README previously referred to these notebooks at the repo root; the canonical copies are here under `src/MachineLearning/`.
