function lrt_group = run_unfold_nested_model_lrt(data_path, varargin)
%RUN_UNFOLD_NESTED_MODEL_LRT  Group LRT: base vs complex unfold GLM via epoched SSE.
%
%   Pipeline (per subject, then group-level):
%     1. Load continuous EEG (Y) from eeg/base_model/sXXX_all.set
%     2. Load uncondensed unfold fits for base and complex models
%     3. Predict Y_hat_base, Y_hat_complex (uf_predictContinuous or Xdc*beta_dc)
%     4. Continuous residuals epsilon = Y - Y_hat
%     5. Epoch residuals at valid reading fixations (FS), e.g. [-0.4 0.8] s
%     6. SSE(ch,t) = sum over trials of squared epoched residuals
%     7. Sum SSE across subjects; LRT with N = total epochs
%     8. FDR across channel x time via compare_unfold_models_lrt
%
%   Example (from repo root):
%       addpath(genpath('src'));
%       data_path = '/path/to/Data';
%       lrt_group = run_unfold_nested_model_lrt(data_path);
%       save('statisticalAnalysis/nested_model_lrt.mat', '-struct', 'lrt_group');
%
%   Name-Value pairs:
%       'EpochWindow'          - [-0.4 0.8] seconds (default)
%       'ContinuousSubdir'     - 'base_model' under eeg/
%       'UnfoldSubdir'         - 'unfold_analysis'
%       'ContinuousPattern'    - '%s_all.set'
%       'BaseModelPattern'     - '%s_all_unfolded_1_plus_is_mw.set'
%       'ComplexModelPattern'  - '%s_all_unfolded_1_plus_spl_ampdeg_5_plus_spl_dt_onset_5.set'
%       'SkipSubjects'         - {'s10052'}
%       'OutputFile'           - full path to .mat output
%       'DfDiff'               - [] auto from Xdc column difference on first subject
%       'FilterReadingPages'   - true (only FS inside page 10..30/40/5)
%
%   Output struct lrt_group fields:
%       D_statistic, p_uncorrected, p_fdr, significant_mask, time, chanlocs,
%       df_diff, n_trials_total, sse_base_total, sse_complex_total, subject_log

    %% --- Defaults ---
    if nargin < 1 || isempty(data_path)
        data_path = fullfile(fileparts(fileparts(mfilename('fullpath'))), 'Data');
    end

    p = inputParser;
    addParameter(p, 'EpochWindow', [-0.4 0.8], @(x) isnumeric(x) && numel(x) == 2);
    addParameter(p, 'ContinuousSubdir', 'base_model', @ischar);
    addParameter(p, 'UnfoldSubdir', 'unfold_analysis', @ischar);
    addParameter(p, 'ContinuousPattern', '%s_all.set', @ischar);
    addParameter(p, 'BaseModelPattern', '%s_all_unfolded_1_plus_is_mw.set', @ischar);
    addParameter(p, 'ComplexModelPattern', '%s_all_unfolded_1_plus_spl_ampdeg_5_plus_spl_dt_onset_5.set', @ischar);
    addParameter(p, 'BaseSearchTokens', {'unfolded', 'is_mw'}, @iscell);
    addParameter(p, 'ComplexSearchTokens', {'unfolded', 'ampdeg', 'dt_onset'}, @iscell);
    addParameter(p, 'SkipSubjects', {'s10052'}, @iscell);
    addParameter(p, 'OutputFile', '', @ischar);
    addParameter(p, 'DfDiff', [], @(x) isempty(x) || (isscalar(x) && x > 0));
    addParameter(p, 'FilterReadingPages', true, @islogical);
    parse(p, varargin{:});

    cfg = struct();
    cfg.epoch_win = p.Results.EpochWindow;
    cfg.continuous_subdir = p.Results.ContinuousSubdir;
    cfg.unfold_subdir = p.Results.UnfoldSubdir;
    cfg.continuous_pattern = p.Results.ContinuousPattern;
    cfg.base_model_pattern = p.Results.BaseModelPattern;
    cfg.complex_model_pattern = p.Results.ComplexModelPattern;
    cfg.base_search_tokens = p.Results.BaseSearchTokens;
    cfg.complex_search_tokens = p.Results.ComplexSearchTokens;
    cfg.skip_subjects = p.Results.SkipSubjects;
    cfg.filter_reading_pages = p.Results.FilterReadingPages;
    df_diff = p.Results.DfDiff;

    if isempty(p.Results.OutputFile)
        repo_root = fileparts(fileparts(mfilename('fullpath')));
        cfg.output_file = fullfile(repo_root, 'statisticalAnalysis', 'nested_model_lrt_results.mat');
    else
        cfg.output_file = p.Results.OutputFile;
    end

    %% --- EEGLAB / unfold ---
    if ~exist('pop_loadset', 'file')
        error('EEGLAB pop_loadset not found. Add EEGLAB to the MATLAB path.');
    end

    this_dir = fileparts(mfilename('fullpath'));
    addpath(this_dir);

    %% --- Subject list ---
    subject_dirs = dir(fullfile(data_path, 's*'));
    subject_dirs = subject_dirs([subject_dirs.isdir]);
    if isempty(subject_dirs)
        error('No subject folders s* in %s', data_path);
    end

    fprintf('=== Nested unfold model LRT (epoched SSE) ===\n');
    fprintf('Data: %s | Epoch window: [%.2f %.2f] s\n', data_path, cfg.epoch_win(1), cfg.epoch_win(2));

    sse_base_total = [];
    sse_complex_total = [];
    time_vector = [];
    chanlocs = [];
    n_trials_total = 0;
    df_diff_set = false;
    subject_log = struct('subject_id', {}, 'n_epochs', {}, 'status', {});

    for si = 1:numel(subject_dirs)
        subject_id = subject_dirs(si).name;

        if ismember(subject_id, cfg.skip_subjects)
            fprintf('Skipping %s (in SkipSubjects list).\n', subject_id);
            continue;
        end

        fprintf('\n--- %s ---\n', subject_id);
        log_entry = struct('subject_id', subject_id, 'n_epochs', 0, 'status', 'ok');

        files = lrt_resolve_subject_files(data_path, subject_id, cfg);

        if ~exist(files.continuous, 'file')
            warning('Missing continuous EEG: %s', files.continuous);
            log_entry.status = 'missing_continuous';
            subject_log(end+1) = log_entry; %#ok<AGROW>
            continue;
        end
        if ~exist(files.base_model, 'file')
            warning('Missing base unfold model: %s', files.base_model);
            log_entry.status = 'missing_base_model';
            subject_log(end+1) = log_entry; %#ok<AGROW>
            continue;
        end
        if ~exist(files.complex_model, 'file')
            warning('Missing complex unfold model: %s', files.complex_model);
            log_entry.status = 'missing_complex_model';
            subject_log(end+1) = log_entry; %#ok<AGROW>
            continue;
        end

        try
            %% Load continuous Y and both unfold models
            fprintf('  Continuous: %s\n', files.continuous);
            EEG_y = lrt_load_set(files.continuous);

            fprintf('  Base model:   %s\n', files.base_model);
            EEG_base = lrt_load_set(files.base_model);

            fprintf('  Complex model: %s\n', files.complex_model);
            EEG_complex = lrt_load_set(files.complex_model);

            %% df_diff from time-expanded design matrices (once)
            if isempty(df_diff)
                uf_b = lrt_get_unfold_struct(EEG_base);
                uf_c = lrt_get_unfold_struct(EEG_complex);
                df_diff = size(uf_c.Xdc, 2) - size(uf_b.Xdc, 2);
                if df_diff < 1
                    error('df_diff <= 0. Complex model must have more Xdc columns than base.');
                end
                fprintf('  Auto df_diff = %d (complex Xdc cols %d - base %d)\n', ...
                    df_diff, size(uf_c.Xdc, 2), size(uf_b.Xdc, 2));
                df_diff_set = true;
            end

            %% Continuous predictions and residuals
            fprintf('  Predicting base model...\n');
            y_hat_base = lrt_predict_continuous_from_unfold(EEG_base);

            fprintf('  Predicting complex model...\n');
            y_hat_complex = lrt_predict_continuous_from_unfold(EEG_complex);

            n_chan = size(EEG_y.data, 1);
            n_samp = size(EEG_y.data, 2);

            if size(y_hat_base, 2) ~= n_samp || size(y_hat_complex, 2) ~= n_samp
                error('Sample count mismatch: Y has %d, base pred %d, complex pred %d.', ...
                    n_samp, size(y_hat_base, 2), size(y_hat_complex, 2));
            end
            if size(y_hat_base, 1) ~= n_chan
                error('Channel count mismatch between EEG and predictions.');
            end

            eps_base = EEG_y.data - y_hat_base;
            eps_complex = EEG_y.data - y_hat_complex;

            %% Build EEGLAB structs for epoching (residuals + events from continuous Y)
            EEG_res_base = EEG_y;
            EEG_res_base.data = eps_base;
            EEG_res_base.setname = [subject_id, '_residual_base'];

            EEG_res_complex = EEG_y;
            EEG_res_complex.data = eps_complex;
            EEG_res_complex.setname = [subject_id, '_residual_complex'];

            %% FS events for epoching
            if cfg.filter_reading_pages
                fs_idx = lrt_find_valid_fs_event_indices(EEG_y);
            else
                ev_types = {EEG_y.event.type};
                fs_idx = find(strcmp(ev_types, 'FS'));
            end

            fprintf('  Epoching %d FS residuals...\n', numel(fs_idx));

            EEG_ep_base = lrt_epoch_continuous_residuals(EEG_res_base, fs_idx, cfg.epoch_win);
            EEG_ep_complex = lrt_epoch_continuous_residuals(EEG_res_complex, fs_idx, cfg.epoch_win);

            if isempty(EEG_ep_base) || isempty(EEG_ep_complex)
                warning('No epochs created for %s.', subject_id);
                log_entry.status = 'no_epochs';
                subject_log(end+1) = log_entry; %#ok<AGROW>
                continue;
            end

            if EEG_ep_base.trials ~= EEG_ep_complex.trials
                warning('Trial count mismatch base (%d) vs complex (%d). Using minimum.', ...
                    EEG_ep_base.trials, EEG_ep_complex.trials);
                n_keep = min(EEG_ep_base.trials, EEG_ep_complex.trials);
                EEG_ep_base.data = EEG_ep_base.data(:, :, 1:n_keep);
                EEG_ep_base.trials = n_keep;
                EEG_ep_complex.data = EEG_ep_complex.data(:, :, 1:n_keep);
                EEG_ep_complex.trials = n_keep;
            end

            [sse_base, t_base] = lrt_sse_from_epoched_data(EEG_ep_base);
            [sse_complex, t_complex] = lrt_sse_from_epoched_data(EEG_ep_complex);

            if ~isequal(t_base, t_complex)
                error('Epoch time axes differ between base and complex for %s.', subject_id);
            end

            n_epochs = EEG_ep_base.trials;
            log_entry.n_epochs = n_epochs;
            n_trials_total = n_trials_total + n_epochs;

            %% Initialize or accumulate group SSE
            if isempty(sse_base_total)
                sse_base_total = sse_base;
                sse_complex_total = sse_complex;
                time_vector = t_base;
                chanlocs = EEG_y.chanlocs;
                fprintf('  Grid: %d channels x %d time points, %d epochs\n', ...
                    size(sse_base, 1), size(sse_base, 2), n_epochs);
            else
                if size(sse_base, 1) ~= size(sse_base_total, 1)
                    error('Channel count changed at %s (%d vs %d).', subject_id, ...
                        size(sse_base, 1), size(sse_base_total, 1));
                end
                if numel(t_base) ~= numel(time_vector) || max(abs(t_base - time_vector)) > 1e-6
                    error(['Epoch time grid differs for %s. Use the same EpochWindow and srate ' ...
                        'across subjects.'], subject_id);
                end
                sse_base_total = sse_base_total + sse_base;
                sse_complex_total = sse_complex_total + sse_complex;
                fprintf('  Added %d epochs (group total N = %d)\n', n_epochs, n_trials_total);
            end

            subject_log(end+1) = log_entry; %#ok<AGROW>

        catch ME
            warning('Subject %s failed: %s', subject_id, ME.message);
            log_entry.status = 'error';
            log_entry.message = ME.message;
            subject_log(end+1) = log_entry; %#ok<AGROW>
        end
    end

    if isempty(sse_base_total) || n_trials_total < 1
        error('No subjects contributed SSE. Check paths and file naming.');
    end

    if ~df_diff_set && isempty(df_diff)
        error('df_diff could not be determined.');
    end

    %% --- Group-level LRT (aggregated SSE, N = total epochs) ---
    fprintf('\n=== Group LRT (N = %d epochs, df_diff = %d) ===\n', n_trials_total, df_diff);

    lrt_stats = compare_unfold_models_lrt(sse_base_total, sse_complex_total, df_diff, ...
        'Metric', 'sse', 'n_obs', n_trials_total);

    %% --- Package output ---
    lrt_group = lrt_stats;
    lrt_group.time = time_vector;
    lrt_group.chanlocs = chanlocs;
    lrt_group.n_trials_total = n_trials_total;
    lrt_group.sse_base_total = sse_base_total;
    lrt_group.sse_complex_total = sse_complex_total;
    lrt_group.subject_log = subject_log;
    lrt_group.cfg = cfg;
    lrt_group.data_path = data_path;

    out_dir = fileparts(cfg.output_file);
    if ~isempty(out_dir) && ~exist(out_dir, 'dir')
        mkdir(out_dir);
    end

    save(cfg.output_file, '-struct', 'lrt_group', '-v7.3');
    fprintf('Saved results: %s\n', cfg.output_file);
end

% =========================================================================
function EEG = lrt_load_set(set_path)
    [fdir, fname, ext] = fileparts(set_path);
    EEG = pop_loadset('filename', [fname, ext], 'filepath', fdir);
end
