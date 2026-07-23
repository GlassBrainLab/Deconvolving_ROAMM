function run_induced_alpha_analysis(data_path, all_subjects_results)
% RUN_INDUCED_ALPHA_ANALYSIS - Full Pipeline for Mind Wandering Alpha Power
%
% PIPELINE STEPS:
% 1. Calculate Unfold Residuals (Raw EEG - Average FRP Template in sliding window).
% 2. Calculate Induced Alpha Power (Epochs: Start of Page -> End of Page).
% 3. Generate General EEG Diagnostic Plots (PSD).
% 4. Visualize Group Level Results (Bar plots and Time-Course).
%
% Usage:
%   load('all_subjects_results.mat');  % Load results from combine_across_participants
%   run_induced_alpha_analysis('/path/to/Data', all_subjects_results);

    % --- 1. Parameters ---
    unfold_subdir = '/unfold_analysis';
    
    epoch_window = [-0.5 0.8]; % Analysis window around fixation
    alpha_band = [8 12];       % Hz
    
    fprintf('========================================================\n');
    fprintf('STARTING INDUCED ALPHA ANALYSIS PIPELINE\n');
    fprintf('========================================================\n');

    % --- Step 1: Calculate Unfold Residuals ---
    % (Subtracts the Average FRP template from Raw data using sliding window)
    if nargin < 2 || isempty(all_subjects_results)
        error('all_subjects_results is required. Load it from combine_across_participants output.');
    end
    calculate_residuals(data_path, unfold_subdir, all_subjects_results);
    
    % --- Step 2: Calculate Induced Power ---
    % (Epochs the residuals and calculates power over time)
    results = calculate_power(data_path, epoch_window, alpha_band);
    
    if isempty(results)
        error('No results were generated. Check your paths and event markers.');
    end
    
    % --- Step 3: General Diagnostics (EEGLAB Plots) ---
    % (Saves PSD plots for each subject to check signal quality)
    plot_general_diagnostics(data_path);

    % --- Step 4: Group Visualization ---
    % (Plots the Bar Charts and Time Course with Stats)
    plot_results(results);
    
    fprintf('\nPipeline Complete.\n');
end

%% ========================================================================
%% SUB-FUNCTION 1: CALCULATE RESIDUALS (Raw - Average FRP Template)
%% ========================================================================
function calculate_residuals(data_path, subdir, all_subjects_results)
    fprintf('\n--- Step 1: Calculating Unfold Residuals (Sliding Window FRP Subtraction) ---\n');
    
    subject_dirs = dir(fullfile(data_path, 's*'));
    subject_dirs = subject_dirs([subject_dirs.isdir]);
    
    for i = 1:length(subject_dirs)
        subj_id = subject_dirs(i).name;
        subj_path = fullfile(data_path, subj_id, 'eeg', subdir);
        
        save_file = fullfile(subj_path, [subj_id, '_residuals.set']);
        if exist(save_file, 'file')
            fprintf('  Subject %s: Residuals already exist. Skipping.\n', subj_id);
            continue;
        end
        
        fprintf('  Subject %s: Processing...\n', subj_id);
        
        % Find this subject's FRP template in all_subjects_results
        subj_idx = [];
        for j = 1:length(all_subjects_results)
            if strcmp(all_subjects_results(j).subject_id, subj_id)
                subj_idx = j;
                break;
            end
        end
        
        if isempty(subj_idx)
            warning('Subject %s not found in all_subjects_results. Skipping.', subj_id);
            continue;
        end
        
        % Get FRP template (y_mw average)
        frp_template = all_subjects_results(subj_idx).y_mw;  % channels x time
        frp_time = all_subjects_results(subj_idx).time;      % time vector in seconds
        
        % Load raw EEG
        raw_filename = [subj_id, '_all.set'];
        raw_full = fullfile(subj_path, raw_filename);
        
        if ~exist(raw_full, 'file')
            warning('Missing raw file for %s: %s', subj_id, raw_filename); 
            continue;
        end
        
        try
            EEG_Raw = pop_loadset(raw_filename, subj_path);
            
            % Find all FS (Fixation Start) events
            ev_types = {EEG_Raw.event.type};
            fs_indices = find(strcmp(ev_types, 'FS'));
            fs_latencies = [EEG_Raw.event(fs_indices).latency];
            
            if isempty(fs_indices)
                warning('No FS events found for %s. Skipping.', subj_id);
                continue;
            end
            
            fprintf('    Found %d fixation events. Subtracting FRP template...\n', length(fs_indices));
            
            % Initialize prediction signal (same size as raw data)
            n_ch = size(EEG_Raw.data, 1);
            n_samples = size(EEG_Raw.data, 2);
            srate = EEG_Raw.srate;
            prediction = zeros(n_ch, n_samples);
            
            % Convert FRP time to samples (relative to event, can be negative)
            frp_samples_rel = round(frp_time * srate);  % e.g., [-250, -245, ..., 400]
            
            % For each FS event, add the FRP template to the prediction
            for ev = 1:length(fs_indices)
                event_sample = round(fs_latencies(ev));
                
                % Calculate absolute sample positions in continuous data
                % frp_samples_rel can be negative (before event) or positive (after event)
                data_samples = event_sample + frp_samples_rel;
                
                % Find valid indices (within data bounds)
                valid_idx = data_samples >= 1 & data_samples <= n_samples;
                
                if sum(valid_idx) == 0
                    continue;  % Skip if no valid samples
                end
                
                % Get the valid sample positions and corresponding FRP template indices
                valid_data_samples = data_samples(valid_idx);
                valid_frp_indices = find(valid_idx);
                
                % Add FRP template to prediction (accumulate for overlapping windows)
                for k = 1:length(valid_data_samples)
                    ds = valid_data_samples(k);
                    fi = valid_frp_indices(k);
                    prediction(:, ds) = prediction(:, ds) + frp_template(:, fi);
                end
            end
            
            % Subtract prediction from raw data
            EEG_Res = EEG_Raw;
            EEG_Res.data = EEG_Raw.data - prediction;
            EEG_Res.setname = [subj_id, '_residuals'];
            EEG_Res.comments = 'Unfold Residuals: Raw - Average FRP Template (sliding window)';
            
            % Sanity Check: Variance Reduction
            var_raw = var(EEG_Raw.data(:));
            var_res = var(EEG_Res.data(:));
            red = (1 - (var_res/var_raw))*100;
            fprintf('    Variance Reduction: %.2f%%\n', red);
            
            pop_saveset(EEG_Res, 'filename', [subj_id, '_residuals.set'], 'filepath', subj_path);
            fprintf('    Saved residuals for %s\n', subj_id);
            
        catch ME
            warning('Error on %s: %s', subj_id, ME.message);
            for k = 1:length(ME.stack)
                fprintf('      %s (line %d)\n', ME.stack(k).name, ME.stack(k).line);
            end
        end
    end
end

%% ========================================================================
%% SUB-FUNCTION 2: CALCULATE INDUCED POWER
%% ========================================================================
function all_results = calculate_power(data_path, epoch_win, band)
    fprintf('\n--- Step 2: Calculating Induced Alpha Power ---\n');
    
    subject_dirs = dir(fullfile(data_path, 's*'));
    subject_dirs = subject_dirs([subject_dirs.isdir]);
    
    all_results = repmat(struct('id', [], 'time', [], 'mw', [], 'nomw', [], 'ch_labels', []), 1, length(subject_dirs));
    
    for i = 1:length(subject_dirs)
        subj_id = subject_dirs(i).name;
        fprintf('  Subject %s... ', subj_id);
        
        % Load Residuals
        res_file = fullfile(data_path, subj_id, 'eeg', '/unfold_analysis', [subj_id, '_residuals.set']);
        if ~exist(res_file, 'file'), fprintf('No residual file.\n'); continue; end
        
        try
            EEG = pop_loadset(res_file);
            if ~isfield(EEG.event, 'is_mw'), fprintf('No is_mw field.\n'); continue; end
            
            % --- Filtering Logic (Page Start 10 -> End 30) ---
            ev_types = {EEG.event.type};
            ev_lats = [EEG.event.latency];
            
            % Robust number parsing
            num_types = nan(size(ev_types));
            if isnumeric(ev_types{1})
                num_types = [EEG.event.type];
            else
                for k=1:length(ev_types)
                    val = ev_types{k};
                    if ischar(val) || isstring(val)
                        vc = regexprep(char(val), '[^0-9]', '');
                        if ~isempty(vc)
                            num_types(k) = str2double(vc);
                        end
                    elseif isnumeric(val)
                        num_types(k) = val;
                    end
                end
            end
            
            page_starts = ev_lats(num_types == 10);
            page_ends = ev_lats(num_types == 30 | num_types == 40 | num_types == 5);
            
            valid_fs = [];
            for e = 1:length(EEG.event)
                if strcmp(EEG.event(e).type, 'FS')
                    lat = EEG.event(e).latency;
                    % Find nearest preceding start
                    prev_start = find(page_starts < lat, 1, 'last');
                    if ~isempty(prev_start)
                        ps = page_starts(prev_start);
                        % Find nearest following end
                        next_end = find(page_ends > ps, 1, 'first');
                        if ~isempty(next_end)
                            pe = page_ends(next_end);
                            if lat < pe, valid_fs = [valid_fs, e]; end
                        end
                    end
                end
            end
            
            if isempty(valid_fs), fprintf('No valid fixations.\n'); continue; end
            
            % --- Epoching ---
            EEG_Clean = EEG;
            EEG_Clean.event = EEG.event(valid_fs); % Keep only valid events
            EEG_Ep = pop_epoch(EEG_Clean, {}, epoch_win, 'verbose', 'no');
            
            if isempty(EEG_Ep.data), fprintf('Epoching failed.\n'); continue; end
            
            % --- Split MW/NoMW ---
            mw_idx = []; nomw_idx = [];
            for ep = 1:EEG_Ep.trials
                % Find locking event (latency ~0)
                ep_ev_lats = [EEG_Ep.epoch(ep).eventlatency{:}];
                zero_idx = find(abs(ep_ev_lats) < 20, 1);
                
                if ~isempty(zero_idx)
                    ep_ev_indices = EEG_Ep.epoch(ep).event;
                    target_ev_idx = ep_ev_indices(zero_idx);
                    
                    if isfield(EEG_Ep.event, 'is_mw')
                        if EEG_Ep.event(target_ev_idx).is_mw == 1, mw_idx=[mw_idx, ep];
                        else, nomw_idx=[nomw_idx, ep]; end
                    end
                end
            end
            
            % --- Power Calc (400ms win, 20ms step) ---
            srate = EEG.srate;
            [y_mw, t_vec] = get_power(EEG_Ep.data(:,:,mw_idx), srate, band, epoch_win);
            [y_nomw, ~]   = get_power(EEG_Ep.data(:,:,nomw_idx), srate, band, epoch_win);
            
            all_results(i).id = subj_id;
            all_results(i).time = t_vec;
            all_results(i).mw = y_mw;
            all_results(i).nomw = y_nomw;
            all_results(i).ch_labels = {EEG.chanlocs.labels};
            
            fprintf('OK (%d MW, %d OnTask)\n', length(mw_idx), length(nomw_idx));
            
        catch ME
            fprintf('Error: %s\n', ME.message);
        end
    end
    
    valid = ~cellfun(@isempty, {all_results.id});
    all_results = all_results(valid);
end

function [p_avg, t_centers] = get_power(data, srate, band, win)
    if isempty(data), p_avg=[]; t_centers=[]; return; end
    [n_ch, n_time, n_tr] = size(data);
    
    % 400ms Window, 20ms Step
    w_pts = round(0.4 * srate);
    s_pts = round(0.02 * srate);
    
    idx_s = floor(w_pts/2) + 1;
    idx_e = n_time - ceil(w_pts/2) + 1;
    c_idxs = idx_s:s_pts:idx_e;
    
    t_raw = linspace(win(1), win(2), n_time);
    t_centers = t_raw(c_idxs);
    
    n_wins = length(c_idxs);
    sum_pow = zeros(n_ch, n_wins);
    
    nfft = 2^nextpow2(w_pts);
    f = srate*(0:nfft/2)/nfft;
    f_idx = f>=band(1) & f<=band(2);
    h_win = hamming(w_pts)';
    
    for tr = 1:n_tr
        sig = squeeze(data(:,:,tr));
        tmp = nan(n_ch, n_wins);
        has_nan = false;
        
        for k = 1:n_wins
            c = c_idxs(k);
            i1 = round(c - w_pts/2); i2 = round(c + w_pts/2 - 1);
            seg = sig(:, i1:i2);
            if any(isnan(seg(:))), has_nan=true; break; end
            
            seg = (seg - mean(seg,2)) .* h_win;
            Y = fft(seg, nfft, 2);
            
            % --- CORRECTED POWER CALCULATION ---
            % Scale by N/2 to get amplitude, square for power
            P = mean(abs(Y(:,f_idx)/(w_pts/2)).^2, 2); 
            tmp(:, k) = 10*log10(P); % dB
        end
        if ~has_nan, sum_pow = sum_pow + tmp; end
    end
    p_avg = sum_pow / n_tr;
end

%% ========================================================================
%% SUB-FUNCTION 3: GENERAL DIAGNOSTICS (PSD Plots)
%% ========================================================================
function plot_general_diagnostics(data_path)
    fprintf('\n--- Step 3: Generating General EEG Plots (PSD) ---\n');
    plot_dir = fullfile(data_path, 'Plots', 'Diagnostics_PSD');
    if ~exist(plot_dir, 'dir'), mkdir(plot_dir); end
    
    subject_dirs = dir(fullfile(data_path, 's*'));
    subject_dirs = subject_dirs([subject_dirs.isdir]);
    
    for i = 1:length(subject_dirs)
        subj_id = subject_dirs(i).name;
        res_file = fullfile(data_path, subj_id, 'eeg', '/unfold_analysis', [subj_id, '_residuals.set']);
        if ~exist(res_file, 'file'), continue; end
        
        try
            EEG = pop_loadset(res_file);
            h = figure('Visible', 'off', 'Position', [100 100 1200 800]);
            pop_spectopo(EEG, 1, [], 'EEG', 'freq', [10], 'plotchan', 0, 'percent', 20);
            title(['PSD: ' subj_id ' (Residuals)'], 'Interpreter', 'none');
            saveas(h, fullfile(plot_dir, [subj_id, '_PSD.png']));
            close(h);
            fprintf('  Saved PSD for %s\n', subj_id);
        catch ME
            fprintf('  Failed plotting %s: %s\n', subj_id, ME.message);
        end
    end
end

%% ========================================================================
%% SUB-FUNCTION 4: VISUALIZATION OF RESULTS
%% ========================================================================
function plot_results(res)
    fprintf('\n--- Step 4: Generating Group Plots ---\n');
    
    n_sub = length(res);
    n_ch = size(res(1).mw, 1);
    labels = res(1).ch_labels;
    time = res(1).time;
    n_t = length(time);
    
    % Aggregation
    dat_mw = nan(n_sub, n_ch, n_t);
    dat_nomw = nan(n_sub, n_ch, n_t);
    
    for i = 1:n_sub
        if ~isempty(res(i).mw)
            dat_mw(i,:,:) = res(i).mw;
            dat_nomw(i,:,:) = res(i).nomw;
        end
    end
    
    % --- PLOT 1: TIME COURSE ---
    figure('Name', 'Induced Alpha Time Course', 'Color', 'w', 'Position', [10, 10, 1400, 900]);
    n_c = ceil(sqrt(n_ch)); n_r = ceil(n_ch/n_c);
    
    % Stats
    p_vals = nan(n_ch, n_t);
    for c = 1:n_ch
        for t = 1:n_t
            [~, p_vals(c,t)] = ttest(dat_mw(:,c,t), dat_nomw(:,c,t));
        end
    end
    
    if exist('mafdr','file'), p_fdr = reshape(mafdr(p_vals(:),'BHFDR',true), n_ch, n_t);
    else, p_fdr = p_vals; end
    
    % Means/SEMs
    mu_mw = squeeze(mean(dat_mw, 1, 'omitnan'));
    sem_mw = squeeze(std(dat_mw,0,1,'omitnan'))/sqrt(n_sub);
    mu_nomw = squeeze(mean(dat_nomw, 1, 'omitnan'));
    sem_nomw = squeeze(std(dat_nomw,0,1,'omitnan'))/sqrt(n_sub);
    
    for c = 1:n_ch
        subplot(n_r, n_c, c); hold on;
        fill([time fliplr(time)], [mu_nomw(c,:)+sem_nomw(c,:) fliplr(mu_nomw(c,:)-sem_nomw(c,:))], [0.6 0.6 0.6], 'FaceAlpha',0.3,'EdgeColor','none');
        fill([time fliplr(time)], [mu_mw(c,:)+sem_mw(c,:) fliplr(mu_mw(c,:)-sem_mw(c,:))], [0 0 0], 'FaceAlpha',0.3,'EdgeColor','none');
        plot(time, mu_nomw(c,:), 'color', [0.4 0.4 0.4], 'linewidth', 1.5);
        plot(time, mu_mw(c,:), 'k', 'linewidth', 1.5);
        
        sig = p_fdr(c,:) < 0.05;
        if any(sig)
            y_lims = ylim;
            plot(time(sig), repmat(y_lims(2),1,sum(sig)), 'r.', 'markersize', 5);
        end
        title(labels{c}, 'FontSize', 8); xline(0, ':'); axis tight;
        if c == 1, ylabel('dB'); end
    end
    sgtitle('Induced Alpha Power Time Course (Raw - Model)');
    
    % --- PLOT 2: BAR CHARTS (PRE-FIXATION) ---
    figure('Name', 'Induced Alpha Bars', 'Color', 'w', 'Position', [50, 50, 1400, 900]);
    
    idx_pre = time < 0;
    
    bar_mw = squeeze(mean(dat_mw(:,:,idx_pre), 3, 'omitnan'));
    bar_nomw = squeeze(mean(dat_nomw(:,:,idx_pre), 3, 'omitnan'));
    
    [~, p_bar] = ttest(bar_mw, bar_nomw);
    if exist('mafdr','file'), p_bar_fdr = mafdr(p_bar, 'BHFDR', true); else, p_bar_fdr = p_bar; end
    
    mu_b_mw = mean(bar_mw, 1, 'omitnan');
    sem_b_mw = std(bar_mw,0,1,'omitnan')/sqrt(n_sub);
    mu_b_nomw = mean(bar_nomw, 1, 'omitnan');
    sem_b_nomw = std(bar_nomw,0,1,'omitnan')/sqrt(n_sub);
    
    for c = 1:n_ch
        subplot(n_r, n_c, c); hold on;
        b = bar([1 2], [mu_b_mw(c) mu_b_nomw(c)], 'EdgeColor','none');
        b.FaceColor = 'flat'; b.CData(1,:) = [0 0 0]; b.CData(2,:) = [0.6 0.6 0.6];
        errorbar([1 2], [mu_b_mw(c) mu_b_nomw(c)], [sem_b_mw(c) sem_b_nomw(c)], 'k.', 'LineWidth', 1.5);
        
        if p_bar_fdr(c) < 0.05
            txt = '*'; if p_bar_fdr(c)<0.01, txt='**'; end
            text(1.5, max([mu_b_mw(c) mu_b_nomw(c)])+0.5, txt, 'HorizontalAlignment','center', 'FontSize', 12);
        end
        title(labels{c}, 'FontSize', 8); set(gca, 'XTick', []);
    end
    sgtitle('Pre-Fixation Alpha Power (Baseline State)');
end
