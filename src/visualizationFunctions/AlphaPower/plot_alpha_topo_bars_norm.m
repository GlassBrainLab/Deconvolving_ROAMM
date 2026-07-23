function plot_alpha_topo_bars_norm(all_subjects_results, chanlocs)
% PLOT_ALPHA_TOPO_BARS_NORM - Alpha power with Baseline Normalization.
%
% This function calculates Alpha power (8-12 Hz) and applies Decibel (dB)
% Baseline Normalization as described in Morales & Bowers (2022).
%
% Normalization Formula: 
%   dB = 10*log10(Activity) - 10*log10(Baseline)
%
% Usage:
%   plot_alpha_topo_bars_norm(all_subjects_results, EEG.chanlocs);

    % --- 1. Setup and Parameters ---
    alpha_band = [8 12]; 
    baseline_window = [-0.5 -0.1]; % 500ms to 100ms before fixation 
    
    if isempty(chanlocs)
        error('chanlocs structure is empty. Please provide EEG.chanlocs.');
    end
    
    all_chan_labels = {chanlocs.labels};
    num_channels = numel(all_chan_labels);
    
    % Extract time info
    if ~isfield(all_subjects_results(1), 'time')
        error('all_subjects_results must contain a .time field');
    end
    time_vector = all_subjects_results(1).time;
    dt = time_vector(2) - time_vector(1);
    srate = 1 / dt;
    
    fprintf('--- Alpha Analysis with Baseline Normalization ---\n');
    fprintf('Baseline Window: %.0f ms to %.0f ms\n', baseline_window(1)*1000, baseline_window(2)*1000);
    
    % Define Indices
    base_idx = time_vector >= baseline_window(1) & time_vector <= baseline_window(2);
    pre_idx = time_vector < 0; % Standard Pre-fixation window for comparison
    post_idx = time_vector >= 0 & time_vector <= 0.8; 
    
    num_subjects = numel(all_subjects_results);
    
    % Storage
    norm_mw_pre = nan(num_subjects, num_channels);
    norm_nomw_pre = nan(num_subjects, num_channels);
    norm_mw_post = nan(num_subjects, num_channels);
    norm_nomw_post = nan(num_subjects, num_channels);

    % --- 2. Main Calculation Loop ---
    fprintf('Calculating normalized power for %d subjects...\n', num_subjects);
    
    for s = 1:num_subjects
        if isempty(all_subjects_results(s).y_mw) || isempty(all_subjects_results(s).y_nomw)
            continue; 
        end
        
        for ch = 1:num_channels
            % --- Extract Raw Data ---
            sig_mw = all_subjects_results(s).y_mw(ch, :);
            sig_nomw = all_subjects_results(s).y_nomw(ch, :);
            
            % --- 1. Calculate Baseline Power (dB) ---
            % We calculate the absolute power in the baseline window first
            [base_db_mw, ~] = get_band_power(sig_mw(base_idx), srate, alpha_band);
            [base_db_nomw, ~] = get_band_power(sig_nomw(base_idx), srate, alpha_band);
            
            % --- 2. Calculate Activity Power (dB) ---
            [pre_db_mw, ~] = get_band_power(sig_mw(pre_idx), srate, alpha_band);
            [pre_db_nomw, ~] = get_band_power(sig_nomw(pre_idx), srate, alpha_band);
            
            [post_db_mw, ~] = get_band_power(sig_mw(post_idx), srate, alpha_band);
            [post_db_nomw, ~] = get_band_power(sig_nomw(post_idx), srate, alpha_band);
            
            % --- 3. Apply Normalization (Activity - Baseline) ---
            % Formula: 10log10(Act/Base) == 10log10(Act) - 10log10(Base)
            norm_mw_pre(s, ch) = pre_db_mw - base_db_mw;
            norm_nomw_pre(s, ch) = pre_db_nomw - base_db_nomw;
            
            norm_mw_post(s, ch) = post_db_mw - base_db_mw;
            norm_nomw_post(s, ch) = post_db_nomw - base_db_nomw;
        end
    end

    % --- 3. Statistics ---
    fprintf('Running statistics...\n');
    [stats_pre] = run_statistics(norm_mw_pre, norm_nomw_pre, num_channels);
    [stats_post] = run_statistics(norm_mw_post, norm_nomw_post, num_channels);

    % --- 4. Plotting ---
    % Adjust limits for normalized data (likely centered around 0)
    all_vals = [stats_pre.means(:); stats_post.means(:)];
    if ~isempty(all_vals) && ~all(isnan(all_vals))
        y_max = ceil(max(abs(all_vals))) + 1; 
        ylims = [-y_max, y_max]; % Symmetric around 0 looks best for normalized data
    else
        ylims = [-3 3];
    end
    
    plot_grid('Alpha (Norm): Pre-Fixation (Change from Baseline)', stats_pre, all_chan_labels, ylims);
    plot_grid('Alpha (Norm): Post-Fixation (Change from Baseline)', stats_post, all_chan_labels, ylims);
    
    fprintf('--- Done. ---\n');
end

%% --- Helper Functions ---

function [band_power_db, freqs] = get_band_power(signal, srate, freq_band)
    L = length(signal);
    if L < 10, band_power_db = NaN; freqs = []; return; end
    
    % Remove DC
    signal = signal - mean(signal);
    
    % Hamming Window
    win = hamming(L)';
    signal_win = signal .* win;
    
    % FFT
    nfft = 2^nextpow2(L);
    Y = fft(signal_win, nfft);
    P2 = abs(Y/L);
    P1 = P2(1:nfft/2+1);
    P1(2:end-1) = 2*P1(2:end-1);
    
    f = srate * (0:(nfft/2)) / nfft;
    idx = f >= freq_band(1) & f <= freq_band(2);
    
    if sum(idx) == 0
        band_power_db = NaN;
    else
        raw_power = mean(P1(idx).^2); 
        band_power_db = 10 * log10(raw_power); % Absolute dB
    end
    freqs = f;
end

function stats = run_statistics(data_mw, data_nomw, num_channels)
    stats.p_vals = nan(1, num_channels);
    stats.mean_mw = nan(1, num_channels);
    stats.mean_nomw = nan(1, num_channels);
    stats.sem_mw = nan(1, num_channels);
    stats.sem_nomw = nan(1, num_channels);
    
    for i = 1:num_channels
        mw = data_mw(:, i);
        nomw = data_nomw(:, i);
        valid = ~isnan(mw) & ~isnan(nomw);
        
        if sum(valid) > 2
            [~, stats.p_vals(i)] = ttest(mw(valid), nomw(valid));
            stats.mean_mw(i) = mean(mw(valid));
            stats.mean_nomw(i) = mean(nomw(valid));
            stats.sem_mw(i) = std(mw(valid)) / sqrt(sum(valid));
            stats.sem_nomw(i) = std(nomw(valid)) / sqrt(sum(valid));
        end
    end
    
    if exist('mafdr', 'file')
        stats.p_fdr = mafdr(stats.p_vals, 'BHFDR', true);
    else
        stats.p_fdr = stats.p_vals;
    end
    stats.means = [stats.mean_mw(:); stats.mean_nomw(:)];
end

function plot_grid(fig_name, stats, labels, ylims)
    num_channels = length(labels);
    cols = ceil(sqrt(num_channels));
    rows = ceil(num_channels / cols);
    
    figure('Name', fig_name, 'Color', 'w', 'Position', [50, 50, 1200, 800]);
    c_mw = [0 0 0]; c_nomw = [0.6 0.6 0.6];
    
    for i = 1:num_channels
        subplot(rows, cols, i); hold on;
        if isnan(stats.mean_mw(i)), continue; end
        
        bar(1, stats.mean_mw(i), 'FaceColor', c_mw, 'EdgeColor', 'none', 'BarWidth', 0.6);
        bar(2, stats.mean_nomw(i), 'FaceColor', c_nomw, 'EdgeColor', 'none', 'BarWidth', 0.6);
        errorbar(1, stats.mean_mw(i), stats.sem_mw(i), 'k', 'LineWidth', 1.5);
        errorbar(2, stats.mean_nomw(i), stats.sem_nomw(i), 'k', 'LineWidth', 1.5);
        
        p = stats.p_fdr(i);
        if p < 0.05
            sig_txt = '*';
            if p < 0.01, sig_txt = '**'; end
            if p < 0.001, sig_txt = '***'; end
            y_star = max([stats.mean_mw(i), stats.mean_nomw(i)]) + 0.5;
            text(1.5, y_star, sig_txt, 'HorizontalAlignment', 'center', 'FontWeight', 'bold');
        end
        
        title(labels{i}, 'FontSize', 10);
        set(gca, 'XTick', [], 'YLim', ylims);
        if mod(i-1, cols) == 0, ylabel('dB (Rel. Base)'); else, set(gca, 'YTickLabel', []); end
    end
    sgtitle(fig_name, 'FontSize', 14, 'FontWeight', 'bold');
end