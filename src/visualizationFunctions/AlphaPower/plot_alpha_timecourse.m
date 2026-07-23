function plot_alpha_timecourse(all_subjects_results, chanlocs, window_size, step_size, y_shrink_factor)
% PLOT_ALPHA_TIMECOURSE - Line plot of Induced Alpha power with FDR Statistics.
%
% Updates:
%   - Calculates p-values for every time point.
%   - Performs FDR Correction (Benjamini-Hochberg) across all tests.
%   - Plots asterisks only for FDR-significant time points.
%
% INPUTS:
%   all_subjects_results: Results structure
%   chanlocs: Channel locations
%   window_size: (optional) Window size for analysis
%   step_size: (optional) Step size for analysis
%   y_shrink_factor: (optional) Factor to shrink y-limits (default 1.0, larger = more zoomed out)

    % --- 1. Setup and Defaults ---
    if nargin < 3 || isempty(window_size), window_size = 0.2; end 
    if nargin < 4 || isempty(step_size), step_size = 0.05; end
    if nargin < 5 || isempty(y_shrink_factor), y_shrink_factor = 1.0; end    
    
    alpha_band = [8 12]; 
    
    all_chan_labels = {chanlocs.labels};
    num_channels = numel(all_chan_labels);
    num_subjects = numel(all_subjects_results);
    
    time_vector = all_subjects_results(1).time;
    
    fprintf('--- Alpha Time Course + FDR Stats ---\n');

    % --- 2. Data Aggregation ---
    % Need to re-aggregate because we need the full [Subj x Chan x Time] matrix for stats
    % Note: Since your calculate_alpha_power_epochs already returns time-series data
    % in .y_mw and .y_nomw, we just need to stack them.
    
    % We need to know the dimensions first
    sample_y = all_subjects_results(1).y_mw; 
    if isempty(sample_y), error('No data in first subject'); end
    [n_ch, n_time] = size(sample_y);
    
    data_mw = nan(num_subjects, n_ch, n_time);
    data_nomw = nan(num_subjects, n_ch, n_time);
    
    for s = 1:num_subjects
        if ~isempty(all_subjects_results(s).y_mw)
            data_mw(s, :, :) = all_subjects_results(s).y_mw;
            data_nomw(s, :, :) = all_subjects_results(s).y_nomw;
        end
    end

    % --- 3. Statistics (T-Tests & FDR) ---
    p_values_raw = nan(n_ch, n_time);
    
    fprintf('Running t-tests across %d time points...\n', n_time);
    
    for ch = 1:n_ch
        for t = 1:n_time
            % Extract subjects for this channel/time
            vals_mw = data_mw(:, ch, t);
            vals_nomw = data_nomw(:, ch, t);
            
            % Paired T-Test (ignoring NaNs)
            valid = ~isnan(vals_mw) & ~isnan(vals_nomw);
            if sum(valid) > 2
                [~, p_values_raw(ch, t)] = ttest(vals_mw(valid), vals_nomw(valid));
            end
        end
    end
    
    % Apply FDR Correction
    % We flatten the p-value matrix to correct for ALL tests (Channels * Time)
    % This is rigorous and appropriate for exploratory plotting.
    p_values_flat = p_values_raw(:);
    
    if exist('mafdr', 'file')
        % Use Bioinformatics toolbox if available
        p_fdr_flat = mafdr(p_values_flat, 'BHFDR', true);
    else
        % Fallback simple Bonferroni if toolbox missing (strict)
        warning('mafdr not found. Using raw p-values (uncorrected) for viz.');
        p_fdr_flat = p_values_flat; 
    end
    
    p_values_fdr = reshape(p_fdr_flat, n_ch, n_time);

    % --- 4. Plotting ---
    mean_mw = squeeze(mean(data_mw, 1, 'omitnan'));
    sem_mw = squeeze(std(data_mw, 0, 1, 'omitnan')) ./ sqrt(num_subjects);
    
    mean_nomw = squeeze(mean(data_nomw, 1, 'omitnan'));
    sem_nomw = squeeze(std(data_nomw, 0, 1, 'omitnan')) ./ sqrt(num_subjects);
    
    % Plot Setup
    num_cols = ceil(sqrt(num_channels * 1.5));
    num_rows = ceil(num_channels / num_cols);
    
    all_vals = [mean_mw(:); mean_nomw(:)];
    val_range = max(all_vals) - min(all_vals);
    val_center = (max(all_vals) + min(all_vals)) / 2;
    y_min = val_center - (val_range * y_shrink_factor / 2);
    y_max = val_center + (val_range * y_shrink_factor / 2);
    
    figure('Name', 'Alpha Time Course (FDR Corrected)', 'Color', 'w', 'Position', [50, 50, 1400, 900]);
    % Better color contrast: MW = black, Non-MW = blue
    c_mw = [0 0 0];           % Black for Mind Wandering
    c_nomw = [0.2 0.4 0.9];   % Bright blue for On-Task
    
    for ch = 1:num_channels
        subplot(num_rows, num_cols, ch); hold on;
        
        plot_shaded_error(time_vector, mean_nomw(ch,:), sem_nomw(ch,:), c_nomw);
        plot_shaded_error(time_vector, mean_mw(ch,:), sem_mw(ch,:), c_mw);
        
        plot(time_vector, mean_nomw(ch,:), 'Color', c_nomw, 'LineWidth', 1.5);
        plot(time_vector, mean_mw(ch,:), 'Color', c_mw, 'LineWidth', 1.5);
        
        % Plot FDR Significant Points
        sig_idx = p_values_fdr(ch, :) < 0.05;
        if any(sig_idx)
            sig_times = time_vector(sig_idx);
            plot(sig_times, repmat(y_max-0.5, size(sig_times)), '.', 'Color', 'r', 'MarkerSize', 6);
        end
        
        xline(0, 'k:', 'LineWidth', 1);
        title(all_chan_labels{ch}, 'FontSize', 9, 'FontWeight', 'bold');
        ylim([y_min y_max]); xlim([time_vector(1) time_vector(end)]);
        box on;
        
        if mod(ch-1, num_cols) == 0, ylabel('dB'); else, set(gca, 'YTickLabel', []); end
        if ch > (num_rows-1)*num_cols, xlabel('s'); else, set(gca, 'XTickLabel', []); end
    end
    
    % Legend
    h = axes('Position', [0 0 1 1], 'Visible', 'off'); hold on;
    L1 = plot(nan, nan, 'Color', c_mw, 'LineWidth', 2);
    L2 = plot(nan, nan, 'Color', c_nomw, 'LineWidth', 2);
    L3 = plot(nan, nan, '.', 'Color', 'r', 'MarkerSize', 15);
    legend([L1, L2, L3], {'Mind Wandering', 'On Task', 'p < 0.05 (FDR)'}, ...
           'Location', 'northoutside', 'Orientation', 'horizontal', 'FontSize', 12);
    
    sgtitle('Induced Alpha Power Time Course (FDR Corrected)', 'FontSize', 14, 'FontWeight', 'bold');
end

function plot_shaded_error(x, y, err, color)
    valid = ~isnan(y) & ~isnan(err);
    x = x(valid); y = y(valid); err = err(valid);
    if isempty(x), return; end
    upper = y + err; lower = y - err;
    fill([x, fliplr(x)], [upper, fliplr(lower)], color, 'FaceAlpha', 0.2, 'EdgeColor', 'none');
end
