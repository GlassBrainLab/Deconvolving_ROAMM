function plot_topo_timeseries(all_subjects_results, chanlocs, time_window_ms, fdr_correction)
% PLOT_TOPO_TIMESERIES - Creates a time-series of statistical topography maps.
%
% The figure displays the evolution of the scalp topography over time.
% The rows represent:
%   1. Difference wave (Mind Wandering - On Task)
%   2. Uncorrected p-values from a paired t-test
%   3. (Optional) FDR-corrected p-values
%
% Usage:
%   % Plot with FDR correction (3 rows)
%   plot_topo_timeseries(all_subjects_results, EEG.chanlocs, 50, true);
%
%   % Plot without FDR correction (2 rows)
%   plot_topo_timeseries(all_subjects_results, EEG.chanlocs, 50, false);
%
% Inputs:
%   all_subjects_results - Struct array with results for each subject from Unfold.
%   chanlocs             - EEGLAB channel location structure.
%   time_window_ms       - The width of each time frame for the topoplots (e.g., 50).
%   fdr_correction       - Boolean (true/false) to include the FDR-corrected p-value row.

    % --- 0. Input Handling ---
    if nargin < 4
        fdr_correction = true; % Default to plotting FDR if not specified
    end

    % --- 1. Data Preparation ---
    fprintf('Preparing data across all subjects...\n');
    time_vector = all_subjects_results(1).time;
    num_subjects = numel(all_subjects_results);
    num_channels = size(all_subjects_results(1).y_mw, 1);

    all_subject_data_mw = nan(num_subjects, num_channels, numel(time_vector));
    all_subject_data_nomw = nan(num_subjects, num_channels, numel(time_vector));
    for s = 1:num_subjects
        if isfield(all_subjects_results(s), 'y_mw') && ~isempty(all_subjects_results(s).y_mw)
            all_subject_data_mw(s, :, :) = all_subjects_results(s).y_mw;
            all_subject_data_nomw(s, :, :) = all_subjects_results(s).y_nomw;
        end
    end
    
    grand_avg_mw = squeeze(mean(all_subject_data_mw, 1, 'omitnan'));
    grand_avg_nomw = squeeze(mean(all_subject_data_nomw, 1, 'omitnan'));
    grand_avg_diff = grand_avg_mw - grand_avg_nomw;

    % --- 2. Define Time Frames and Figure Layout ---
    time_window_sec = time_window_ms / 1000;
    start_times = time_vector(1):time_window_sec:time_vector(end)-time_window_sec;
    n_frames = length(start_times);

    figure('Name', 'Topography Time-Series', 'Color', 'w', 'Position', [50, 50, 1800, 600]);
    
    % *** MODIFICATION: Conditional layout based on fdr_correction flag ***
    if fdr_correction
        num_rows = 3;
        fprintf('Layout: 3 rows (Difference, p-uncorrected, p-FDR)\n');
    else
        num_rows = 2;
        fprintf('Layout: 2 rows (Difference, p-uncorrected)\n');
    end
    tiledlayout(num_rows, n_frames, 'TileSpacing', 'compact', 'Padding', 'compact');
    
    % --- 3. Pre-calculate global color limits ---
    max_abs_diff = max(abs(grand_avg_diff(:)));
    
    fprintf('Calculating and plotting %d topography frames...\n', n_frames);

    % --- 4. Loop through frames and plot topographies ---
    for k = 1:n_frames
        start_t = start_times(k);
        end_t = start_t + time_window_sec;
        time_idx = time_vector >= start_t & time_vector < end_t;
        
        subject_data_mw_win = squeeze(mean(all_subject_data_mw(:, :, time_idx), 3, 'omitnan'));
        subject_data_nomw_win = squeeze(mean(all_subject_data_nomw(:, :, time_idx), 3, 'omitnan'));

        p_vals_uncorrected = nan(1, num_channels);
        for chan = 1:num_channels
            [~, p_vals_uncorrected(chan)] = ttest(subject_data_mw_win(:, chan), subject_data_nomw_win(:, chan));
        end
        
        topo_diff_win = mean(grand_avg_diff(:, time_idx), 2);
        
        % --- ROW 1: Plot the difference topography ---
        ax1 = nexttile(k);
        topoplot(topo_diff_win, chanlocs, 'maplimits', [-max_abs_diff, max_abs_diff], 'electrodes', 'on');
        title(sprintf('%.0f-%.0f ms', start_t*1000, end_t*1000), 'fontsize', 18);
        if k == 1, ylabel('Difference'); end

        % --- ROW 2: Plot the uncorrected p-value topography ---
        ax2 = nexttile(n_frames + k);
        topoplot(p_vals_uncorrected, chanlocs, 'maplimits', [0 0.1], 'electrodes', 'on');
        if k == 1, ylabel('p-value (uncorr.)'); end

        % *** MODIFICATION: Only plot the 3rd row if fdr_correction is true ***
        if fdr_correction
            p_vals_fdr = mafdr(p_vals_uncorrected, 'BHFDR', true);
            ax3 = nexttile(2 * n_frames + k);
            topoplot(p_vals_fdr, chanlocs, 'maplimits', [0 0.1], 'electrodes', 'off');
            if k == 1, ylabel('p-value (FDR)'); end
        end
    end
    
    % --- 5. Add colorbars and their labels ---
    cb1 = colorbar(ax1); cb1.Layout.Tile = 'east';
    ylabel(cb1, 'Amplitude (\muV)');
    
    cb2 = colorbar(ax2); cb2.Layout.Tile = 'east';
    ylabel(cb2, 'p-value');
    
    % *** MODIFICATION: Only create the 3rd colorbar if its axes exist ***
    if fdr_correction
        cb3 = colorbar(ax3); cb3.Layout.Tile = 'east';
        ylabel(cb3, 'p-value (FDR-corrected)');
    end
    
    fprintf('--- Visualization complete. ---\n');
end