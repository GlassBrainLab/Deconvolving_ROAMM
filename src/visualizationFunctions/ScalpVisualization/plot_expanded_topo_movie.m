function plot_expanded_topo_movie(all_subjects_results, chanlocs, time_window_ms, fdr_correction)
% PLOT_EXPANDED_TOPOGRAPHY_MOVIE - Creates a detailed visualization combining
% grand-average waveforms with a time-series of statistical topography maps.
%
% Usage:
%   plot_expanded_topography_movie(all_subjects_results, EEG.chanlocs, 50, true);
%
% Inputs:
%   all_subjects_results - Struct array with results for each subject from Unfold.
%   chanlocs             - EEGLAB channel location structure.
%   time_window_ms       - The width of each time frame for the topoplots (e.g., 50).
%   fdr_correction       - Boolean (true/false) to apply FDR correction to p-values.

    % --- 1. Data Preparation ---
    fprintf('Preparing data across all subjects...\n');
    time_vector = all_subjects_results(1).time;
    num_subjects = numel(all_subjects_results);
    num_channels = size(all_subjects_results(1).y_mw, 1);
    num_timepoints = numel(time_vector);
    
    all_subject_data_mw = nan(num_subjects, num_channels, num_timepoints);
    all_subject_data_nomw = nan(num_subjects, num_channels, num_timepoints);
    valid_subjects = 0;
    for s = 1:num_subjects
        if isfield(all_subjects_results(s), 'y_mw') && ~isempty(all_subjects_results(s).y_mw)
            valid_subjects = valid_subjects + 1;
            all_subject_data_mw(s, :, :) = all_subjects_results(s).y_mw;
            all_subject_data_nomw(s, :, :) = all_subjects_results(s).y_nomw;
        end
    end
    fprintf('Found valid data for %d subjects.\n', valid_subjects);
    
    grand_avg_mw = squeeze(mean(all_subject_data_mw, 1, 'omitnan'));
    grand_avg_nomw = squeeze(mean(all_subject_data_nomw, 1, 'omitnan'));
    grand_avg_diff = grand_avg_mw - grand_avg_nomw;

    % --- 2. Define Time Frames for the Movie ---
    time_window_sec = time_window_ms / 1000;
    start_times = time_vector(1):time_window_sec:time_vector(end)-time_window_sec;
    n_frames = length(start_times);

    % --- 3. Create the Figure and Layout ---
    figure('Name', 'Expanded Topography Movie', 'Color', 'w', 'Position', [50, 50, 1800, 900]);
    t = tiledlayout(4, n_frames, 'TileSpacing', 'compact', 'Padding', 'compact');
    
    % --- 4. Plot the Top Panel (All-Channel ERPs/FRPs) ---
    ax_top = nexttile(1, [2, n_frames]);
    hold(ax_top, 'on');
    
    h_mw_lines = plot(ax_top, time_vector, grand_avg_mw', 'r');
    h_nomw_lines = plot(ax_top, time_vector, grand_avg_nomw', 'b');
    for k = 1:length(h_mw_lines), h_mw_lines(k).Color(4) = 0.15; end
    for k = 1:length(h_nomw_lines), h_nomw_lines(k).Color(4) = 0.15; end
    
    mean_across_chans_mw = mean(grand_avg_mw, 1);
    mean_across_chans_nomw = mean(grand_avg_nomw, 1);
    h_mw_mean = plot(ax_top, time_vector, mean_across_chans_mw, 'r-', 'LineWidth', 2.5, 'DisplayName', 'Mind Wandering (Mean)');
    h_nomw_mean = plot(ax_top, time_vector, mean_across_chans_nomw, 'b-', 'LineWidth', 2.5, 'DisplayName', 'On Task (Mean)');
    
    for k = 1:n_frames
        xline(ax_top, start_times(k), 'k--', 'LineWidth', 0.5, 'HandleVisibility', 'off');
    end
    xline(ax_top, start_times(end)+time_window_sec, 'k--', 'LineWidth', 0.5', 'HandleVisibility', 'off');
    
    grid(ax_top, 'on');
    title(ax_top, 'Grand Average FRPs (All Channels)');
    xlabel(ax_top, 'Time (ms)');
    ylabel(ax_top, 'Amplitude (\muV)');
    legend(ax_top, [h_mw_mean, h_nomw_mean], 'Location', 'northwest');
    hold(ax_top, 'off');

    % *** MODIFICATION: Add custom x-axis ticks and labels for the time windows ***
    set(ax_top, 'XTick', start_times);
    tick_labels = sprintfc('%.0f', start_times * 1000); % Labels in ms
    set(ax_top, 'XTickLabel', tick_labels, 'XTickLabelRotation', 45, 'FontSize', 8);
    % *** END MODIFICATION ***

    % --- 5. Plot the Bottom Panel (Topography Grid) ---
    fprintf('Calculating and plotting %d topography frames...\n', n_frames);
    max_abs_diff = max(abs(grand_avg_diff(:)));
    
    for k = 1:n_frames
        start_t = start_times(k);
        end_t = start_t + time_window_sec;
        time_idx = time_vector >= start_t & time_vector < end_t;
        
        subject_data_mw_win = squeeze(mean(all_subject_data_mw(:, :, time_idx), 3, 'omitnan'));
        subject_data_nomw_win = squeeze(mean(all_subject_data_nomw(:, :, time_idx), 3, 'omitnan'));
        
        p_vals = nan(1, num_channels);
        for chan = 1:num_channels
            [~, p_vals(chan)] = ttest(subject_data_mw_win(:, chan), subject_data_nomw_win(:, chan));
        end
        
        if fdr_correction
            p_vals = mafdr(p_vals, 'BHFDR', true);
        end
        
        topo_diff_win = mean(grand_avg_diff(:, time_idx), 2);
        
        nexttile(2 * n_frames + k);
        topoplot(topo_diff_win, chanlocs, 'maplimits', [-max_abs_diff, max_abs_diff], 'electrodes', 'off');
        title(sprintf('%.0f-%.0f ms', start_t*1000, end_t*1000));
        
        nexttile(3 * n_frames + k);
        topoplot(p_vals, chanlocs, 'maplimits', [0 0.1], 'electrodes', 'off');
    end
    
    % --- 6. Add Final Colorbars ---
    % This section needs to be removed as it's incompatible with tiledlayout
    % cax_diff = axes('Position', [0.92, 0.4, 0.01, 0.2]); 
    % ...
    
    fprintf('--- Visualization complete. ---\n');
end