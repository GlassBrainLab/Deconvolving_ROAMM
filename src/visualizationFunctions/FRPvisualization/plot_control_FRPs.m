function plot_control_FRPs(all_subjects_results, chanlocs, channels_of_interest)
% PLOT_CONTROL_FRPS - Creates a 2x1 figure comparing the FRPs for the
% Intercept and Mind Wandering beta coefficients.
%
% Usage:
%   plot_control_FRPs(all_subjects_results, EEG.chanlocs, {'Oz', 'Fz'});
%
% Inputs:
%   all_subjects_results - Struct array where each element has fields '.intercept'
%                          and '.mw' containing the beta coefficients.
%   chanlocs             - EEGLAB channel location structure.
%   channels_of_interest - Cell array with exactly TWO channel names to highlight.
%                          The first is plotted in blue, the second in red.

    % --- 0. Configuration Variables (Easy to Modify) ---
    % Note: Time series plots use adaptive y-limits based on data

    % --- 0.5. Setup Save Directory ---
    save_dir = 'FRP_Group_Plots';
    if ~isfolder(save_dir)
        mkdir(save_dir);
        fprintf('Created directory for saving plots: ./%s/\n', save_dir);
    end

    % --- 1. Input Validation ---
    if nargin < 3 || numel(channels_of_interest) ~= 2 || ~iscell(channels_of_interest)
        error('Input "channels_of_interest" must be a cell array containing exactly two channel names.');
    end

    % --- 2. Data Preparation ---
    fprintf('Aggregating and averaging betas across subjects...\n');
    
    % Get dimensions from the first subject
    num_subjects = numel(all_subjects_results);
    [num_channels, num_timepoints] = size(all_subjects_results(1).intercept);
    
    % Pre-allocate 3D matrices
    all_intercept_betas = nan(num_subjects, num_channels, num_timepoints);
    all_mw_betas = nan(num_subjects, num_channels, num_timepoints);
    has_ampDeg = false;
    
    % Check if amp_deg_beta field exists
    if isfield(all_subjects_results(1), 'amp_deg_beta') && ~isempty(all_subjects_results(1).amp_deg_beta)
        all_ampDeg_betas = nan(num_subjects, num_channels, num_timepoints);
        has_ampDeg = true;
    end
    
    % Aggregate betas from the structure fields
    for s = 1:num_subjects
        if isfield(all_subjects_results(s), 'intercept') && ~isempty(all_subjects_results(s).intercept)
            all_intercept_betas(s, :, :) = all_subjects_results(s).intercept;
            all_mw_betas(s, :, :) = all_subjects_results(s).mw;
            if has_ampDeg && isfield(all_subjects_results(s), 'amp_deg_beta') && ~isempty(all_subjects_results(s).amp_deg_beta)
                all_ampDeg_betas(s, :, :) = all_subjects_results(s).amp_deg_beta;
            end
        end
    end
    
    % Calculate the grand average across subjects
    grand_avg_intercept = squeeze(mean(all_intercept_betas, 1, 'omitnan'));
    grand_avg_mw = squeeze(mean(all_mw_betas, 1, 'omitnan'));
    
    if has_ampDeg
        grand_avg_ampDeg = squeeze(mean(all_ampDeg_betas, 1, 'omitnan'));
    else
        grand_avg_ampDeg = zeros(size(grand_avg_mw));
    end

    time_vector = all_subjects_results(1).time;

    % --- 3. Create Figure and Layout ---
    fig = figure('Name', 'Intercept vs. MW Betas FRPs', 'Color', 'w', 'Position', [100, 100, 1200, 900]);
    tiledlayout(2, 1, 'TileSpacing', 'loose', 'Padding', 'compact');
    
    % --- 4. Plotting ---
    % Plot 1: Intercept FRP
    ax_top = nexttile;
    plot_single_FRP(ax_top, grand_avg_intercept, time_vector, chanlocs, channels_of_interest, 'Intercept Betas');
    
    % Plot 2: Mind Wandering FRP
    ax_bottom = nexttile;
    mw_data = grand_avg_mw + grand_avg_ampDeg;
    plot_single_FRP(ax_bottom, mw_data, time_vector, chanlocs, channels_of_interest, 'Mind Wandering (is_mw) Betas');
    
    % Save figure
    filename = fullfile(save_dir, 'Control_FRPs.png');
    saveas(fig, filename);
    fprintf('Saved: %s\n', filename);
    
    fprintf('--- Visualization complete. ---\n');
end


% --- Nested Helper Function to Avoid Repeating Plotting Code ---
function plot_single_FRP(ax, data, time_vec, chanlocs, channels_to_highlight, title_str)
    hold(ax, 'on');
    
    % Convert channel names to indices
    all_chan_names = {chanlocs.labels};
    [~, ch_idx1] = ismember(channels_to_highlight{1}, all_chan_names);
    [~, ch_idx2] = ismember(channels_to_highlight{2}, all_chan_names);
    
    if ch_idx1 == 0 || ch_idx2 == 0
        error('One or both channels of interest were not found in the chanlocs structure.');
    end
    
    % a) Plot all channels as thin, semi-transparent gray lines
    plot(ax, time_vec, data', 'Color', [0.7, 0.7, 0.7, 0.3]);
    
    % b) Plot the mean across all channels in black
    %mean_across_chans = mean(data, 1);
    %h_mean = plot(ax, time_vec, mean_across_chans, 'k-', 'LineWidth', 2.5, 'DisplayName', 'Mean (All Chans)');
    
    % c) Highlight the first channel of interest in blue
    h_ch1 = plot(ax, time_vec, data(ch_idx1, :), 'Color',[0.8, 0.1, 0.1, 0.5],'LineWidth', 2.5, 'DisplayName', channels_to_highlight{1});
    
    % d) Highlight the second channel of interest in red
    h_ch2 = plot(ax, time_vec, data(ch_idx2, :), 'Color',[0.1, 0.1, 0.8, 0.5],'LineWidth', 2.5, 'DisplayName', channels_to_highlight{2});
    
    % --- Formatting ---
    grid(ax, 'off');
    title(ax, title_str, 'FontSize', 25, 'FontWeight', 'bold');
    xlabel(ax, 'Time from Fixation Onset (s)', 'FontSize', 21);
    ylabel(ax, 'Beta Amplitude (\muV)', 'FontSize', 21);
    legend(ax, [h_ch1, h_ch2], 'Location', 'best', 'FontSize', 19);
    set(ax, 'FontSize', 21);
    % Adaptive y-limits based on data
    y_data_range = [min(data(:)), max(data(:))];
    y_padding = (y_data_range(2) - y_data_range(1)) * 0.1;
    ylim(ax, [y_data_range(1) - y_padding, y_data_range(2) + y_padding]);
    xline(ax, 0, 'k--', 'LineWidth', 1, 'HandleVisibility', 'off'); % Add vertical line at time 0
    yline(ax, 0, 'k--', 'LineWidth', 0.5, 'HandleVisibility', 'off'); % Add horizontal line at y=0
    hold(ax, 'off');
end
