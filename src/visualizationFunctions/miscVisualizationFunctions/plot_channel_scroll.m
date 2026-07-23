function plot_channel_scroll(EEG, interval_duration, amplitude_scale, time_window)
% PLOT_EEG_PAGINATED_SCROLL - Plots all channels of EEG data in sequential
% time windows, paginated across multiple figures, within a specified time range.
%
% Usage:
%   % Plot the entire recording in 1-second intervals.
%   plot_e-eg_paginated_scroll(EEG, 1);
%
%   % Plot only from 60 to 120 seconds, in 2-second intervals.
%   plot_eeg_paginated_scroll(EEG, 2, 75, [60 120]);
%
% Inputs:
%   EEG               - An EEGLAB data structure.
%   interval_duration - The duration (in seconds) of each individual subplot/row.
%   amplitude_scale   - (Optional) A scaling factor for the vertical spacing. {default: 75}
%   time_window       - (Optional) A 1x2 vector with the [start end] time in seconds
%                       to plot. {default: plots the entire recording}

    % --- 1. Input Validation and Setup ---
    if nargin < 4 || isempty(time_window)
        time_window = [0, EEG.times(end) / 1000]; % Default to entire recording
    end
    if nargin < 3 || isempty(amplitude_scale)
        amplitude_scale = 75; % Default scaling factor
    end
    
    if ~isfield(EEG, 'chanlocs') || ~isfield(EEG, 'data') || ~isfield(EEG, 'times')
        error('Input EEG structure is missing required fields: chanlocs, data, or times.');
    end

    plots_per_figure = 5;
    time_vector_sec = EEG.times / 1000; % Convert time from ms to seconds
    
    % *** MODIFICATION: Validate and set the time window for plotting ***
    start_time_total = time_window(1);
    end_time_total = time_window(2);

    if start_time_total < 0 || end_time_total > time_vector_sec(end)
        warning('Specified time window [%.2f %.2f] is outside data range [0 %.2f]. Adjusting to fit.', ...
                start_time_total, end_time_total, time_vector_sec(end));
        start_time_total = max(0, start_time_total);
        end_time_total = min(end_time_total, time_vector_sec(end));
    end
    total_duration_to_plot = end_time_total - start_time_total;
    if total_duration_to_plot <= 0
        error('The specified time window has zero or negative duration.');
    end
    
    % --- 2. Prepare Data and Layout Calculations ---
    offsets = (0:EEG.nbchan-1)' * amplitude_scale;
    stacked_data = EEG.data + offsets;
    
    % *** MODIFICATION: Calculate intervals based on the specified time window duration ***
    total_intervals = floor(total_duration_to_plot / interval_duration);
    total_figures = ceil(total_intervals / plots_per_figure);
    
    channel_labels = {EEG.chanlocs.labels};
    
    fprintf('Plotting from %.2f s to %.2f s. Creating %d figures with up to %d plots each.\n', ...
            start_time_total, end_time_total, total_figures, plots_per_figure);

    % --- 3. Main Loop to Create Figures and Subplots ---
    interval_counter = 0;
    for fig_num = 1:total_figures
        figure('Name', sprintf('EEG Scroll - Page %d', fig_num), 'Color', 'w', 'Position', [100, 50, 1000, 900]);
        plots_on_this_figure = min(plots_per_figure, total_intervals - interval_counter);
        t = tiledlayout(plots_on_this_figure, 1, 'TileSpacing', 'tight', 'Padding', 'compact');
        
        for plot_num = 1:plots_on_this_figure
            ax = nexttile;
            hold(ax, 'on');
            
            % --- a. Define the time range for this subplot ---
            % *** MODIFICATION: Start time is now offset by the window start ***
            start_time_interval = start_time_total + (interval_counter * interval_duration);
            end_time_interval = start_time_interval + interval_duration;
            interval_counter = interval_counter + 1;
            
            % --- b. Plot the stacked EEG data ---
            plot(ax, time_vector_sec, stacked_data', 'k-');
            
            % --- c. Format each subplot ---
            xlim(ax, [start_time_interval, end_time_interval]);
            ylim(ax, [-amplitude_scale, EEG.nbchan * amplitude_scale]);
            set(ax, 'YTick', offsets, 'YTickLabel', channel_labels);
            
            if plot_num < plots_on_this_figure
                set(ax, 'XTickLabel', []);
            else
                xlabel(ax, 'Time (s)');
            end
        end
        
        title(t, sprintf('EEG Data (Page %d of %d)', fig_num, total_figures));
    end
    
    fprintf('--- Visualization complete. ---\n');
end