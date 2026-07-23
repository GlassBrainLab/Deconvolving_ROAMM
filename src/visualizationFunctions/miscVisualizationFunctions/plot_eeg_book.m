function plot_eeg_book(EEG, seconds_per_page, amplitude_scale)
% PLOT_EEG_BOOK - Visualizes continuous EEG data as a scrollable "book",
% highlighting periods that would be marked for artifact rejection.
%
% Usage:
%   % Plot the EEG data in 10-second pages with a default amplitude scale
%   plot_eeg_book(EEG, 10);
%
%   % Plot with a smaller amplitude scale to "zoom in" vertically
%   plot_eeg_book(EEG, 10, 20);
%
% Inputs:
%   EEG              - An EEGLAB data structure.
%   seconds_per_page - The duration (in seconds) of each row in the plot.
%   amplitude_scale  - (Optional) A scaling factor for the vertical spacing
%                      of the channels. A smaller number brings them closer.
%                      {default: 75}

    % --- 0. Input Handling ---
    if nargin < 3 || isempty(amplitude_scale)
        amplitude_scale = 75; % Default scaling factor
    end
    
    % --- 1. Identify Periods to Highlight (same logic as exclude_artifacts) ---
    fprintf('Identifying periods to highlight...\n');
    all_types = {EEG.event.type};
    all_latencies = [EEG.event.latency];

    task_start_latencies = all_latencies(strcmp(all_types, 'condition 1'));
    self_report_latencies = all_latencies(strcmp(all_types, 'self_report'));
    page_start_latencies = all_latencies(strcmp(all_types, 'condition 10'));
    question_latencies = all_latencies(strcmp(all_types, 'condition 5'));
    boundary_latencies = all_latencies(strcmp(all_types, 'boundary'));

    highlight_periods = [];

    % Highlight before the very FIRST task start
    if ~isempty(task_start_latencies)
        first_task_start = min(task_start_latencies);
        if first_task_start > 1
            highlight_periods(end+1, :) = [1, first_task_start - 1];
        end
    end

    % Highlight around self-reports
    for i = 1:length(self_report_latencies)
        current_report_latency = self_report_latencies(i);
        next_page_start_idx = find(page_start_latencies > current_report_latency, 1, 'first');
        if ~isempty(next_page_start_idx)
            highlight_periods(end+1, :) = [current_report_latency, page_start_latencies(next_page_start_idx)];
        end
        start_exclusion = current_report_latency - (2 * EEG.srate);
        if start_exclusion < 1, start_exclusion = 1; end
        highlight_periods(end+1, :) = [start_exclusion, current_report_latency];
    end
    
    % Highlight comprehension question periods
    if ~isempty(question_latencies)
        run_delimiters = sort([task_start_latencies, boundary_latencies, EEG.pnts]);
        for i = 1:length(question_latencies)
            current_question_latency = question_latencies(i);
            if i == 1 || (question_latencies(i-1) < current_question_latency - (1 * EEG.srate))
                end_of_block_latency = find(run_delimiters > current_question_latency, 1, 'first');
                if ~isempty(end_of_block_latency)
                    end_latency = run_delimiters(end_of_block_latency);
                    highlight_periods(end+1, :) = [current_question_latency, end_latency];
                end
            end
        end
    end
    
    % Convert highlight periods from samples to seconds for plotting
    highlight_periods_sec = highlight_periods / EEG.srate;
    fprintf('Found %d periods to highlight.\n', size(highlight_periods, 1));
    
    % --- 2. Prepare Data for Plotting ---
    num_pages = ceil(EEG.xmax / seconds_per_page);
    
    % Create vertical offsets for each channel
    offsets = (0:EEG.nbchan-1)' * amplitude_scale;
    stacked_data = EEG.data + offsets;

    % --- 3. Create Figure and Plot Each "Page" ---
    figure('Name', 'EEG Data Book Scroll', 'Color', 'w', 'Position', [100, 50, 1000, 900]);
    tl = tiledlayout(num_pages, 1, 'TileSpacing', 'none', 'Padding', 'compact');
    
    channel_labels = {EEG.chanlocs.labels};
    
    for p = 1:num_pages
        ax = nexttile;
        hold(ax, 'on');
        
        % Define the time range for this page
        start_time = (p - 1) * seconds_per_page;
        end_time = p * seconds_per_page;
        if end_time > EEG.xmax, end_time = EEG.xmax; end
        
        % Plot the EEG data for this segment
        plot(ax, EEG.times, stacked_data', 'k-');
        
        % --- 4. Draw Highlighted Rectangles ---
        for i = 1:size(highlight_periods_sec, 1)
            h_start = highlight_periods_sec(i, 1);
            h_end = highlight_periods_sec(i, 2);
         
            % Check if the highlight period overlaps with the current page
            if h_start < end_time && h_end > start_time
                % Draw the rectangle
                fill(ax, [h_start, h_end, h_end, h_start], ...
                     [ax.YLim(1), ax.YLim(1), ax.YLim(2), ax.YLim(2)], ...
                     'r', 'FaceAlpha', 0.15, 'EdgeColor', 'none');
            end
        end
         
        % --- 5. Format Each Page ---
        xlim(ax, [start_time, end_time]);
        ylim(ax, [-amplitude_scale, EEG.nbchan * amplitude_scale]);
        set(ax, 'YTick', offsets, 'YTickLabel', channel_labels);
        
        % Hide x-axis labels for all but the bottom-most plot
        if p < num_pages
            set(ax, 'XTickLabel', []);
        else
            xlabel(ax, 'Time (s)');
        end
    end
    
    title(tl, sprintf('EEG Data Scroll (%d-second pages)', seconds_per_page));
    
    fprintf('--- Visualization complete. ---\n');
end