function visualize_subjects(all_subjects_results, channels_of_interest, chanlocs, scalp_time_interval, plot_diagnostics, movie_interval, movie_delay)
% VISUALIZE_SUBJECTS - Plots ERPs, scalp maps, diagnostics, and topography movies.
%
% This function generates several plots to visualize ERP results:
% 1. A 3x3 grid of ERP waveforms for specified channels.
% 2. (Optional) Static scalp topographies for specified time windows, with statistics.
% 3. (Optional) A detailed diagnostic figure for each channel (ERP, spectrum, ERPimage).
% 4. (Optional) An animated "movie" showing the difference wave scalp topography
%    alongside the corresponding FDR-corrected p-values over time.
%
% This function requires EEGLAB and the Statistics and Machine Learning Toolbox.
%
% Usage:
%   channels_to_plot = {'Oz', 'Pz', 'Cz'};
%   time_windows = [0.3 0.5];
%   % To plot everything including a 20ms-interval movie with 0.05s delay:
%   visualize_subjects(all_subjects_results, channels_to_plot, EEG.chanlocs, time_windows, true, 20, 0.05);
%
% Inputs:
%   all_subjects_results - Struct array with results for each subject.
%   channels_of_interest - Vector of channel indices OR a cell array of channel names.
%   chanlocs             - (Optional) EEGLAB channel location structure.
%   scalp_time_interval  - (Optional) Vector defining pairs of [start end] times for static maps.
%   plot_diagnostics     - (Optional) Boolean flag (true/false) to generate diagnostic figures.
%   movie_interval       - (Optional) The width of the sliding window for the topo movie, in ms.
%   movie_delay          - (Optional) The delay between frames in the movie, in seconds.

    % --- Argument Check for Optional Inputs ---
    if nargin < 7 || isempty(movie_delay), movie_delay = 0.05; end
    if nargin < 6 || isempty(movie_interval), movie_interval = 0; end
    if nargin < 5 || isempty(plot_diagnostics), plot_diagnostics = false; end
    if nargin < 4, scalp_time_interval = []; end
    if nargin < 3, chanlocs = []; end

    plot_scalp_maps = false;
    if ~isempty(chanlocs) && ~isempty(scalp_time_interval)
        if exist('topoplot', 'file') && exist('ttest', 'file') && exist('mafdr', 'file')
            plot_scalp_maps = true;
        else, warning('Cannot plot static scalp maps. Requires topoplot(), ttest(), and mafdr().'); end
    end
    
    plot_movie = false;
    if movie_interval > 0 && ~isempty(chanlocs)
        if exist('topoplot', 'file'), plot_movie = true;
        else, warning('Cannot plot topo movie. Requires topoplot() from EEGLAB.'); end
    end
    
    % --- Standard 64-Channel Layout Names ---
    channel_names = {
        'Fp1', 'AF7', 'AF3', 'F1', 'F3', 'F5', 'F7', 'FT7', 'FC5', 'FC3', ...
        'FC1', 'C1', 'C3', 'C5', 'T7', 'TP7', 'CP5', 'CP3', 'CP1', 'P1', ...
        'P3', 'P5', 'P7', 'P9', 'PO7', 'PO3', 'O1', 'Iz', 'Oz', 'POz', ...
        'Pz', 'CPz', 'Fpz', 'Fp2', 'AF8', 'AF4', 'Afz', 'Fz', 'F2', 'F4', ...
        'F6', 'F8', 'FT8', 'FC6', 'FC4', 'FC2', 'FCz', 'Cz', 'C2', 'C4', ...
        'C6', 'T8', 'TP8', 'CP6', 'CP4', 'CP2', 'P2', 'P4', 'P6', 'P8', ...
        'P10', 'PO8', 'PO4', 'O2'
    };
    channels_of_interest = channel_names;
    
    % --- Convert Channel Names to Indices (if necessary) ---
    if iscell(channels_of_interest)
        fprintf('Converting channel names to indices...\n');
        [is_found, channel_indices] = ismember(channels_of_interest, channel_names);
        if ~all(is_found), warning('Ignoring these unfound channels: %s', strjoin(channels_of_interest(~is_found), ', ')); end
        channels_of_interest = channel_indices(is_found);
    end
    
    % --- Data Preparation ---
    time_vector = all_subjects_results(2).time;
    srate = 1 / (time_vector(2) - time_vector(1));
    num_total_subjects = numel(all_subjects_results);
    num_data_channels = size(all_subjects_results(2).y_mw, 1);
    num_timepoints = numel(time_vector);

    fprintf('Visualizing data for up to %d subjects. Sampling rate: %.1f Hz.\n', num_total_subjects, srate);
    
    % ====================================================================
    % PART 1: PLOT ERP WAVEFORMS
    % ====================================================================
    % This section remains unchanged and will produce the 3x3 waveform plots.
    num_channels_to_plot = numel(channels_of_interest);
    plots_per_figure = 9;
    for i = 1:num_channels_to_plot
        figure_num = floor((i - 1) / plots_per_figure) + 1;
        subplot_idx = mod(i - 1, plots_per_figure) + 1;
        if subplot_idx == 1
            figure('Name', sprintf('Grand Average ERPs (Figure %d)', figure_num), 'NumberTitle', 'off', 'Color', 'w');
            set(gcf, 'Position', [100, 100, 1200, 900]);
        end
        subplot(3, 3, subplot_idx);
        chan_idx = channels_of_interest(i);
        if chan_idx < 1 || chan_idx > num_data_channels, continue; end
        channel_name = channel_names{chan_idx};
        
        all_y_mw = nan(num_total_subjects, num_timepoints);
        all_y_nomw = nan(num_total_subjects, num_timepoints);
        for subj_idx = 1:num_total_subjects
            if isfield(all_subjects_results(subj_idx), 'y_mw') && ~isempty(all_subjects_results(subj_idx).y_mw) && size(all_subjects_results(subj_idx).y_mw, 1) >= chan_idx
                all_y_mw(subj_idx, :) = all_subjects_results(subj_idx).y_mw(chan_idx, :);
                all_y_nomw(subj_idx, :) = all_subjects_results(subj_idx).y_nomw(chan_idx, :);
            end
        end
        all_y_mw(any(isnan(all_y_mw), 2), :) = [];
        all_y_nomw(any(isnan(all_y_nomw), 2), :) = [];
        num_valid_subjects = size(all_y_mw, 1);
        if num_valid_subjects < 2, continue; end

        mean_y_mw = mean(all_y_mw, 1); std_y_mw = std(all_y_mw, 0, 1);
        mean_y_nomw = mean(all_y_nomw, 1); std_y_nomw = std(all_y_nomw, 0, 1);
        sem_y_mw = std_y_mw / sqrt(num_valid_subjects); sem_y_nomw = std_y_nomw / sqrt(num_valid_subjects);
        
        hold on;
        color_mw = [0.8500, 0.3250, 0.0980]; color_nomw = [0, 0.4470, 0.7410];      
        fill([time_vector, fliplr(time_vector)], [mean_y_mw - sem_y_mw, fliplr(mean_y_mw + sem_y_mw)], color_mw, 'FaceAlpha', 0.2, 'EdgeColor', 'none');
        h1 = plot(time_vector, mean_y_mw, 'Color', color_mw, 'LineWidth', 2, 'DisplayName', 'Mind Wandering');
        fill([time_vector, fliplr(time_vector)], [mean_y_nomw - sem_y_nomw, fliplr(mean_y_nomw + sem_y_nomw)], color_nomw, 'FaceAlpha', 0.2, 'EdgeColor', 'none');
        h2 = plot(time_vector, mean_y_nomw, 'Color', color_nomw, 'LineWidth', 2, 'DisplayName', 'On Task');
        hold off; grid on; ax = gca;
        line(ax.XLim, [0 0], 'Color', [0.5 0.5 0.5], 'LineStyle', '--');
        title(sprintf('%s (n=%d)', channel_name, num_valid_subjects));
        xlabel('Time (s)'); ylabel('Amplitude (\muV)');
        if subplot_idx == 1, legend([h1, h2], 'Location', 'northwest'); end
        ax.Box = 'on';
    end

    % ====================================================================
    % PART 2: PLOT SCALP MAPS WITH STATISTICS
    % ====================================================================
    if plot_scalp_maps
        fprintf('\n--- Generating Scalp Topographies with Statistics ---\n');
        if mod(numel(scalp_time_interval), 2) ~= 0, error('scalp_time_interval must have an even number of elements.'); end

        num_intervals = numel(scalp_time_interval) / 2;
        for j = 1:num_intervals
            start_time = scalp_time_interval(2*j - 1);
            end_time = scalp_time_interval(2*j);
            
            fprintf('Processing interval: %.2f to %.2f s\n', start_time, end_time);
            time_idx = time_vector >= start_time & time_vector <= end_time;
            if ~any(time_idx), warning('Time interval [%.2f %.2f] contains no data points. Skipping.', start_time, end_time); continue; end

            % --- Get subject-level data averaged over the time window ---
            subject_data_mw = zeros(num_total_subjects, num_data_channels);
            subject_data_nomw = zeros(num_total_subjects, num_data_channels);
            valid_subjects_mask = false(1, num_total_subjects);
            for subj_idx = 1:num_total_subjects
                if isfield(all_subjects_results(subj_idx), 'y_mw') && ~isempty(all_subjects_results(subj_idx).y_mw)
                    subject_data_mw(subj_idx, :) = mean(all_subjects_results(subj_idx).y_mw(:, time_idx), 2);
                    subject_data_nomw(subj_idx, :) = mean(all_subjects_results(subj_idx).y_nomw(:, time_idx), 2);
                    valid_subjects_mask(subj_idx) = true;
                end
            end
            subject_data_mw = subject_data_mw(valid_subjects_mask, :);
            subject_data_nomw = subject_data_nomw(valid_subjects_mask, :);

            % --- Perform paired t-test and FDR correction ---
            p_vals = zeros(1, num_data_channels);
            for chan = 1:num_data_channels
                [~, p_vals(chan)] = ttest(subject_data_mw(:, chan), subject_data_nomw(:, chan));
            end
            p_vals_fdr = mafdr(p_vals, 'BHFDR', true);
           
            % --- Grand average topographies ---
            topo_mw = mean(subject_data_mw, 1);
            topo_nomw = mean(subject_data_nomw, 1);
            topo_diff = topo_mw - topo_nomw;
            
            % --- Plotting ---
            figure('Name', sprintf('Scalp Topographies (%.0f-%.0f ms)', start_time*1000, end_time*1000), 'NumberTitle', 'off', 'Color', 'w');
            set(gcf, 'Position', [100, 100, 1600, 400]);

            max_abs_val = max(abs([topo_nomw, topo_mw]));
            max_abs_diff = max(abs(topo_diff));
            
            % Plot 1: 'On Task'
            subplot(1, 4, 1);
            topoplot(topo_nomw, chanlocs, 'maplimits', [-max_abs_val, max_abs_val], 'electrodes', 'on');
            title(sprintf('On Task\n(%.0f-%.0f ms)', start_time*1000, end_time*1000));
            colorbar;

            % Plot 2: 'Mind Wandering'
            subplot(1, 4, 2);
            topoplot(topo_mw, chanlocs, 'maplimits', [-max_abs_val, max_abs_val], 'electrodes', 'on');
            title(sprintf('Mind Wandering\n(%.0f-%.0f ms)', start_time*1000, end_time*1000));
            colorbar;
            
            % Plot 3: Difference Map (Masked)
            subplot(1, 4, 3);
            sig_mask = p_vals_fdr < 0.05;
            topoplot(topo_diff, chanlocs, 'maplimits', [-max_abs_diff, max_abs_diff], 'pmask', sig_mask, 'electrodes', 'on');
            title(sprintf('Difference (MW - On Task)\nMasked p < .05 (FDR)'));
            colorbar;

            % Plot 4: p-value Map
            subplot(1, 4, 4);
            topoplot(p_vals_fdr, chanlocs, 'maplimits', [0 0.1], 'electrodes', 'on');
            title(sprintf('FDR-Corrected p-values'));
            colorbar;
        end
    end

    % ====================================================================
    % PART 3: PLOT DIAGNOSTIC FIGURES (ERP, SPECTRUM, ERPIMAGE)
    % ====================================================================
    if plot_diagnostics
        fprintf('\n--- Generating Diagnostic Figures ---\n');
        if ~exist('erpimage', 'file') || ~exist('spectopo', 'file')
            warning('Cannot find erpimage() or spectopo(). Please add EEGLAB to path for diagnostic plots.');
            return;
        end
        
        for i = 1:num_channels_to_plot
            chan_idx = channels_of_interest(i);
            if chan_idx < 1 || chan_idx > num_data_channels, continue; end
            channel_name = channel_names{chan_idx};
            
            % --- Gather data for this channel ---
            all_y_mw = nan(num_total_subjects, num_timepoints);
            all_y_nomw = nan(num_total_subjects, num_timepoints);
            for subj_idx = 1:num_total_subjects
                if isfield(all_subjects_results(subj_idx), 'y_mw') && ~isempty(all_subjects_results(subj_idx).y_mw) && size(all_subjects_results(subj_idx).y_mw, 1) >= chan_idx
                    all_y_mw(subj_idx, :) = all_subjects_results(subj_idx).y_mw(chan_idx, :);
                    all_y_nomw(subj_idx, :) = all_subjects_results(subj_idx).y_nomw(chan_idx, :);
                end
            end
            all_y_mw(any(isnan(all_y_mw), 2), :) = [];
            all_y_nomw(any(isnan(all_y_nomw), 2), :) = [];
            num_valid_subjects = size(all_y_mw, 1);
            if num_valid_subjects < 2, continue; end

            % --- Create a new figure for this channel's diagnostics ---
            figure('Name', sprintf('Diagnostic Plot: Channel %s', channel_name), 'NumberTitle', 'off', 'Color', 'w');
            set(gcf, 'Position', [150, 150, 1000, 800]);

            % --- 1. ERP Waveform ---
            subplot(2, 2, 1);
            mean_y_mw = mean(all_y_mw, 1); sem_y_mw = std(all_y_mw, 0, 1) / sqrt(num_valid_subjects);
            mean_y_nomw = mean(all_y_nomw, 1); sem_y_nomw = std(all_y_nomw, 0, 1) / sqrt(num_valid_subjects);
            hold on;
            fill([time_vector, fliplr(time_vector)], [mean_y_mw - sem_y_mw, fliplr(mean_y_mw + sem_y_mw)], color_mw, 'FaceAlpha', 0.2, 'EdgeColor', 'none');
            plot(time_vector, mean_y_mw, 'Color', color_mw, 'LineWidth', 2);
            fill([time_vector, fliplr(time_vector)], [mean_y_nomw - sem_y_nomw, fliplr(mean_y_nomw + sem_y_nomw)], color_nomw, 'FaceAlpha', 0.2, 'EdgeColor', 'none');
            plot(time_vector, mean_y_nomw, 'Color', color_nomw, 'LineWidth', 2);
            hold off; grid on; title(sprintf('Grand Average ERP: %s', channel_name));
            xlabel('Time (s)'); ylabel('Amplitude (\muV)');
            
            % --- 2. Channel Spectrum (FIXED) ---
            subplot(2, 2, 2);
            % Plot the first spectrum and get its line handle
            [~, h_nomw] = spectopo(mean_y_nomw, numel(mean_y_nomw), srate, 'color', color_nomw, 'plot', 'on');
            hold on;
            % Plot the second spectrum and get its line handle
            [~, h_mw] = spectopo(mean_y_mw, numel(mean_y_mw), srate, 'color', color_mw, 'plot', 'on');
            hold off;
            
            % Manually add labels and a proper legend
            title('Channel Spectra');
            xlabel('Frequency (Hz)');
            ylabel('Log Power Spectral Density (dB)');
            legend([h_nomw, h_mw], {'On Task', 'Mind Wandering'});

            % --- 3. ERP Image for 'On Task' ---
            subplot(2, 2, 3);
            erpimage(all_y_nomw', [], time_vector*1000, sprintf('On Task: %s', channel_name), 0, 1, 'cbar', 'erp', 'yerplabel', 'Subj #');
            
            % --- 4. ERP Image for 'Mind Wandering' ---
            subplot(2, 2, 4);
            erpimage(all_y_mw', [], time_vector*1000, sprintf('Mind Wandering: %s', channel_name), 0, 1, 'cbar', 'erp', 'yerplabel', 'Subj #');
        end
    end
    % ====================================================================
    % PART 4: PLOT TOPOGRAPHY MOVIE
    % ====================================================================
    if plot_movie
        fprintf('\n--- Generating Topography Movie with Statistics ---\n');
        
        % --- Aggregate grand average data (done once) ---
        grand_avg_mw = zeros(num_data_channels, num_timepoints);
        grand_avg_nomw = zeros(num_data_channels, num_timepoints);
        valid_subject_count = 0;
        for subj_idx = 1:num_total_subjects
            if isfield(all_subjects_results(subj_idx), 'y_mw') && ~isempty(all_subjects_results(subj_idx).y_mw)
                grand_avg_mw = grand_avg_mw + all_subjects_results(subj_idx).y_mw;
                grand_avg_nomw = grand_avg_nomw + all_subjects_results(subj_idx).y_nomw;
                valid_subject_count = valid_subject_count + 1;
            end
        end
        grand_avg_mw = grand_avg_mw / valid_subject_count;
        grand_avg_nomw = grand_avg_nomw / valid_subject_count;
        grand_avg_diff = grand_avg_mw - grand_avg_nomw;
        
        % --- Movie Parameters ---
        interval_sec = movie_interval / 1000; % Convert ms to seconds
        start_times = time_vector(1):interval_sec:time_vector(end)-interval_sec;
        
        % Determine a global, symmetrical color scale for the entire movie
        max_abs_diff = max(abs(grand_avg_diff(:)));
        
        % --- Create Figure and Loop Through Frames ---
        figure('Name', 'Topography Movie (Difference & p-values)', 'NumberTitle', 'off', 'Color', 'w');
        set(gcf, 'Position', [300, 100, 600, 900]); % Taller figure for 2x1 layout
        
        for t = 1:length(start_times)
            start_t = start_times(t);
            end_t = start_t + interval_sec;
            
            % Find time indices for the current frame
            time_idx = time_vector >= start_t & time_vector < end_t;
            if ~any(time_idx), continue; end
            
            % --- Get subject-level data for the current time window ---
            subject_data_mw = zeros(num_total_subjects, num_data_channels);
            subject_data_nomw = zeros(num_total_subjects, num_data_channels);
            for subj_idx = 1:num_total_subjects
                if isfield(all_subjects_results(subj_idx), 'y_mw') && ~isempty(all_subjects_results(subj_idx).y_mw)
                    subject_data_mw(subj_idx, :) = mean(all_subjects_results(subj_idx).y_mw(:, time_idx), 2);
                    subject_data_nomw(subj_idx, :) = mean(all_subjects_results(subj_idx).y_nomw(:, time_idx), 2);
                end
            end

            % --- Perform t-test and FDR correction for the current frame ---
            p_vals_frame = zeros(1, num_data_channels);
            for chan = 1:num_data_channels
                [~, p_vals_frame(chan)] = ttest(subject_data_mw(:, chan), subject_data_nomw(:, chan));
            end
            p_vals_fdr_frame = mafdr(p_vals_frame, 'BHFDR', true);
            
            % Average grand-average data over the current time window
            topo_frame = mean(grand_avg_diff(:, time_idx), 2);
            
            % --- Plot the Difference Map frame ---
            subplot(2, 1, 1);
            topoplot(topo_frame, chanlocs, 'maplimits', [-max_abs_diff, max_abs_diff], 'electrodes', 'off');
            title(sprintf('Difference (MW - On Task)\n%.0f to %.0f ms', start_t*1000, end_t*1000), 'FontSize', 14);
            colorbar;
            
            % --- Plot the p-value Map frame ---
            subplot(2, 1, 2);
            topoplot(p_vals_frame, chanlocs, 'maplimits', [0 0.1], 'electrodes', 'off');
            title(sprintf('p-values'), 'FontSize', 14);
            colorbar;
            
            % Force the plot to draw and then pause
            drawnow;
            pause(movie_delay);
        end
    end
    fprintf('--- Visualization complete. ---\n');
end
