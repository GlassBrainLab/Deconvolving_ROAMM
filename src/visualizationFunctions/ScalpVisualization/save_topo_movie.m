function save_topo_movie(all_subjects_results, chanlocs, save_filename)
% SAVE_TOPO_MOVIE - Creates and saves a 3-row statistical topography movie as a GIF.
%
% This function generates a frame-by-frame animation showing the evolution
% of scalp topographies over time. Each frame consists of three plots:
%   1. Difference wave (Mind Wandering - On Task)
%   2. Uncorrected p-values from a paired t-test
%   3. FDR-corrected p-values
% The movie is hardcoded with a 5 ms time window per frame.
%
% Usage:
%   save_topo_movie(all_subjects_results, EEG.chanlocs, 'my_results_movie.gif');
%
% Inputs:
%   all_subjects_results - Struct array with results for each subject from Unfold.
%   chanlocs             - EEGLAB channel location structure.
%   save_filename        - String specifying the output filename for the GIF.

    % --- 1. Data Preparation ---
    fprintf('Preparing data across all subjects...\n');
    time_vector = all_subjects_results(1).time;
    num_subjects = numel(all_subjects_results);
    num_channels = size(all_subjects_results(1).y_mw, 1);
    
    % Aggregate all subject data into 3D matrices
    all_subject_data_mw = nan(num_subjects, num_channels, numel(time_vector));
    all_subject_data_nomw = nan(num_subjects, num_channels, numel(time_vector));
    for s = 1:num_subjects
        if isfield(all_subjects_results(s), 'y_mw') && ~isempty(all_subjects_results(s).y_mw)
            all_subject_data_mw(s, :, :) = all_subjects_results(s).y_mw;
            all_subject_data_nomw(s, :, :) = all_subjects_results(s).y_nomw;
        end
    end
    
    % Calculate Grand Average difference
    grand_avg_mw = squeeze(mean(all_subject_data_mw, 1, 'omitnan'));
    grand_avg_nomw = squeeze(mean(all_subject_data_nomw, 1, 'omitnan'));
    grand_avg_diff = grand_avg_mw - grand_avg_nomw;

    % --- 2. Define Movie Parameters ---
    time_window_ms = 5; % Hardcoded 5ms window
    time_window_sec = time_window_ms / 1000;
    start_times = time_vector(1):time_window_sec:time_vector(end)-time_window_sec;
    n_frames = length(start_times);
    
    % GIF parameters
    delay_time = 0.1; % Delay between frames in seconds (e.g., 0.1 for 10 FPS)
    
    % --- 3. Create Figure and Pre-calculate Global Limits ---
    fig = figure('Name', 'Topography Movie Generation', 'Color', 'w', 'Position', [200, 200, 400, 900], 'Visible', 'on');
    max_abs_diff = max(abs(grand_avg_diff(:)));
    
    fprintf('Generating %d frames for the movie. This may take a moment...\n', n_frames);

    % --- 4. Loop Through Frames, Plot, and Save to GIF ---
    for k = 1:n_frames
        start_t = start_times(k);
        end_t = start_t + time_window_sec;
        time_idx = time_vector >= start_t & time_vector < end_t;
        
        % --- a. Stats for the current window ---
        subject_data_mw_win = squeeze(mean(all_subject_data_mw(:, :, time_idx), 3, 'omitnan'));
        subject_data_nomw_win = squeeze(mean(all_subject_data_nomw(:, :, time_idx), 3, 'omitnan'));

        p_vals_uncorrected = nan(1, num_channels);
        for chan = 1:num_channels
            [~, p_vals_uncorrected(chan)] = ttest(subject_data_mw_win(:, chan), subject_data_nomw_win(:, chan));
        end
        p_vals_fdr = mafdr(p_vals_uncorrected, 'BHFDR', true);
        
        topo_diff_win = mean(grand_avg_diff(:, time_idx), 2);
        
        % --- b. Plotting the 3 rows for the current frame ---
        clf(fig); % Clear the figure for the new frame
        
        % ROW 1: Difference Topography
        ax1 = subplot(3, 1, 1);
        topoplot(topo_diff_win, chanlocs, 'maplimits', [-2, 2], 'electrodes', 'off');
        title(sprintf('Difference (MW - On Task)\n%.0f to %.0f ms', start_t*1000, end_t*1000), "FontSize",16);
        colorbar('FontSize', 16);
        
        % ROW 2: Uncorrected p-value Topography
        ax2 = subplot(3, 1, 2);
        topoplot(p_vals_uncorrected, chanlocs, 'maplimits', [0 0.1], 'electrodes', 'off');
        title('p-value (uncorrected)', "FontSize",16);
        colorbar('FontSize', 16);
        
        % ROW 3: FDR-corrected p-value Topography
        ax3 = subplot(3, 1, 3);
        topoplot(p_vals_fdr, chanlocs, 'maplimits', [0 0.1], 'electrodes', 'off');
        title('p-value (FDR-corrected)', "FontSize",16);
        colorbar('FontSize', 16);
        
        drawnow; % Ensure the figure is fully rendered before capturing
        
        % --- c. Capture the frame and save to GIF ---
        frame = getframe(fig);
        [imind, cm] = rgb2ind(frame.cdata, 256);
        
        if k == 1
            % For the first frame, create a new GIF file
            imwrite(imind, cm, save_filename, 'gif', 'Loopcount', inf, 'DelayTime', delay_time);
        else
            % For subsequent frames, append to the existing file
            imwrite(imind, cm, save_filename, 'gif', 'WriteMode', 'append', 'DelayTime', delay_time);
        end
        
        % Display progress
        if mod(k, 20) == 0 || k == n_frames
            fprintf('... saved frame %d of %d\n', k, n_frames);
        end
    end
    
    close(fig); % Close the figure window when done
    fprintf('--- Movie saved successfully to: %s ---\n', save_filename);
end