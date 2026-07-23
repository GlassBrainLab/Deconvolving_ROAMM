function save_sig_difference_movie(all_subjects_results, chanlocs, time_interval_ms, save_filename)
% SAVE_SIG_DIFFERENCE_MOVIE - Creates and saves a GIF of the difference wave
% topography, highlighting significant electrodes in white.
%
% This function generates a frame-by-frame animation showing the evolution
% of the difference wave (MW - On Task). In each frame, electrodes with a
% significant FDR-corrected p-value < 0.05 are marked with white circles.
%
% Usage:
%   save_sig_difference_movie(all_subjects_results, EEG.chanlocs, 10, 'sig_diff_movie.gif');
%
% Inputs:
%   all_subjects_results - Struct array with results for each subject.
%   chanlocs             - EEGLAB channel location structure.
%   time_interval_ms     - The duration of each movie frame in milliseconds (e.g., 10).
%   save_filename        - String specifying the output filename for the GIF.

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

    % --- 2. Define Movie Parameters ---
    time_window_sec = time_interval_ms / 1000;
    start_times = time_vector(1):time_window_sec:time_vector(end)-time_window_sec;
    n_frames = length(start_times);
    
    delay_time = 0.05; % Delay between frames in seconds (20 FPS)
    
    % --- 3. Create Figure and Pre-calculate Global Limits ---
    fig = figure('Name', 'Significant Difference Movie Generation', 'Color', 'w', 'Position', [300, 300, 500, 450], 'Visible', 'on');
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
        
        % Get the difference topography for the window
        topo_diff_win = mean(grand_avg_diff(:, time_idx), 2);
        
        % Find significant channels to highlight
        significant_channels = find(p_vals_uncorrected < 0.05);
        
        % --- b. Plot the single topography for the current frame ---
        clf(fig); % Clear the figure for the new frame
        
        topoplot(topo_diff_win, chanlocs, ...
                 'maplimits', [-max_abs_diff, max_abs_diff], ...
                 'electrodes', 'on', ...
                 'emarker2', {significant_channels, 'o', 'w', 8, 1}); % Highlight with white circles
                 
        title(sprintf('Difference (MW - On Task)\n%.0f to %.0f ms', start_t*1000, end_t*1000));
        colorbar;
        
        drawnow; % Ensure the figure is fully rendered
        
        % --- c. Capture the frame and save to GIF ---
        frame = getframe(fig);
        [imind, cm] = rgb2ind(frame.cdata, 256);
        
        if k == 1
            imwrite(imind, cm, save_filename, 'gif', 'Loopcount', inf, 'DelayTime', delay_time);
        else
            imwrite(imind, cm, save_filename, 'gif', 'WriteMode', 'append', 'DelayTime', delay_time);
        end
        
        if mod(k, 20) == 0 || k == n_frames
            fprintf('... saved frame %d of %d\n', k, n_frames);
        end
    end
    
    close(fig);
    fprintf('--- Movie saved successfully to: %s ---\n', save_filename);
end