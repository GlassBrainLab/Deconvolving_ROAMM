function save_control_topo_movie(all_subjects_results, chanlocs, time_interval_ms, save_filename)
% SAVE_CONTROL_TOPO_MOVIE - Creates and saves a GIF of the intercept beta
% topography over the entire recording duration, with electrodes shown.
%
% This function generates a frame-by-frame animation showing the evolution
% of the grand-averaged intercept (control) betas.
%
% Usage:
%   % Create a movie of the entire recording with 50ms frames and save it
%   save_control_topo_movie(all_subjects_results, EEG.chanlocs, 50, 'intercept_movie_50ms.gif');
%
% Inputs:
%   all_subjects_results - Struct array where each element has the field '.intercept'.
%   chanlocs             - EEGLAB channel location structure.
%   time_interval_ms     - The duration of each movie frame in milliseconds (e.g., 50).
%   save_filename        - String specifying the output filename for the GIF.

    % --- 1. Data Preparation ---
    fprintf('Preparing data by averaging intercept betas across subjects...\n');
    
    num_subjects = numel(all_subjects_results);
    [num_channels, num_timepoints] = size(all_subjects_results(1).intercept);
    all_intercept_betas = nan(num_subjects, num_channels, num_timepoints);
    
    for s = 1:num_subjects
        if isfield(all_subjects_results(s), 'intercept') && ~isempty(all_subjects_results(s).intercept)
            all_intercept_betas(s, :, :) = all_subjects_results(s).intercept;
        end
    end
    
    intercept_betas = squeeze(mean(all_intercept_betas, 1, 'omitnan'));
    time_vector = all_subjects_results(1).time;

    % --- 2. Define Movie Parameters ---
    time_window_sec = time_interval_ms / 1000;
    
    % *** MODIFICATION: Calculate start times for the entire recording duration ***
    start_times = time_vector(1):time_window_sec:time_vector(end) - time_window_sec;
    n_frames = length(start_times);
    
    delay_time = 0.05; % Delay between frames in seconds
    
    % --- 3. Create Figure and Pre-calculate Global Limits ---
    fig = figure('Name', 'Intercept Topography Movie Generation', 'Color', 'w', 'Position', [300, 300, 450, 400], 'Visible', 'on');
    symmetrical_limit = max(abs(intercept_betas(:)));
    
    fprintf('Generating %d frames for the movie with a %.0f ms interval. This may take a moment...\n', n_frames, time_interval_ms);

    % --- 4. Loop Through Frames, Plot, and Save to GIF ---
    for k = 1:n_frames
        start_t = start_times(k);
        end_t = start_t + time_window_sec;
        time_idx = time_vector >= start_t & time_vector < end_t;
        
        topo_intercept_win = mean(intercept_betas(:, time_idx), 2);
        
        clf(fig);
        ax = axes;
        topoplot(topo_intercept_win, chanlocs, 'maplimits', [-2, 2], 'electrodes', 'on');
        title(ax, sprintf('Control Topo\n%.0f to %.0f ms', start_t*1000, end_t*1000));
        colorbar;
        
        drawnow;
        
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