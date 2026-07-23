function plot_control_topo_timeseries(all_subjects_results, chanlocs, time_window_ms)
% PLOT_CONTROL_TOPO_TIMESERIES - Creates a 2-row time-series of topography maps
% comparing the intercept (control) betas and the mind-wandering betas.
% This version assumes the input structure already contains the separated beta fields.
%
% Usage:
%   plot_control_topo_timeseries(all_subjects_results, EEG.chanlocs, 50);
%
% Inputs:
%   all_subjects_results - Struct array where each element has fields '.intercept'
%                          and '.mw' containing the beta coefficients for that subject.
%   chanlocs             - EEGLAB channel location structure.
%   time_window_ms       - The width of each time frame for the topoplots (e.g., 50).

    % --- 1. Data Preparation (Simplified) ---
    fprintf('Preparing data by averaging betas across subjects...\n');
    
    % Get dimensions from the first subject's data
    num_subjects = numel(all_subjects_results);
    [num_channels, num_timepoints] = size(all_subjects_results(1).intercept);
    
    % Pre-allocate 3D matrices to hold data from all subjects
    all_intercept_betas = nan(num_subjects, num_channels, num_timepoints);
    all_mw_betas = nan(num_subjects, num_channels, num_timepoints);
    
    % Aggregate betas from the new structure fields
    for s = 1:num_subjects
        if isfield(all_subjects_results(s), 'intercept') && ~isempty(all_subjects_results(s).intercept)
            all_intercept_betas(s, :, :) = all_subjects_results(s).intercept;
            all_mw_betas(s, :, :) = all_subjects_results(s).mw;
        end
    end
    
    % Calculate the grand average by taking the mean across subjects
    intercept_betas = squeeze(mean(all_intercept_betas, 1, 'omitnan'));
    mw_betas = squeeze(mean(all_mw_betas, 1, 'omitnan'));
    
    % Get the time vector from the first subject
    time_vector = all_subjects_results(1).time;

    % --- 2. Define Time Frames and Figure Layout ---
    time_window_sec = time_window_ms / 1000;
    start_times = time_vector(1):time_window_sec:time_vector(end)-time_window_sec;
    n_frames = length(start_times);

    figure('Name', 'Control vs. MW Beta Topography Time-Series', 'Color', 'w', 'Position', [50, 50, 1800, 500]);
    t = tiledlayout(2, n_frames, 'TileSpacing', 'compact', 'Padding', 'compact');
    
    % --- 3. Pre-calculate global color limits for consistency ---
    max_abs_intercept = max(abs(intercept_betas(:)));
    max_abs_mw = max(abs(mw_betas(:)));
    symmetrical_limit = max(max_abs_intercept, max_abs_mw);
    
    fprintf('Calculating and plotting %d topography frames...\n', n_frames);

    % --- 4. Loop through frames and plot topographies ---
    for k = 1:n_frames
        start_t = start_times(k);
        end_t = start_t + time_window_sec;
        time_idx = time_vector >= start_t & time_vector < end_t;
        
        % Average betas over the current time window
        topo_intercept_win = mean(intercept_betas(:, time_idx), 2);
        topo_mw_win = mean(mw_betas(:, time_idx), 2);
        
        % --- ROW 1: Plot the Intercept (Control) topography ---
        ax1 = nexttile(k);
        topoplot(topo_intercept_win, chanlocs, 'maplimits', [-2, 2], 'electrodes', 'off');
        title(sprintf('%.0f-%.0f ms', start_t*1000, end_t*1000));
        if k == 1, ylabel('Intercept Betas'); end

        % --- ROW 2: Plot the is_mw topography ---
        ax2 = nexttile(n_frames + k);
        topoplot(topo_mw_win, chanlocs, 'maplimits', [-2, 2], 'electrodes', 'off');
        if k == 1, ylabel('is_mw Betas'); end
    end
    
    % --- 5. Add colorbars ---
    cb1 = colorbar(ax1); 
    cb1.Layout.Tile = 'east';
    ylabel(cb1, 'Beta Amplitude');
    
    cb2 = colorbar(ax2); 
    cb2.Layout.Tile = 'east';
    ylabel(cb2, 'Beta Amplitude');
    
    fprintf('--- Visualization complete. ---\n');
end