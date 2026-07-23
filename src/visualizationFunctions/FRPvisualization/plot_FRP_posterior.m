function plot_FRP_posterior(all_subjects_results, chanlocs, component_windows)
% PLOT_FRP_HERO_POSTERIOR - Single ROI Overlay "Hero" Plot for Posterior ROI.
%
% Creates one figure: Grand Average On-Task (blue) and Grand Average MW (red)
% for the Posterior ROI, with SEM shading and grey rectangles over the N1 and
% Late time windows where FDR-corrected effects are significant. Proves the
% abstract claim: "N1 is attenuated and Late component differs" in Posterior ROI.
%
% Usage:
%   plot_FRP_hero_posterior(all_subjects_results, EEG.chanlocs);
%   plot_FRP_hero_posterior(all_subjects_results, EEG.chanlocs, component_windows);
%
% Inputs:
%   all_subjects_results - Struct array with .time, .y_mw, .y_nomw per subject.
%   chanlocs             - EEGLAB channel location structure.
%   component_windows    - (Optional) Cell array for significant windows to highlight.
%                          Must include 'N1' and 'Late' with [start_s, end_s].
%                          Default: N1 [0.12, 0.20], Late [0.50, 0.80].

    % --- 0. Configuration ---
    POSTERIOR_CHANNELS = {'PO3', 'PO4', 'PO7', 'PO8', 'POz', 'O1', 'Oz', 'O2', 'Iz'};
    X_LIM_MS = [-300, 800];   % Time axis in ms
    COLOR_ON_TASK = [0.1, 0.3, 0.8];   % Blue
    COLOR_MW      = [0.8, 0.2, 0.2];   % Red
    HIGHLIGHT_COLOR = [0.85, 0.85, 0.85];  % Grey for significant windows
    HIGHLIGHT_ALPHA = 0.35;
    GAP_BETWEEN_MS = 5;   % Gap between component rectangles for clear separation

    % --- 0.5. Save Directory ---
    save_dir = 'FRP_Group_Plots';
    if ~isfolder(save_dir)
        mkdir(save_dir);
        fprintf('Created directory: ./%s/\n', save_dir);
    end

    % --- 1. Significant component windows (N1 and Late only for highlights) ---
    if nargin < 3 || isempty(component_windows)
        component_windows = {
            'N1',   [0.12, 0.20];   % 120-200 ms
            'Late', [0.50, 0.80]    % 500-800 ms
        };
    end

    % --- 2. Data dimensions and time ---
    time_vector = all_subjects_results(1).time;  % in seconds
    num_subjects = numel(all_subjects_results);
    all_chan_names = {chanlocs.labels};
    [~, chan_idx] = ismember(POSTERIOR_CHANNELS, all_chan_names);
    chan_idx = chan_idx(chan_idx > 0);
    if isempty(chan_idx)
        error('None of the Posterior ROI channels found in chanlocs.');
    end
    num_time = numel(time_vector);

    % --- 3. Build subject-level ROI averages (Posterior ROI mean across channels) ---
    roi_mw   = nan(num_subjects, num_time);
    roi_nomw = nan(num_subjects, num_time);
    valid_n  = 0;
    for s = 1:num_subjects
        if isfield(all_subjects_results(s), 'y_mw') && ~isempty(all_subjects_results(s).y_mw)
            valid_n = valid_n + 1;
            roi_mw(s, :)   = mean(all_subjects_results(s).y_mw(chan_idx, :), 1, 'omitnan');
            roi_nomw(s, :) = mean(all_subjects_results(s).y_nomw(chan_idx, :), 1, 'omitnan');
        end
    end
    fprintf('Posterior ROI Hero plot: %d subjects, %d channels.\n', valid_n, numel(chan_idx));

    % --- 4. Grand average and SEM ---
    grand_mw   = mean(roi_mw, 1, 'omitnan');
    grand_nomw = mean(roi_nomw, 1, 'omitnan');
    sem_mw   = std(roi_mw, 0, 1, 'omitnan') / sqrt(valid_n);
    sem_nomw = std(roi_nomw, 0, 1, 'omitnan') / sqrt(valid_n);

    % Time in ms for plotting
    time_ms = time_vector(:) * 1000;

    % --- 5. Figure: single axes, -200 to 800 ms ---
    fig = figure('Name', 'FRP Hero Plot - Posterior ROI', 'Color', 'w', 'Position', [100, 100, 900, 550]);
    ax = axes(fig);
    hold(ax, 'on');

    % Restrict to requested time range for display
    in_range = time_ms >= X_LIM_MS(1) & time_ms <= X_LIM_MS(2);
    t_plot = time_ms(in_range);
    y_lim_min = min([grand_mw(in_range) - sem_mw(in_range), grand_nomw(in_range) - sem_nomw(in_range)]);
    y_lim_max = max([grand_mw(in_range) + sem_mw(in_range), grand_nomw(in_range) + sem_nomw(in_range)]);
    y_pad = (y_lim_max - y_lim_min) * 0.08;
    if y_pad < 0.1
        y_pad = 0.1;
    end
    y_lims = [y_lim_min - y_pad, y_lim_max + y_pad];

    % Draw grey rectangles for significant windows (N1, Late) with gap between them
    half_gap = GAP_BETWEEN_MS / 2;
    for i = 1:size(component_windows, 1)
        win_s = component_windows{i, 2};
        x1 = win_s(1) * 1000;
        x2 = win_s(2) * 1000;
        % Shrink inner edges to create visible gap between adjacent windows
        if i > 1
            x1 = x1 + half_gap;
        end
        if i < size(component_windows, 1)
            x2 = x2 - half_gap;
        end
        if x1 < X_LIM_MS(2) && x2 > X_LIM_MS(1)
            x1 = max(x1, X_LIM_MS(1));
            x2 = min(x2, X_LIM_MS(2));
            rectangle(ax, 'Position', [x1, y_lims(1), x2 - x1, y_lims(2) - y_lims(1)], ...
                'FaceColor', HIGHLIGHT_COLOR, 'EdgeColor', 'none', 'FaceAlpha', HIGHLIGHT_ALPHA, ...
                'HandleVisibility', 'off');
        end
    end

    % Zero lines (excluded from legend)
    xline(ax, 0, 'k-', 'LineWidth', 0.8, 'HandleVisibility', 'off');
    yline(ax, 0, 'k-', 'LineWidth', 0.5, 'HandleVisibility', 'off');

    % On-Task: blue line + SEM shading (shading excluded from legend)
    y_nomw_plot = grand_nomw(in_range);
    sem_nomw_plot = sem_nomw(in_range);
    fill(ax, [t_plot(:); flipud(t_plot(:))], ...
        [(y_nomw_plot(:) - sem_nomw_plot(:)); flipud(y_nomw_plot(:) + sem_nomw_plot(:))], ...
        COLOR_ON_TASK, 'FaceAlpha', 0.25, 'EdgeColor', 'none', 'HandleVisibility', 'off');
    h_nomw = plot(ax, t_plot, y_nomw_plot, 'Color', COLOR_ON_TASK, 'LineWidth', 2.5, 'DisplayName', 'On-Task');

    % MW: red line + SEM shading (shading excluded from legend)
    y_mw_plot = grand_mw(in_range);
    sem_mw_plot = sem_mw(in_range);
    fill(ax, [t_plot(:); flipud(t_plot(:))], ...
        [(y_mw_plot(:) - sem_mw_plot(:)); flipud(y_mw_plot(:) + sem_mw_plot(:))], ...
        COLOR_MW, 'FaceAlpha', 0.25, 'EdgeColor', 'none', 'HandleVisibility', 'off');
    h_mw = plot(ax, t_plot, y_mw_plot, 'Color', COLOR_MW, 'LineWidth', 2.5, 'DisplayName', 'Mind Wandering');

    xlim(ax, X_LIM_MS);
    ylim(ax, y_lims);
    xlabel(ax, 'Time (ms)', 'FontSize', 21);
    ylabel(ax, 'Amplitude (\muV)', 'FontSize', 21);
    title(ax, 'Posterior ROI: On-Task vs Mind Wandering (Gray = N1 & Late windows)', 'FontSize', 23, 'FontWeight', 'bold');
    legend(ax, [h_nomw, h_mw], {'On-Task', 'Mind Wandering'}, 'Location', 'best', 'FontSize', 19);
    set(ax, 'FontSize', 19);
    hold(ax, 'off');

    % Save
    out_path = fullfile(save_dir, 'Posterior_ROI_Hero.png');
    saveas(fig, out_path);
    fprintf('Saved: %s\n', out_path);
    fprintf('--- Hero plot complete. ---\n');
end
