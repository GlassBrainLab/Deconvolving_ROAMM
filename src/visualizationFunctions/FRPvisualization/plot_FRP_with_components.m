function plot_FRP_with_components(all_subjects_results, chanlocs, channels_of_interest, component_windows)
% PLOT_FRP_WITH_COMPONENTS - Visualizes grand average FRPs with highlighted
% channels and key ERP component topographies. Creates three separate figures:
% Mind Wandering, On-Task, and Difference (MW - On-Task).
%
% Usage:
%   % Plot both conditions, highlighting Oz (blue) and Fz (red)
%   plot_FRP_with_components(all_subjects_results, EEG.chanlocs, {'Oz', 'Fz'});
%   % With custom component windows
%   plot_FRP_with_components(all_subjects_results, EEG.chanlocs, {'Oz', 'Fz'}, component_windows);
%
% Inputs:
%   all_subjects_results - Struct array with results for each subject from Unfold.
%   chanlocs             - EEGLAB channel location structure.
%   channels_of_interest - Cell array with exactly TWO channel names to highlight.
%                          The first is plotted in blue, the second in red.
%   component_windows    - (Optional) Cell array defining component time windows.
%                          Format: {'ComponentName', [start_time, end_time]; ...}
%                          If not provided, uses default windows including Late potential.

    % --- 0. Configuration Variables (Easy to Modify) ---
    TOPO_LIM_MIN = -1;  % Minimum topography colorbar limit
    TOPO_LIM_MAX = 1;   % Maximum topography colorbar limit
    HIGHLIGHT_FILL_COLOR = [0.05, 0.05, 0.045];  % Color for highlighted component regions
    HIGHLIGHT_TEXT_BG_COLOR = [0.7, 0.7, 0.7];  % Background color for component labels
    POSTERIOR_ROI_CHANNELS = {'PO3', 'PO4', 'PO7', 'PO8', 'POz', 'O1', 'Oz', 'O2', 'Iz'};

    % --- 0.5. Setup Save Directory ---
    save_dir = 'FRP_Group_Plots';
    if ~isfolder(save_dir)
        mkdir(save_dir);
        fprintf('Created directory for saving plots: ./%s/\n', save_dir);
    end

    % --- 1. Input Validation and Setup ---
    if nargin < 3 || numel(channels_of_interest) ~= 2 || ~iscell(channels_of_interest)
        error('Input "channels_of_interest" must be a cell array containing exactly two channel names.');
    end
    fprintf('--- Preparing data for visualization ---\n');
    time_vector = all_subjects_results(1).time;
    num_subjects = numel(all_subjects_results);
    num_channels = size(all_subjects_results(1).y_mw, 1);

    % --- 2. Data Preparation for Both Conditions ---
    all_subject_data_mw = nan(num_subjects, num_channels, numel(time_vector));
    all_subject_data_nomw = nan(num_subjects, num_channels, numel(time_vector));
    valid_subjects = 0;
    
    for s = 1:num_subjects
        if isfield(all_subjects_results(s), 'y_mw') && ~isempty(all_subjects_results(s).y_mw)
            valid_subjects = valid_subjects + 1;
            all_subject_data_mw(s, :, :) = all_subjects_results(s).y_mw;
            all_subject_data_nomw(s, :, :) = all_subjects_results(s).y_nomw;
        end
    end
    fprintf('Found valid data for %d subjects.\n', valid_subjects);
    grand_avg_data_mw = squeeze(mean(all_subject_data_mw, 1, 'omitnan'));
    grand_avg_data_nomw = squeeze(mean(all_subject_data_nomw, 1, 'omitnan'));
    
    % Calculate difference
    grand_avg_data_diff = grand_avg_data_mw - grand_avg_data_nomw;
    
    % --- 3. Calculate Statistics for Difference Map ---
    fprintf('Calculating statistics for difference maps...\n');
    p_values_raw = nan(num_channels, numel(time_vector));
    for ch = 1:num_channels
        for t = 1:numel(time_vector)
            vals_mw = all_subject_data_mw(:, ch, t);
            vals_nomw = all_subject_data_nomw(:, ch, t);
            valid = ~isnan(vals_mw) & ~isnan(vals_nomw);
            if sum(valid) > 2
                [~, p_values_raw(ch, t)] = ttest(vals_mw(valid), vals_nomw(valid));
            end
        end
    end
    
    % FDR Correction
    p_values_flat = p_values_raw(:);
    if exist('mafdr', 'file')
        p_fdr_flat = mafdr(p_values_flat, 'BHFDR', true);
    else
        warning('mafdr not found. Using raw p-values.');
        p_fdr_flat = p_values_flat;
    end
    p_values_fdr = reshape(p_fdr_flat, num_channels, numel(time_vector));
    
    % --- 4. Define Component Windows (with default if not provided) ---
    if nargin < 4 || isempty(component_windows)
        component_windows = {
            'P1', [0.08, 0.12];   % 80-120 ms
            'N1', [0.12, 0.20];   % 130-200 ms
            'P2', [0.20, 0.25];   % 200-250 ms
            'N2', [0.25, 0.3];    % 250-300 ms
            'P3', [0.3, 0.5];     % 300-500 ms
            'Late', [0.5, 0.8]    % 500-800 ms (late potential after P300)
        };
    end
    
    all_chan_names = {chanlocs.labels};
    [~, ch_idx1] = ismember(channels_of_interest{1}, all_chan_names);
    [~, ch_idx2] = ismember(channels_of_interest{2}, all_chan_names);
    
    if ch_idx1 == 0 || ch_idx2 == 0
        error('One or both channels of interest were not found in the chanlocs structure.');
    end
    
    color_mw = [0.5, 0.5, 0.5]; % Red/Orange
    color_nomw = [0.5, 0.5, 0.5];   % Blue
    color_diff = [0.5, 0.5, 0.5]; % Purple
    
    % --- 5. Figure 1: Mind Wandering Condition ---
    fprintf('Creating Figure 1: Mind Wandering...\n');
    num_components = size(component_windows, 1);
    fig1 = figure('Name', 'FRP Visualization: Mind Wandering', 'Color', 'w', 'Position', [100, 100, 1600, 1000]);
    tiledlayout(2, num_components, 'TileSpacing', 'loose', 'Padding', 'compact');
    
    % Top row: FRP time course
    ax_frp = nexttile(1, [1, num_components]);
    hold(ax_frp, 'on');
    
    % Plot all channels (background)
    plot(ax_frp, time_vector, grand_avg_data_mw', 'Color', [color_mw, 0.3], 'LineWidth', 0.5, 'HandleVisibility', 'off');
    
    % Highlight channels of interest
    h_ch1 = plot(ax_frp, time_vector, grand_avg_data_mw(ch_idx1, :), 'Color', [0.1, 0.1, 0.8, 0.8], ...
                 'LineWidth', 2.5, 'DisplayName', channels_of_interest{1});
    h_ch2 = plot(ax_frp, time_vector, grand_avg_data_mw(ch_idx2, :), 'Color', [0.8, 0.1, 0.1, 0.8], ...
                 'LineWidth', 2.5, 'DisplayName', channels_of_interest{2});
    
    % Add highlighted regions for component windows
    % Calculate adaptive y-limits
    y_data_range = [min(grand_avg_data_mw(:)), max(grand_avg_data_mw(:))];
    y_padding = (y_data_range(2) - y_data_range(1)) * 0.1;
    y_lims_current = [y_data_range(1) - y_padding, y_data_range(2) + y_padding];
    
    for i = 1:size(component_windows, 1)
        comp_name = component_windows{i, 1};
        time_win = component_windows{i, 2};
        time_idx = time_vector >= time_win(1) & time_vector <= time_win(2);
        
        % Highlight the component window with a shaded region
        fill(ax_frp, [time_vector(time_idx), fliplr(time_vector(time_idx))], ...
             [repmat(y_lims_current(1), 1, sum(time_idx)), repmat(y_lims_current(2), 1, sum(time_idx))], ...
             HIGHLIGHT_FILL_COLOR, 'FaceAlpha', 0.15, 'EdgeColor', 'none', 'HandleVisibility', 'off');
        
        % Add text label in the center of the highlighted region
        mid_time = mean(time_win);
        mid_y = (y_lims_current(1) + y_lims_current(2)) / 2;
        text(ax_frp, mid_time, mid_y, comp_name, 'HorizontalAlignment', 'center', ...
             'FontSize', 19, 'FontWeight', 'bold', 'BackgroundColor', HIGHLIGHT_TEXT_BG_COLOR, 'EdgeColor', 'k', 'Margin', 2);
    end
    
    xline(ax_frp, 0, 'k--', 'LineWidth', 1, 'HandleVisibility', 'off');
    yline(ax_frp, 0, 'k--', 'LineWidth', 0.5, 'HandleVisibility', 'off');
    title(ax_frp, 'Mind Wandering - Fixation-Related Potential (FRP)', 'FontSize', 25, 'FontWeight', 'bold');
    xlabel(ax_frp, 'Time from Fixation Onset (s)', 'FontSize', 21);
    ylabel(ax_frp, 'Amplitude (\muV)', 'FontSize', 21);
    legend(ax_frp, [h_ch1, h_ch2], 'Location', 'best', 'FontSize', 19);
    set(ax_frp, 'FontSize', 21);
    % Set adaptive y-limits (already calculated above for arrows)
    ylim(ax_frp, y_lims_current);
    hold(ax_frp, 'off');
    
    % Bottom row: Component topographies
    % Hard-coded limits for topography colorbars
    topo_lims_mw = [TOPO_LIM_MIN, TOPO_LIM_MAX];
    
    for i = 1:size(component_windows, 1)
        comp_name = component_windows{i, 1};
        time_win = component_windows{i, 2};
        ax_topo = nexttile(num_components + i);
        time_idx = time_vector >= time_win(1) & time_vector <= time_win(2);
        topo_data = mean(grand_avg_data_mw(:, time_idx), 2);
        if exist('topoplot', 'file')
            topoplot(topo_data, chanlocs, 'maplimits', topo_lims_mw, 'electrodes', 'on', 'style', 'map');
        else
            axis(ax_topo, 'off');
            text(0.5, 0.5, sprintf('%s\n(%.0f-%.0f ms)', comp_name, time_win(1)*1000, time_win(2)*1000), ...
                 'HorizontalAlignment', 'center', 'FontSize', 21);
        end
        title(sprintf('%s (%.0f-%.0f ms)', comp_name, time_win(1)*1000, time_win(2)*1000), ...
              'FontSize', 21, 'FontWeight', 'bold');
    end
    
    if exist('topoplot', 'file')
        % Add colorbar to the last topography plot (rightmost)
        cb = colorbar(ax_topo);
        ylabel(cb, 'Amplitude (\muV)', 'FontSize', 19);
        set(cb, 'FontSize', 18);
    end
    
    sgtitle(fig1, 'Mind Wandering Condition', 'FontSize', 28, 'FontWeight', 'bold');
    
    % Save Figure 1
    filename1 = fullfile(save_dir, 'FRP_Components_MW.png');
    saveas(fig1, filename1);
    fprintf('Saved: %s\n', filename1);
    
    % --- 6. Figure 2: On-Task Condition ---
    fprintf('Creating Figure 2: On-Task...\n');
    fig2 = figure('Name', 'FRP Visualization: On-Task', 'Color', 'w', 'Position', [200, 100, 1600, 1000]);
    tiledlayout(2, num_components, 'TileSpacing', 'loose', 'Padding', 'compact');
    
    % Top row: FRP time course
    ax_frp = nexttile(1, [1, num_components]);
    hold(ax_frp, 'on');
    
    % Plot all channels (background)
    plot(ax_frp, time_vector, grand_avg_data_nomw', 'Color', [color_nomw, 0.3], 'LineWidth', 0.5, 'HandleVisibility', 'off');
    
    % Highlight channels of interest
    h_ch1 = plot(ax_frp, time_vector, grand_avg_data_nomw(ch_idx1, :), 'Color', [0.1, 0.1, 0.8, 0.8], ...
                 'LineWidth', 2.5, 'DisplayName', channels_of_interest{1});
    h_ch2 = plot(ax_frp, time_vector, grand_avg_data_nomw(ch_idx2, :), 'Color', [0.8, 0.1, 0.1, 0.8], ...
                 'LineWidth', 2.5, 'DisplayName', channels_of_interest{2});
    
    % Add highlighted regions for component windows
    % Calculate adaptive y-limits
    y_data_range = [min(grand_avg_data_nomw(:)), max(grand_avg_data_nomw(:))];
    y_padding = (y_data_range(2) - y_data_range(1)) * 0.1;
    y_lims_current = [y_data_range(1) - y_padding, y_data_range(2) + y_padding];
    
    for i = 1:size(component_windows, 1)
        comp_name = component_windows{i, 1};
        time_win = component_windows{i, 2};
        time_idx = time_vector >= time_win(1) & time_vector <= time_win(2);
        
        % Highlight the component window with a shaded region
        fill(ax_frp, [time_vector(time_idx), fliplr(time_vector(time_idx))], ...
             [repmat(y_lims_current(1), 1, sum(time_idx)), repmat(y_lims_current(2), 1, sum(time_idx))], ...
             HIGHLIGHT_FILL_COLOR, 'FaceAlpha', 0.15, 'EdgeColor', 'none', 'HandleVisibility', 'off');
        
        % Add text label in the center of the highlighted region
        mid_time = mean(time_win);
        mid_y = (y_lims_current(1) + y_lims_current(2)) / 2;
        text(ax_frp, mid_time, mid_y, comp_name, 'HorizontalAlignment', 'center', ...
             'FontSize', 19, 'FontWeight', 'bold', 'BackgroundColor', HIGHLIGHT_TEXT_BG_COLOR, 'EdgeColor', 'k', 'Margin', 2);
    end
    
    xline(ax_frp, 0, 'k--', 'LineWidth', 1, 'HandleVisibility', 'off');
    yline(ax_frp, 0, 'k--', 'LineWidth', 0.5, 'HandleVisibility', 'off');
    title(ax_frp, 'On-Task - Fixation-Related Potential (FRP)', 'FontSize', 25, 'FontWeight', 'bold');
    xlabel(ax_frp, 'Time from Fixation Onset (s)', 'FontSize', 21);
    ylabel(ax_frp, 'Amplitude (\muV)', 'FontSize', 21);
    legend(ax_frp, [h_ch1, h_ch2], 'Location', 'best', 'FontSize', 19);
    set(ax_frp, 'FontSize', 21);
    % Adaptive y-limits based on data
    y_data_range = [min(grand_avg_data_nomw(:)), max(grand_avg_data_nomw(:))];
    y_padding = (y_data_range(2) - y_data_range(1)) * 0.1;
    ylim(ax_frp, [y_data_range(1) - y_padding, y_data_range(2) + y_padding]);
    hold(ax_frp, 'off');
    
    % Bottom row: Component topographies
    % Hard-coded limits for topography colorbars
    topo_lims_nomw = [TOPO_LIM_MIN, TOPO_LIM_MAX];
    
    for i = 1:size(component_windows, 1)
        comp_name = component_windows{i, 1};
        time_win = component_windows{i, 2};
        ax_topo = nexttile(num_components + i);
        time_idx = time_vector >= time_win(1) & time_vector <= time_win(2);
        topo_data = mean(grand_avg_data_nomw(:, time_idx), 2);
        if exist('topoplot', 'file')
            topoplot(topo_data, chanlocs, 'maplimits', topo_lims_nomw, 'electrodes', 'on', 'style', 'map');
        else
            axis(ax_topo, 'off');
            text(0.5, 0.5, sprintf('%s\n(%.0f-%.0f ms)', comp_name, time_win(1)*1000, time_win(2)*1000), ...
                 'HorizontalAlignment', 'center', 'FontSize', 21);
        end
        title(sprintf('%s (%.0f-%.0f ms)', comp_name, time_win(1)*1000, time_win(2)*1000), ...
              'FontSize', 21, 'FontWeight', 'bold');
    end
    
    if exist('topoplot', 'file')
        % Add colorbar to the last topography plot (rightmost)
        cb = colorbar(ax_topo);
        ylabel(cb, 'Amplitude (\muV)', 'FontSize', 19);
        set(cb, 'FontSize', 18);
    end
    
    sgtitle(fig2, 'On-Task Condition', 'FontSize', 28, 'FontWeight', 'bold');
    
    % Save Figure 2
    filename2 = fullfile(save_dir, 'FRP_Components_OnTask.png');
    saveas(fig2, filename2);
    fprintf('Saved: %s\n', filename2);
    
    % --- 7. Figure 3: Difference (MW - On-Task) ---
    fprintf('Creating Figure 3: Difference...\n');
    fig3 = figure('Name', 'FRP Visualization: Difference (MW - On-Task)', 'Color', 'w', 'Position', [300, 100, 1600, 1000]);
    tiledlayout(2, num_components, 'TileSpacing', 'loose', 'Padding', 'compact');
    
    % Top row: FRP difference time course
    ax_frp = nexttile(1, [1, num_components]);
    hold(ax_frp, 'on');
    
    % Plot all channels (background)
    plot(ax_frp, time_vector, grand_avg_data_diff', 'Color', [color_diff, 0.3], 'LineWidth', 0.5, 'HandleVisibility', 'off');
    
    % Highlight channels of interest
    h_ch1 = plot(ax_frp, time_vector, grand_avg_data_diff(ch_idx1, :), 'Color', [0.1, 0.1, 0.8, 0.8], ...
                 'LineWidth', 2.5, 'DisplayName', channels_of_interest{1});
    h_ch2 = plot(ax_frp, time_vector, grand_avg_data_diff(ch_idx2, :), 'Color', [0.8, 0.1, 0.1, 0.8], ...
                 'LineWidth', 2.5, 'DisplayName', channels_of_interest{2});
    
    % Add highlighted regions for component windows
    % Calculate adaptive y-limits
    y_data_range = [min(grand_avg_data_diff(:)), max(grand_avg_data_diff(:))];
    y_padding = (y_data_range(2) - y_data_range(1)) * 0.1;
    y_lims_current = [y_data_range(1) - y_padding, y_data_range(2) + y_padding];
    
    for i = 1:size(component_windows, 1)
        comp_name = component_windows{i, 1};
        time_win = component_windows{i, 2};
        time_idx = time_vector >= time_win(1) & time_vector <= time_win(2);
        
        % Highlight the component window with a shaded region
        fill(ax_frp, [time_vector(time_idx), fliplr(time_vector(time_idx))], ...
             [repmat(y_lims_current(1), 1, sum(time_idx)), repmat(y_lims_current(2), 1, sum(time_idx))], ...
             HIGHLIGHT_FILL_COLOR, 'FaceAlpha', 0.15, 'EdgeColor', 'none', 'HandleVisibility', 'off');
        
        % Add text label in the center of the highlighted region
        mid_time = mean(time_win);
        mid_y = (y_lims_current(1) + y_lims_current(2)) / 2;
        text(ax_frp, mid_time, mid_y, comp_name, 'HorizontalAlignment', 'center', ...
             'FontSize', 19, 'FontWeight', 'bold', 'BackgroundColor', HIGHLIGHT_TEXT_BG_COLOR, 'EdgeColor', 'k', 'Margin', 2);
    end
    
    xline(ax_frp, 0, 'k--', 'LineWidth', 1, 'HandleVisibility', 'off');
    yline(ax_frp, 0, 'k--', 'LineWidth', 0.5, 'HandleVisibility', 'off');
    title(ax_frp, 'Difference (Mind Wandering - On-Task) - Fixation-Related Potential (FRP)', ...
          'FontSize', 25, 'FontWeight', 'bold');
    xlabel(ax_frp, 'Time from Fixation Onset (s)', 'FontSize', 21);
    ylabel(ax_frp, 'Amplitude Difference (\muV)', 'FontSize', 21);
    legend(ax_frp, [h_ch1, h_ch2], 'Location', 'best', 'FontSize', 19);
    set(ax_frp, 'FontSize', 21);
    % Set adaptive y-limits (already calculated above)
    ylim(ax_frp, y_lims_current);
    hold(ax_frp, 'off');
    
    % Bottom row: Component difference topographies
    % N1 and Late only: highlight significant Posterior ROI electrodes in white
    topo_lims_diff = [-0.5, 0.5];
    [~, posterior_chan_idx] = ismember(POSTERIOR_ROI_CHANNELS, all_chan_names);
    posterior_chan_idx = posterior_chan_idx(posterior_chan_idx > 0);
    
    for i = 1:size(component_windows, 1)
        comp_name = component_windows{i, 1};
        time_win = component_windows{i, 2};
        ax_topo = nexttile(num_components + i);
        time_idx = time_vector >= time_win(1) & time_vector <= time_win(2);
        topo_data = mean(grand_avg_data_diff(:, time_idx), 2);
        
        % For N1 and Late only: white highlight for significant Posterior ROI electrodes
        is_n1_or_late = strcmpi(comp_name, 'N1') || strcmpi(comp_name, 'Late');
        topo_args = {'maplimits', topo_lims_diff, 'electrodes', 'on', 'style', 'map'};
        if is_n1_or_late && ~isempty(posterior_chan_idx)
            p_vals_component = mean(p_values_fdr(:, time_idx), 2);
            posterior_sig = posterior_chan_idx(p_vals_component(posterior_chan_idx) < 0.05);
            if ~isempty(posterior_sig)
                topo_args = [topo_args, {'emarker2', {posterior_sig, 'o', 'w', 8, 1}}];
            end
        end
        
        if exist('topoplot', 'file')
            topoplot(topo_data, chanlocs, topo_args{:});
        else
            axis(ax_topo, 'off');
            text(0.5, 0.5, sprintf('%s\n(%.0f-%.0f ms)', comp_name, time_win(1)*1000, time_win(2)*1000), ...
                 'HorizontalAlignment', 'center', 'FontSize', 21);
        end
        title(sprintf('%s (%.0f-%.0f ms)', comp_name, time_win(1)*1000, time_win(2)*1000), ...
              'FontSize', 21, 'FontWeight', 'bold');
    end
    
    if exist('topoplot', 'file')
        % Add colorbar to the last topography plot (rightmost)
        cb = colorbar(ax_topo);
        ylabel(cb, 'Amplitude Difference (\muV)', 'FontSize', 19);
        set(cb, 'FontSize', 18);
    end
    
    sgtitle(fig3, 'Difference (Mind Wandering - On-Task) - Significant electrodes (p < 0.05, FDR) highlighted', ...
            'FontSize', 28, 'FontWeight', 'bold');
    
    % Save Figure 3
    filename3 = fullfile(save_dir, 'FRP_Components_Difference.png');
    saveas(fig3, filename3);
    fprintf('Saved: %s\n', filename3);
    
    fprintf('--- Visualization complete. ---\n');
end
