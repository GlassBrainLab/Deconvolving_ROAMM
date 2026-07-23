function plot_temporoparietal_asymmetry(all_subjects_results, chanlocs)
% PLOT_TEMPOROPARIETAL_ASYMMETRY - Visualizes temporal-parietal hemispheric
% asymmetry with individual channel FRPs and bar charts of P1/N1 mean asymmetry scores.
% Always plots both Mind Wandering and On-Task conditions.
%
% Usage:
%   % Plot temporal-parietal asymmetry analysis
%   plot_temporoparietal_asymmetry(all_subjects_results, EEG.chanlocs);
%
% Inputs:
%   all_subjects_results - Struct array with results for each subject.
%   chanlocs             - EEGLAB channel location structure.
%
% Reference:
%   Broadway et al. (2015). Early event-related brain potentials and 
%   hemispheric asymmetries reveal mind-wandering while reading and 
%   predict comprehension. Biological Psychology, 107, 31-43.

    % --- 0. Configuration Variables (Easy to Modify) ---
    % Note: Time series plots use adaptive y-limits based on data
    P1_WINDOW = [0.06, 0.12];  % P1 time window (60-120 ms)
    N1_WINDOW = [0.15, 0.20];  % N1 time window (150-200 ms)
    
    % --- 0. Input Handling & Setup ---
    
    % Create a directory to save the output PNG files
    save_dir = 'FRP_Group_Plots';
    if ~isfolder(save_dir)
        mkdir(save_dir);
        fprintf('Created directory for saving plots: ./%s/\n', save_dir);
    end

    % --- 1. Define Temporal-Parietal Channel Groups ---
    left_temporoparietal_channels = {'TP7', 'CP5', 'P5', 'P7'};
    right_temporoparietal_channels = {'TP8', 'CP6', 'P6', 'P8'};
    
    % --- 2. Data Preparation ---
    fprintf('Preparing data for temporal-parietal asymmetry analysis...\n');
    num_subjects = numel(all_subjects_results);
    num_channels = numel(chanlocs);
    time_vector = all_subjects_results(1).time;

    all_subject_data_mw = nan(num_subjects, num_channels, numel(time_vector));
    all_subject_data_nomw = nan(num_subjects, num_channels, numel(time_vector));
    
    for s = 1:num_subjects
        if isfield(all_subjects_results(s), 'y_mw') && ~isempty(all_subjects_results(s).y_mw)
            all_subject_data_mw(s, :, :) = all_subjects_results(s).y_mw;
            all_subject_data_nomw(s, :, :) = all_subjects_results(s).y_nomw;
        end
    end

    grand_avg_mw = squeeze(mean(all_subject_data_mw, 1, 'omitnan'));
    sem_mw = squeeze(std(all_subject_data_mw, 0, 1, 'omitnan')) / sqrt(num_subjects);
    grand_avg_nomw = squeeze(mean(all_subject_data_nomw, 1, 'omitnan'));
    sem_nomw = squeeze(std(all_subject_data_nomw, 0, 1, 'omitnan')) / sqrt(num_subjects);
    
    all_chan_names = {chanlocs.labels};
    
    % Find channel indices
    [~, left_indices] = ismember(left_temporoparietal_channels, all_chan_names);
    left_indices = left_indices(left_indices > 0);
    [~, right_indices] = ismember(right_temporoparietal_channels, all_chan_names);
    right_indices = right_indices(right_indices > 0);
    
    if isempty(left_indices) || isempty(right_indices)
        error('Could not find sufficient temporal-parietal channels. Found %d left and %d right channels.', ...
              numel(left_indices), numel(right_indices));
    end
    
    fprintf('Found %d left hemisphere and %d right hemisphere temporal-parietal channels.\n', ...
            numel(left_indices), numel(right_indices));
    
    % --- 3. Calculate Hemisphere Averages and Asymmetry ---
    % Average across channels within each hemisphere
    left_avg_mw = mean(grand_avg_mw(left_indices, :), 1);
    right_avg_mw = mean(grand_avg_mw(right_indices, :), 1);
    left_avg_nomw = mean(grand_avg_nomw(left_indices, :), 1);
    right_avg_nomw = mean(grand_avg_nomw(right_indices, :), 1);
    
    % Calculate SEM for hemisphere averages
    left_sem_mw = sqrt(mean(sem_mw(left_indices, :).^2, 1)) / sqrt(numel(left_indices));
    right_sem_mw = sqrt(mean(sem_mw(right_indices, :).^2, 1)) / sqrt(numel(right_indices));
    left_sem_nomw = sqrt(mean(sem_nomw(left_indices, :).^2, 1)) / sqrt(numel(left_indices));
    right_sem_nomw = sqrt(mean(sem_nomw(right_indices, :).^2, 1)) / sqrt(numel(right_indices));
    
    % Calculate asymmetry (Right - Left) as in Broadway et al. (2015)
    asymmetry_mw = right_avg_mw - left_avg_mw;
    asymmetry_nomw = right_avg_nomw - left_avg_nomw;
    
    % Calculate SEM for asymmetry
    asymmetry_sem_mw = sqrt(right_sem_mw.^2 + left_sem_mw.^2);
    asymmetry_sem_nomw = sqrt(right_sem_nomw.^2 + left_sem_nomw.^2);
    
    % --- 4. Extract Mean Asymmetry Scores for P1 and N1 ---
    % P1: mean asymmetry in P1 window
    p1_time_idx = time_vector >= P1_WINDOW(1) & time_vector <= P1_WINDOW(2);
    p1_asymmetry_mw = asymmetry_mw(p1_time_idx);
    p1_asymmetry_nomw = asymmetry_nomw(p1_time_idx);
    p1_mean_mw = mean(p1_asymmetry_mw, 'omitnan');
    p1_mean_nomw = mean(p1_asymmetry_nomw, 'omitnan');
    
    % N1: mean asymmetry in N1 window
    n1_time_idx = time_vector >= N1_WINDOW(1) & time_vector <= N1_WINDOW(2);
    n1_asymmetry_mw = asymmetry_mw(n1_time_idx);
    n1_asymmetry_nomw = asymmetry_nomw(n1_time_idx);
    n1_mean_mw = mean(n1_asymmetry_mw, 'omitnan');
    n1_mean_nomw = mean(n1_asymmetry_nomw, 'omitnan');
    
    % Calculate SEM for mean asymmetry scores (using subject-level data)
    p1_mean_mw_subj = nan(num_subjects, 1);
    p1_mean_nomw_subj = nan(num_subjects, 1);
    n1_mean_mw_subj = nan(num_subjects, 1);
    n1_mean_nomw_subj = nan(num_subjects, 1);
    
    for s = 1:num_subjects
        if isfield(all_subjects_results(s), 'y_mw') && ~isempty(all_subjects_results(s).y_mw)
            subj_left_mw = mean(all_subject_data_mw(s, left_indices, :), 2);
            subj_right_mw = mean(all_subject_data_mw(s, right_indices, :), 2);
            subj_asym_mw = squeeze(subj_right_mw - subj_left_mw);
            
            subj_left_nomw = mean(all_subject_data_nomw(s, left_indices, :), 2);
            subj_right_nomw = mean(all_subject_data_nomw(s, right_indices, :), 2);
            subj_asym_nomw = squeeze(subj_right_nomw - subj_left_nomw);
            
            p1_mean_mw_subj(s) = mean(subj_asym_mw(p1_time_idx), 'omitnan');
            p1_mean_nomw_subj(s) = mean(subj_asym_nomw(p1_time_idx), 'omitnan');
            n1_mean_mw_subj(s) = mean(subj_asym_mw(n1_time_idx), 'omitnan');
            n1_mean_nomw_subj(s) = mean(subj_asym_nomw(n1_time_idx), 'omitnan');
        end
    end
    
    p1_mean_mw_sem = std(p1_mean_mw_subj, 'omitnan') / sqrt(sum(~isnan(p1_mean_mw_subj)));
    p1_mean_nomw_sem = std(p1_mean_nomw_subj, 'omitnan') / sqrt(sum(~isnan(p1_mean_nomw_subj)));
    n1_mean_mw_sem = std(n1_mean_mw_subj, 'omitnan') / sqrt(sum(~isnan(n1_mean_mw_subj)));
    n1_mean_nomw_sem = std(n1_mean_nomw_subj, 'omitnan') / sqrt(sum(~isnan(n1_mean_nomw_subj)));
    
    % --- 5. Create Figure with Multiple Panels ---
    color_mw = [0.8500, 0.3250, 0.0980]; % Red/Orange
    color_nomw = [0, 0.4470, 0.7410];   % Blue
    
    fig = figure('Name', 'Temporal-Parietal Hemispheric Asymmetry Analysis', 'Color', 'w', ...
                 'Position', [100, 100, 1600, 1200]);
    tiledlayout(3, 3, 'TileSpacing', 'loose', 'Padding', 'compact');
    
    % --- Panel 1: Left Hemisphere Individual Channels ---
    ax1 = nexttile(1, [1, 1]);
    hold(ax1, 'on');
    for i = 1:numel(left_indices)
        chan_idx = left_indices(i);
        chan_name = all_chan_names{chan_idx};
        plot(ax1, time_vector, grand_avg_mw(chan_idx, :), 'Color', [color_mw, 0.6], ...
             'LineWidth', 1.5, 'DisplayName', [chan_name ' (MW)']);
        plot(ax1, time_vector, grand_avg_nomw(chan_idx, :), 'Color', [color_nomw, 0.6], ...
             'LineWidth', 1.5, 'DisplayName', [chan_name ' (On Task)']);
    end
    xline(ax1, 0, 'k--', 'LineWidth', 1);
    yline(ax1, 0, 'k--', 'LineWidth', 0.5);
    title(ax1, 'Left Temporal-Parietal Channels', 'FontSize', 21, 'FontWeight', 'bold');
    xlabel(ax1, 'Time (s)');
    ylabel(ax1, 'Amplitude (\muV)');
    grid(ax1, 'off');
    set(ax1, 'FontSize', 19);
    % Adaptive y-limits
    all_data_left = [grand_avg_mw(left_indices, :); grand_avg_nomw(left_indices, :)];
    y_min = min(all_data_left(:), [], 'omitnan');
    y_max = max(all_data_left(:), [], 'omitnan');
    if ~isfinite(y_min) || ~isfinite(y_max) || (y_min == y_max)
        y_min = -1; y_max = 1; % Default fallback
    end
    y_padding = max((y_max - y_min) * 0.1, 0.1); % Ensure at least 0.1 padding
    ylim(ax1, [y_min - y_padding, y_max + y_padding]);
    legend(ax1, 'Location', 'best', 'FontSize', 16);
    hold(ax1, 'off');
    
    % --- Panel 2: Right Hemisphere Individual Channels ---
    ax2 = nexttile(2, [1, 1]);
    hold(ax2, 'on');
    for i = 1:numel(right_indices)
        chan_idx = right_indices(i);
        chan_name = all_chan_names{chan_idx};
        plot(ax2, time_vector, grand_avg_mw(chan_idx, :), 'Color', [color_mw, 0.6], ...
             'LineWidth', 1.5, 'DisplayName', [chan_name ' (MW)']);
        plot(ax2, time_vector, grand_avg_nomw(chan_idx, :), 'Color', [color_nomw, 0.6], ...
             'LineWidth', 1.5, 'DisplayName', [chan_name ' (On Task)']);
    end
    xline(ax2, 0, 'k--', 'LineWidth', 1);
    yline(ax2, 0, 'k--', 'LineWidth', 0.5);
    title(ax2, 'Right Temporal-Parietal Channels', 'FontSize', 21, 'FontWeight', 'bold');
    xlabel(ax2, 'Time (s)');
    ylabel(ax2, 'Amplitude (\muV)');
    grid(ax2, 'off');
    set(ax2, 'FontSize', 19);
    % Adaptive y-limits
    all_data_right = [grand_avg_mw(right_indices, :); grand_avg_nomw(right_indices, :)];
    y_min = min(all_data_right(:), [], 'omitnan');
    y_max = max(all_data_right(:), [], 'omitnan');
    if ~isfinite(y_min) || ~isfinite(y_max) || (y_min == y_max)
        y_min = -1; y_max = 1; % Default fallback
    end
    y_padding = max((y_max - y_min) * 0.1, 0.1); % Ensure at least 0.1 padding
    ylim(ax2, [y_min - y_padding, y_max + y_padding]);
    legend(ax2, 'Location', 'best', 'FontSize', 16);
    hold(ax2, 'off');
    
    % --- Panel 3: Asymmetry (Right - Left) ---
    ax3 = nexttile(3, [1, 1]);
    hold(ax3, 'on');
    fill(ax3, [time_vector, fliplr(time_vector)], ...
         [asymmetry_nomw - asymmetry_sem_nomw, fliplr(asymmetry_nomw + asymmetry_sem_nomw)], ...
         color_nomw, 'FaceAlpha', 0.2, 'EdgeColor', 'none');
    h_asym_nomw = plot(ax3, time_vector, asymmetry_nomw, 'Color', color_nomw, ...
                       'LineWidth', 2.5, 'DisplayName', 'On Task');
    fill(ax3, [time_vector, fliplr(time_vector)], ...
         [asymmetry_mw - asymmetry_sem_mw, fliplr(asymmetry_mw + asymmetry_sem_mw)], ...
         color_mw, 'FaceAlpha', 0.2, 'EdgeColor', 'none');
    h_asym_mw = plot(ax3, time_vector, asymmetry_mw, 'Color', color_mw, ...
                     'LineWidth', 2.5, 'DisplayName', 'Mind Wandering');
    
    % Calculate y-limits first (before highlighting)
    all_asym_data = [asymmetry_mw(:); asymmetry_nomw(:)];
    y_min = min(all_asym_data, [], 'omitnan');
    y_max = max(all_asym_data, [], 'omitnan');
    if ~isfinite(y_min) || ~isfinite(y_max) || (y_min == y_max)
        y_min = -1; y_max = 1; % Default fallback
    end
    y_padding = max((y_max - y_min) * 0.1, 0.1); % Ensure at least 0.1 padding
    y_lims_ax3 = [y_min - y_padding, y_max + y_padding];
    
    % Highlight P1 and N1 windows
    fill(ax3, [P1_WINDOW(1), P1_WINDOW(2), P1_WINDOW(2), P1_WINDOW(1)], ...
         [y_lims_ax3(1), y_lims_ax3(1), y_lims_ax3(2), y_lims_ax3(2)], ...
         [0.7, 0.7, 0.7], 'FaceAlpha', 0.1, 'EdgeColor', 'none', 'HandleVisibility', 'off');
    fill(ax3, [N1_WINDOW(1), N1_WINDOW(2), N1_WINDOW(2), N1_WINDOW(1)], ...
         [y_lims_ax3(1), y_lims_ax3(1), y_lims_ax3(2), y_lims_ax3(2)], ...
         [0.7, 0.7, 0.7], 'FaceAlpha', 0.1, 'EdgeColor', 'none', 'HandleVisibility', 'off');
    text(ax3, mean(P1_WINDOW), y_lims_ax3(2) * 0.9, 'P1', 'HorizontalAlignment', 'center', ...
         'FontSize', 18, 'FontWeight', 'bold', 'BackgroundColor', 'w', 'EdgeColor', 'k');
    text(ax3, mean(N1_WINDOW), y_lims_ax3(2) * 0.9, 'N1', 'HorizontalAlignment', 'center', ...
         'FontSize', 18, 'FontWeight', 'bold', 'BackgroundColor', 'w', 'EdgeColor', 'k');
    
    xline(ax3, 0, 'k--', 'LineWidth', 1);
    yline(ax3, 0, 'k--', 'LineWidth', 1.5);
    title(ax3, 'Hemispheric Asymmetry (Right - Left)', 'FontSize', 21, 'FontWeight', 'bold');
    xlabel(ax3, 'Time (s)');
    ylabel(ax3, 'Asymmetry (\muV)');
    grid(ax3, 'off');
    set(ax3, 'FontSize', 19);
    % Set adaptive y-limits
    ylim(ax3, y_lims_ax3);
    legend(ax3, [h_asym_mw, h_asym_nomw], 'Location', 'best');
    hold(ax3, 'off');
    
    % --- Panel 4: P1 Mean Asymmetry Bar Chart ---
    ax4 = nexttile(4, [1, 1]);
    hold(ax4, 'on');
    bar_data = [p1_mean_mw, p1_mean_nomw];
    bar_sem = [p1_mean_mw_sem, p1_mean_nomw_sem];
    b = bar(ax4, bar_data, 'FaceColor', 'flat');
    b.CData(1, :) = color_mw;
    b.CData(2, :) = color_nomw;
    errorbar(ax4, 1:2, bar_data, bar_sem, 'k.', 'LineWidth', 1.5, 'CapSize', 10);
    set(ax4, 'XTickLabel', {'Mind Wandering', 'On Task'});
    ylabel(ax4, 'P1 Mean Asymmetry (\muV)');
    title(ax4, 'P1 Mean Asymmetry (RH - LH)', 'FontSize', 21, 'FontWeight', 'bold');
    grid(ax4, 'off');
    set(ax4, 'FontSize', 19);
    yline(ax4, 0, 'k--', 'LineWidth', 1);
    hold(ax4, 'off');
    
    % --- Panel 5: N1 Mean Asymmetry Bar Chart ---
    ax5 = nexttile(5, [1, 1]);
    hold(ax5, 'on');
    bar_data = [n1_mean_mw, n1_mean_nomw];
    bar_sem = [n1_mean_mw_sem, n1_mean_nomw_sem];
    b = bar(ax5, bar_data, 'FaceColor', 'flat');
    b.CData(1, :) = color_mw;
    b.CData(2, :) = color_nomw;
    errorbar(ax5, 1:2, bar_data, bar_sem, 'k.', 'LineWidth', 1.5, 'CapSize', 10);
    set(ax5, 'XTickLabel', {'Mind Wandering', 'On Task'});
    ylabel(ax5, 'N1 Mean Asymmetry (\muV)');
    title(ax5, 'N1 Mean Asymmetry (RH - LH)', 'FontSize', 21, 'FontWeight', 'bold');
    grid(ax5, 'off');
    set(ax5, 'FontSize', 19);
    yline(ax5, 0, 'k--', 'LineWidth', 1);
    hold(ax5, 'off');
    
    % --- Panel 6: Combined P1 and N1 Comparison ---
    ax6 = nexttile(6, [1, 1]);
    hold(ax6, 'on');
    x_pos = [1, 2, 4, 5];
    bar_data = [p1_mean_mw, p1_mean_nomw, n1_mean_mw, n1_mean_nomw];
    bar_sem = [p1_mean_mw_sem, p1_mean_nomw_sem, n1_mean_mw_sem, n1_mean_nomw_sem];
    b = bar(ax6, x_pos, bar_data, 'FaceColor', 'flat');
    b.CData(1, :) = color_mw;
    b.CData(2, :) = color_nomw;
    b.CData(3, :) = color_mw;
    b.CData(4, :) = color_nomw;
    errorbar(ax6, x_pos, bar_data, bar_sem, 'k.', 'LineWidth', 1.5, 'CapSize', 10);
    set(ax6, 'XTick', [1.5, 4.5], 'XTickLabel', {'P1', 'N1'});
    ylabel(ax6, 'Mean Asymmetry (\muV)');
    title(ax6, 'P1 & N1 Mean Asymmetry Comparison', 'FontSize', 21, 'FontWeight', 'bold');
    grid(ax6, 'off');
    set(ax6, 'FontSize', 19);
    yline(ax6, 0, 'k--', 'LineWidth', 1);
    legend(ax6, {'MW', 'On Task'}, 'Location', 'best');
    hold(ax6, 'off');
    
    % --- Panel 7-9: Individual Channel Asymmetries ---
    % Create explicit channel pair mapping
    channel_pairs = {'TP7', 'TP8'; 'CP5', 'CP6'; 'P5', 'P6'; 'P7', 'P8'};
    ax7 = nexttile(7, [1, 1]);
    hold(ax7, 'on');
    for i = 1:size(channel_pairs, 1)
        left_chan_name = channel_pairs{i, 1};
        right_chan_name = channel_pairs{i, 2};
        [~, left_chan_idx] = ismember(left_chan_name, all_chan_names);
        [~, right_chan_idx] = ismember(right_chan_name, all_chan_names);
        if left_chan_idx > 0 && right_chan_idx > 0
            chan_asym_mw = grand_avg_mw(right_chan_idx, :) - grand_avg_mw(left_chan_idx, :);
            chan_asym_nomw = grand_avg_nomw(right_chan_idx, :) - grand_avg_nomw(left_chan_idx, :);
            plot(ax7, time_vector, chan_asym_mw, 'Color', [color_mw, 0.6], ...
                 'LineWidth', 1.5, 'DisplayName', [left_chan_name '/' right_chan_name ' (MW)']);
            plot(ax7, time_vector, chan_asym_nomw, 'Color', [color_nomw, 0.6], ...
                 'LineWidth', 1.5, 'DisplayName', [left_chan_name '/' right_chan_name ' (On Task)']);
        end
    end
    xline(ax7, 0, 'k--', 'LineWidth', 1);
    yline(ax7, 0, 'k--', 'LineWidth', 0.5);
    title(ax7, 'Individual Channel Pair Asymmetries', 'FontSize', 21, 'FontWeight', 'bold');
    xlabel(ax7, 'Time (s)');
    ylabel(ax7, 'Asymmetry (\muV)');
    grid(ax7, 'off');
    set(ax7, 'FontSize', 19);
    % Adaptive y-limits based on asymmetry data
    all_asym_data = [];
    for i = 1:size(channel_pairs, 1)
        left_chan_name = channel_pairs{i, 1};
        right_chan_name = channel_pairs{i, 2};
        [~, left_chan_idx] = ismember(left_chan_name, all_chan_names);
        [~, right_chan_idx] = ismember(right_chan_name, all_chan_names);
        if left_chan_idx > 0 && right_chan_idx > 0
            chan_asym_mw = grand_avg_mw(right_chan_idx, :) - grand_avg_mw(left_chan_idx, :);
            chan_asym_nomw = grand_avg_nomw(right_chan_idx, :) - grand_avg_nomw(left_chan_idx, :);
            all_asym_data = [all_asym_data, chan_asym_mw(:), chan_asym_nomw(:)];
        end
    end
    if ~isempty(all_asym_data)
        y_min = min(all_asym_data, [], 'omitnan');
        y_max = max(all_asym_data, [], 'omitnan');
        
        y_min = -1; y_max = 1; % Default fallback
        
        y_padding = max((y_max - y_min) * 0.1, 0.1); % Ensure at least 0.1 padding
        ylim(ax7, [y_min - y_padding, y_max + y_padding]);
    else
        ylim(ax7, [-1, 1]); % Default fallback if no data
    end
    legend(ax7, 'Location', 'best', 'FontSize', 14);
    hold(ax7, 'off');
    
    % --- Panel 8: Summary Statistics Table (text) ---
    ax8 = nexttile(8, [1, 1]);
    axis(ax8, 'off');
    stats_text = sprintf('Temporal-Parietal Asymmetry Summary\n\n');
    stats_text = [stats_text sprintf('Left Channels: %s\n', strjoin(left_temporoparietal_channels, ', '))];
    stats_text = [stats_text sprintf('Right Channels: %s\n\n', strjoin(right_temporoparietal_channels, ', '))];
    stats_text = [stats_text sprintf('P1 Mean (MW): %.3f ± %.3f μV\n', p1_mean_mw, p1_mean_mw_sem)];
    stats_text = [stats_text sprintf('P1 Mean (On Task): %.3f ± %.3f μV\n\n', p1_mean_nomw, p1_mean_nomw_sem)];
    stats_text = [stats_text sprintf('N1 Mean (MW): %.3f ± %.3f μV\n', n1_mean_mw, n1_mean_mw_sem)];
    stats_text = [stats_text sprintf('N1 Mean (On Task): %.3f ± %.3f μV\n\n', n1_mean_nomw, n1_mean_nomw_sem)];
    stats_text = [stats_text sprintf('Asymmetry = Right - Left\n')];
    stats_text = [stats_text sprintf('(Based on Broadway et al., 2015)')];
    text(ax8, 0.1, 0.5, stats_text, 'HorizontalAlignment', 'left', 'VerticalAlignment', 'middle', ...
         'FontSize', 18, 'Interpreter', 'none');
    
    % --- Panel 9: Hemisphere Averages Comparison ---
    ax9 = nexttile(9, [1, 1]);
    hold(ax9, 'on');
    fill(ax9, [time_vector, fliplr(time_vector)], ...
         [left_avg_nomw - left_sem_nomw, fliplr(left_avg_nomw + left_sem_nomw)], ...
         color_nomw, 'FaceAlpha', 0.2, 'EdgeColor', 'none');
    plot(ax9, time_vector, left_avg_nomw, 'Color', color_nomw, 'LineWidth', 2, 'DisplayName', 'Left (On Task)');
    fill(ax9, [time_vector, fliplr(time_vector)], ...
         [right_avg_nomw - right_sem_nomw, fliplr(right_avg_nomw + right_sem_nomw)], ...
         color_nomw, 'FaceAlpha', 0.2, 'EdgeColor', 'none');
    plot(ax9, time_vector, right_avg_nomw, 'Color', [color_nomw * 0.7], 'LineWidth', 2, 'LineStyle', '--', 'DisplayName', 'Right (On Task)');
    fill(ax9, [time_vector, fliplr(time_vector)], ...
         [left_avg_mw - left_sem_mw, fliplr(left_avg_mw + left_sem_mw)], ...
         color_mw, 'FaceAlpha', 0.2, 'EdgeColor', 'none');
    plot(ax9, time_vector, left_avg_mw, 'Color', color_mw, 'LineWidth', 2, 'DisplayName', 'Left (MW)');
    fill(ax9, [time_vector, fliplr(time_vector)], ...
         [right_avg_mw - right_sem_mw, fliplr(right_avg_mw + right_sem_mw)], ...
         color_mw, 'FaceAlpha', 0.2, 'EdgeColor', 'none');
    plot(ax9, time_vector, right_avg_mw, 'Color', [color_mw * 0.7], 'LineWidth', 2, 'LineStyle', '--', 'DisplayName', 'Right (MW)');
    xline(ax9, 0, 'k--', 'LineWidth', 1);
    yline(ax9, 0, 'k--', 'LineWidth', 0.5);
    title(ax9, 'Hemisphere Averages Comparison', 'FontSize', 21, 'FontWeight', 'bold');
    xlabel(ax9, 'Time (s)');
    ylabel(ax9, 'Amplitude (\muV)');
    grid(ax9, 'off');
    set(ax9, 'FontSize', 19);
    % Adaptive y-limits
    all_hemisphere_data = [left_avg_mw(:); right_avg_mw(:); left_avg_nomw(:); right_avg_nomw(:)];
    y_min = min(all_hemisphere_data, [], 'omitnan');
    y_max = max(all_hemisphere_data, [], 'omitnan');
    if ~isfinite(y_min) || ~isfinite(y_max) || (y_min == y_max)
        y_min = -1; y_max = 1; % Default fallback
    end
    y_padding = max((y_max - y_min) * 0.1, 0.1); % Ensure at least 0.1 padding
    ylim(ax9, [y_min - y_padding, y_max + y_padding]);
    legend(ax9, 'Location', 'best', 'FontSize', 16);
    hold(ax9, 'off');
    
    sgtitle('Temporal-Parietal Hemispheric Asymmetry Analysis', ...
            'FontSize', 28, 'FontWeight', 'bold');
    
    % --- 6. Save the Figure ---
    filename = fullfile(save_dir, 'Temporoparietal_Asymmetry_FRPs.png');
    saveas(fig, filename);
    fprintf('Saved: %s\n', filename);
    
    fprintf('--- Temporal-parietal asymmetry visualization complete. ---\n');
end

