function plot_hemispheric_asymmetry(all_subjects_results, chanlocs)
% PLOT_HEMISPHERIC_ASYMMETRY - Visualizes hemispheric asymmetry (Right - Left)
% in FRPs for lateral-posterior sites, based on Broadway et al. (2015).
% Always plots both Mind Wandering and On-Task conditions.
%
% Usage:
%   % Plot hemispheric asymmetry for both MW and On-Task conditions
%   plot_hemispheric_asymmetry(all_subjects_results, EEG.chanlocs);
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
    
    % --- 0. Input Handling & Setup ---
    
    % Create a directory to save the output PNG files
    save_dir = 'FRP_Group_Plots';
    if ~isfolder(save_dir)
        mkdir(save_dir);
        fprintf('Created directory for saving plots: ./%s/\n', save_dir);
    end

    % --- 1. Define Lateral-Posterior Channel Groups ---
    % Based on Broadway et al. (2015), focusing on lateral-posterior sites
    left_hemisphere_channels = {'P5', 'P7', 'PO7', 'O1', 'TP7', 'CP5'};
    right_hemisphere_channels = {'P6', 'P8', 'PO8', 'O2', 'TP8', 'CP6'};
    
    % --- 2. Data Preparation ---
    fprintf('Preparing data for hemispheric asymmetry analysis...\n');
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
    [~, left_indices] = ismember(left_hemisphere_channels, all_chan_names);
    left_indices = left_indices(left_indices > 0);
    [~, right_indices] = ismember(right_hemisphere_channels, all_chan_names);
    right_indices = right_indices(right_indices > 0);
    
    if isempty(left_indices) || isempty(right_indices)
        error('Could not find sufficient lateral-posterior channels. Found %d left and %d right channels.', ...
              numel(left_indices), numel(right_indices));
    end
    
    fprintf('Found %d left hemisphere and %d right hemisphere lateral-posterior channels.\n', ...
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
    
    % Calculate SEM for asymmetry (propagation of error)
    asymmetry_sem_mw = sqrt(right_sem_mw.^2 + left_sem_mw.^2);
    asymmetry_sem_nomw = sqrt(right_sem_nomw.^2 + left_sem_nomw.^2);
    
    % --- 4. Create Figure with Multiple Panels ---
    color_mw = [0.8500, 0.3250, 0.0980]; % Red/Orange
    color_nomw = [0, 0.4470, 0.7410];   % Blue
    color_left = [0.4940, 0.1840, 0.5560]; % Purple
    color_right = [0.9290, 0.6940, 0.1250]; % Yellow/Gold
    
    fig = figure('Name', 'Hemispheric Asymmetry Analysis', 'Color', 'w', ...
                 'Position', [100, 100, 1400, 900]);
    tiledlayout(2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
    
    % --- Panel 1: Left Hemisphere Comparison ---
    ax1 = nexttile;
    hold(ax1, 'on');
    fill(ax1, [time_vector, fliplr(time_vector)], ...
         [left_avg_nomw - left_sem_nomw, fliplr(left_avg_nomw + left_sem_nomw)], ...
         color_nomw, 'FaceAlpha', 0.2, 'EdgeColor', 'none');
    h_left_nomw = plot(ax1, time_vector, left_avg_nomw, 'Color', color_nomw, ...
                       'LineWidth', 2.5, 'DisplayName', 'On Task');
    
    fill(ax1, [time_vector, fliplr(time_vector)], ...
         [left_avg_mw - left_sem_mw, fliplr(left_avg_mw + left_sem_mw)], ...
         color_mw, 'FaceAlpha', 0.2, 'EdgeColor', 'none');
    h_left_mw = plot(ax1, time_vector, left_avg_mw, 'Color', color_mw, ...
                     'LineWidth', 2.5, 'DisplayName', 'Mind Wandering');
    
    xline(ax1, 0, 'k--', 'LineWidth', 1);
    yline(ax1, 0, 'k--', 'LineWidth', 0.5);
    title(ax1, 'Left Hemisphere (Lateral-Posterior)', 'FontSize', 25, 'FontWeight', 'bold');
    xlabel(ax1, 'Time (s)');
    ylabel(ax1, 'Amplitude (\muV)');
    grid(ax1, 'off');
    set(ax1, 'FontSize', 21);
    % Adaptive y-limits based on data
    y_data_range = [min([left_avg_mw(:); left_avg_nomw(:)]), max([left_avg_mw(:); left_avg_nomw(:)])];
    y_padding = (y_data_range(2) - y_data_range(1)) * 0.1;
    ylim(ax1, [y_data_range(1) - y_padding, y_data_range(2) + y_padding]);
    legend(ax1, [h_left_mw, h_left_nomw], 'Location', 'northwest');
    hold(ax1, 'off');
    
    % --- Panel 2: Right Hemisphere Comparison ---
    ax2 = nexttile;
    hold(ax2, 'on');
    fill(ax2, [time_vector, fliplr(time_vector)], ...
         [right_avg_nomw - right_sem_nomw, fliplr(right_avg_nomw + right_sem_nomw)], ...
         color_nomw, 'FaceAlpha', 0.2, 'EdgeColor', 'none');
    h_right_nomw = plot(ax2, time_vector, right_avg_nomw, 'Color', color_nomw, ...
                        'LineWidth', 2.5, 'DisplayName', 'On Task');
    
    fill(ax2, [time_vector, fliplr(time_vector)], ...
         [right_avg_mw - right_sem_mw, fliplr(right_avg_mw + right_sem_mw)], ...
         color_mw, 'FaceAlpha', 0.2, 'EdgeColor', 'none');
    h_right_mw = plot(ax2, time_vector, right_avg_mw, 'Color', color_mw, ...
                      'LineWidth', 2.5, 'DisplayName', 'Mind Wandering');
    
    xline(ax2, 0, 'k--', 'LineWidth', 1);
    yline(ax2, 0, 'k--', 'LineWidth', 0.5);
    title(ax2, 'Right Hemisphere (Lateral-Posterior)', 'FontSize', 25, 'FontWeight', 'bold');
    xlabel(ax2, 'Time (s)');
    ylabel(ax2, 'Amplitude (\muV)');
    grid(ax2, 'off');
    set(ax2, 'FontSize', 21);
    % Adaptive y-limits based on data
    y_data_range = [min([right_avg_mw(:); right_avg_nomw(:)]), max([right_avg_mw(:); right_avg_nomw(:)])];
    y_padding = (y_data_range(2) - y_data_range(1)) * 0.1;
    ylim(ax2, [y_data_range(1) - y_padding, y_data_range(2) + y_padding]);
    legend(ax2, [h_right_mw, h_right_nomw], 'Location', 'northwest');
    hold(ax2, 'off');
    
    % --- Panel 3: Asymmetry (Right - Left) ---
    ax3 = nexttile;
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
    
    xline(ax3, 0, 'k--', 'LineWidth', 1);
    yline(ax3, 0, 'k--', 'LineWidth', 1.5);
    title(ax3, 'Hemispheric Asymmetry (Right - Left)', 'FontSize', 25, 'FontWeight', 'bold');
    xlabel(ax3, 'Time (s)');
    ylabel(ax3, 'Asymmetry (\muV)');
    grid(ax3, 'off');
    set(ax3, 'FontSize', 21);
    % Adaptive y-limits based on data
    y_data_range = [min([asymmetry_mw(:); asymmetry_nomw(:)]), max([asymmetry_mw(:); asymmetry_nomw(:)])];
    y_padding = (y_data_range(2) - y_data_range(1)) * 0.1;
    ylim(ax3, [y_data_range(1) - y_padding, y_data_range(2) + y_padding]);
    legend(ax3, [h_asym_mw, h_asym_nomw], 'Location', 'northwest');
    hold(ax3, 'off');
    
    % --- Panel 4: Direct Comparison of Asymmetries ---
    ax4 = nexttile;
    hold(ax4, 'on');
    fill(ax4, [time_vector, fliplr(time_vector)], ...
         [asymmetry_nomw - asymmetry_sem_nomw, fliplr(asymmetry_nomw + asymmetry_sem_nomw)], ...
         color_nomw, 'FaceAlpha', 0.2, 'EdgeColor', 'none');
    fill(ax4, [time_vector, fliplr(time_vector)], ...
         [asymmetry_mw - asymmetry_sem_mw, fliplr(asymmetry_mw + asymmetry_sem_mw)], ...
         color_mw, 'FaceAlpha', 0.2, 'EdgeColor', 'none');
    h_comp_mw = plot(ax4, time_vector, asymmetry_mw, 'Color', color_mw, ...
                     'LineWidth', 2.5, 'DisplayName', 'Mind Wandering');
    h_comp_nomw = plot(ax4, time_vector, asymmetry_nomw, 'Color', color_nomw, ...
                       'LineWidth', 2.5, 'DisplayName', 'On Task');
    
    xline(ax4, 0, 'k--', 'LineWidth', 1);
    yline(ax4, 0, 'k--', 'LineWidth', 1.5);
    title(ax4, 'Asymmetry Comparison (MW vs On-Task)', 'FontSize', 25, 'FontWeight', 'bold');
    xlabel(ax4, 'Time (s)');
    ylabel(ax4, 'Asymmetry (\muV)');
    grid(ax4, 'off');
    set(ax4, 'FontSize', 21);
    % Adaptive y-limits based on data
    y_data_range = [min([asymmetry_mw(:); asymmetry_nomw(:)]), max([asymmetry_mw(:); asymmetry_nomw(:)])];
    y_padding = (y_data_range(2) - y_data_range(1)) * 0.1;
    ylim(ax4, [y_data_range(1) - y_padding, y_data_range(2) + y_padding]);
    legend(ax4, [h_comp_mw, h_comp_nomw], 'Location', 'northwest');
    hold(ax4, 'off');
    
    sgtitle('Hemispheric Asymmetry in FRPs (Lateral-Posterior Sites)', ...
            'FontSize', 28, 'FontWeight', 'bold');
    
    % --- 5. Save the Figure ---
    filename = fullfile(save_dir, 'Hemispheric_Asymmetry_FRPs.png');
    saveas(fig, filename);
    fprintf('Saved: %s\n', filename);
    
    fprintf('--- Hemispheric asymmetry visualization complete. ---\n');
end

