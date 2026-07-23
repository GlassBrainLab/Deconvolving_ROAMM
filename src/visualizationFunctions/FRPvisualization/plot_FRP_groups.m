function plot_FRP_groups(all_subjects_results, chanlocs)
% PLOT_FRP_GROUPS_COMPARISON - Visualizes FRPs by spatial channel groupings,
% saves individual group plots as PNGs, and creates a scalp layout summary.
% Always plots both Mind Wandering and On-Task conditions.
%
% Usage:
%   % Plot a comparison of both conditions and save PNGs
%   plot_FRP_groups(all_subjects_results, EEG.chanlocs);
%
% Inputs:
%   all_subjects_results - Struct array with results for each subject.
%   chanlocs             - EEGLAB channel location structure.

    % --- 0. Configuration Variables (Easy to Modify) ---
    % Note: Time series plots use adaptive y-limits based on data
    
    % --- 0. Input Handling & Setup ---
    
    % Create a directory to save the output PNG files
    save_dir = 'FRP_Group_Plots';
    if ~isfolder(save_dir)
        mkdir(save_dir);
        fprintf('Created directory for saving plots: ./%s/\n', save_dir);
    end

    % --- 1. Define Channel Groupings (Expanded) ---
    channel_groups = {
        'Frontal Polar', {'Fp1', 'Fpz', 'Fp2'};
        'Frontal', {'AF7', 'AF3', 'AFz', 'AF4', 'AF8', 'F1', 'F2', 'F3', 'F4', 'F5', 'F6', 'Fz'};
        'Left Fronto-Temporal', {'F7', 'FT7'};
        'Right Fronto-Temporal', {'F8', 'FT8'};
        'Fronto-Central', {'FC1', 'FC2', 'FC3', 'FC4', 'FC5', 'FC6', 'FCz'};
        'Central', {'C1', 'C2', 'C3', 'C4', 'C5', 'C6', 'Cz'};
        'Left Temporal', {'T7'};
        'Right Temporal', {'T8'};
        'Left Parieto-Temporal', {'TP7', 'CP5', 'P5', 'P7'};
        'Right Parieto-Temporal', {'TP8', 'CP6', 'P6', 'P8'};
        'Parietal', {'P1', 'P2', 'P3', 'P4', 'Pz'};
        'Parieto-Occipital', {'PO3', 'PO4', 'PO7', 'PO8', 'POz'};
        'Occipital', {'O1', 'Oz', 'O2', 'Iz'};
    };
    
    % --- 2. Data Preparation ---
    fprintf('Preparing data...\n');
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
    color_mw = [0.8500, 0.3250, 0.0980]; % Red
    color_nomw = [0, 0.4470, 0.7410];   % Blue

    % --- 3. Generate, Format, and Save a Figure for Each Channel Group ---
    fprintf('Plotting and saving individual figures for each channel group...\n');
    for i = 1:size(channel_groups, 1)
        group_name = channel_groups{i, 1};
        group_chans = channel_groups{i, 2};
        
        [is_present, chan_indices] = ismember(group_chans, all_chan_names);
        chan_indices = chan_indices(is_present);
        if isempty(chan_indices), continue; end
        
        fig_individual = figure('Name', [group_name ' FRPs'], 'Color', 'w', 'Position', [100, 100, 900, 700], 'Visible', 'off');
        ax = axes;
        hold(ax, 'on');
        
        group_mean_nomw = mean(grand_avg_nomw(chan_indices, :), 1);
        group_sem_nomw = mean(sem_nomw(chan_indices, :), 1);
        
        fill(ax, [time_vector, fliplr(time_vector)], [group_mean_nomw - group_sem_nomw, fliplr(group_mean_nomw + group_sem_nomw)], color_nomw, 'FaceAlpha', 0.2, 'EdgeColor', 'none');
        h_nomw = plot(ax, time_vector, group_mean_nomw, 'Color', color_nomw, 'LineWidth', 2.5, 'DisplayName', 'On Task');
        
        group_mean_mw = mean(grand_avg_mw(chan_indices, :), 1);
        group_sem_mw = mean(sem_mw(chan_indices, :), 1);
        fill(ax, [time_vector, fliplr(time_vector)], [group_mean_mw - group_sem_mw, fliplr(group_mean_mw + group_sem_mw)], color_mw, 'FaceAlpha', 0.2, 'EdgeColor', 'none');
        h_mw = plot(ax, time_vector, group_mean_mw, 'Color', color_mw, 'LineWidth', 2.5, 'DisplayName', 'Mind Wandering');
        legend_handles = [h_mw, h_nomw];
        
        % *** MODIFICATIONS START HERE ***
        grid(ax, 'off'); % Turn off the grid
        set(ax, 'FontSize', 25); % Increase font size
        % *** MODIFICATIONS END ***
        
        % Add reference lines
        xline(ax, 0, 'k--', 'LineWidth', 1, 'HandleVisibility', 'off');
        yline(ax, 0, 'k--', 'LineWidth', 0.5, 'HandleVisibility', 'off');
        
        title(sprintf('%s Group (n=%d channels)', group_name, numel(chan_indices)), ...
              'FontSize', 28, 'FontWeight', 'bold');
        xlabel('Time (s)', 'FontSize', 25);
        ylabel('Amplitude (\muV)', 'FontSize', 25);
        % Adaptive y-limits based on data
        y_data_range = [min([group_mean_mw(:); group_mean_nomw(:)]), max([group_mean_mw(:); group_mean_nomw(:)])];
        y_padding = (y_data_range(2) - y_data_range(1)) * 0.1;
        ylim(ax, [y_data_range(1) - y_padding, y_data_range(2) + y_padding]);
        legend(legend_handles, 'Location', 'best', 'FontSize', 21);
        hold off;
        
        % *** MODIFICATION: Save the figure as a PNG ***
        filename = fullfile(save_dir, [group_name '_FRPs.png']);
        saveas(fig_individual, filename);
        fprintf('Saved: %s\n', filename);
        close(fig_individual); % Close the figure after saving
    end

    % --- 4. Generate the Scalp Layout Summary Figure ---
    fprintf('Plotting scalp layout summary figure...\n');
    figure('Name', 'FRP Group Averages Scalp Layout', 'Color', 'w', 'Position', [50, 50, 1200, 900]);

    for i = 1:size(channel_groups, 1)
        group_name = channel_groups{i, 1};
        [is_present, chan_indices] = ismember(channel_groups{i, 2}, all_chan_names);
        chan_indices = chan_indices(is_present);
        if isempty(chan_indices), continue; end
        
        group_avg_frp_nomw = mean(grand_avg_nomw(chan_indices, :), 1);
        
        switch group_name
            case 'Frontal Polar', ax = subplot('Position', [0.425 0.85 0.15 0.1]);
            case 'Frontal', ax = subplot('Position', [0.425 0.70 0.15 0.1]);
            case 'Left Fronto-Temporal', ax = subplot('Position', [0.05 0.55 0.15 0.1]);
            case 'Fronto-Central', ax = subplot('Position', [0.425 0.55 0.15 0.1]);
            case 'Right Fronto-Temporal', ax = subplot('Position', [0.8 0.55 0.15 0.1]);
            case 'Left Temporal', ax = subplot('Position', [0.05 0.40 0.15 0.1]);
            case 'Central', ax = subplot('Position', [0.425 0.40 0.15 0.1]);
            case 'Right Temporal', ax = subplot('Position', [0.8 0.40 0.15 0.1]);
            case 'Left Parieto-Temporal', ax = subplot('Position', [0.2 0.25 0.15 0.1]);
            case 'Parietal', ax = subplot('Position', [0.425 0.25 0.15 0.1]);
            case 'Right Parieto-Temporal', ax = subplot('Position', [0.65 0.25 0.15 0.1]);
            case 'Parieto-Occipital', ax = subplot('Position', [0.425 0.1 0.15 0.1]);
            otherwise, continue;
        end
        
        hold(ax, 'on');
        h_nomw_layout = plot(ax, time_vector, group_avg_frp_nomw, 'Color', color_nomw, 'LineWidth', 2);
        
        group_avg_frp_mw = mean(grand_avg_mw(chan_indices, :), 1);
        h_mw_layout = plot(ax, time_vector, group_avg_frp_mw, 'Color', color_mw, 'LineWidth', 2);
        
        grid(ax, 'off');
        % Adaptive y-limits based on data
        y_data_range = [min([group_avg_frp_mw(:); group_avg_frp_nomw(:)]), max([group_avg_frp_mw(:); group_avg_frp_nomw(:)])];
        y_padding = (y_data_range(2) - y_data_range(1)) * 0.1;
        ylim(ax, [y_data_range(1) - y_padding, y_data_range(2) + y_padding]);
        xline(ax, 0, 'k--', 'LineWidth', 1, 'HandleVisibility', 'off');
        yline(ax, 0, 'k--', 'LineWidth', 0.5, 'HandleVisibility', 'off');
        title(ax, group_name, 'FontSize', 19, 'FontWeight', 'bold');
        set(ax, 'FontSize', 18);
        hold(ax, 'off');
    end
    
    legend([h_mw_layout, h_nomw_layout], {'Mind Wandering', 'On Task'}, ...
           'Position', [0.05, 0.9, 0.1, 0.05], 'Box', 'off', 'FontSize', 19);
    
    sgtitle('Group Average FRP Comparison', 'FontSize', 32, 'FontWeight', 'bold');
    
    fprintf('--- Visualization complete. ---\n');
end
