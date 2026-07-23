function plot_alpha_timecourse_grouped(all_subjects_results, chanlocs, y_shrink_factor, save_dir)
% PLOT_ALPHA_TIMECOURSE_GROUPED - Grouped time course plots with individual saves
%   Groups plots by spatial region and each individual channel plots are saved to a folder
%
% @params:
% @param chanlocs: Channel locations
% @param y_shrink_factor: (optional) Factor to shrink y-limits (default 1.5)
% @param save_dir: (optional) Directory to save individual plots (default 'res/figures')

    if nargin < 3 || isempty(y_shrink_factor), y_shrink_factor = 1.5; end
    if nargin < 4 || isempty(save_dir), save_dir = 'res/figures'; end
    
    % Create save directory if it doesn't exist
    if ~isfolder(save_dir)
        mkdir(save_dir);
        fprintf('Created directory: %s\n', save_dir);
    end
    
    fprintf('Plotting GROUPED alpha power time courses\n');
    
    all_chan_labels = {chanlocs.labels};
    num_channels = numel(all_chan_labels);
    num_subjects = numel(all_subjects_results);
    time_vector = all_subjects_results(1).time;
    
    % Data Aggregation
    sample_y = all_subjects_results(1).y_mw; 
    if isempty(sample_y), error('No data in first subject'); end
    [n_ch, n_time] = size(sample_y);
    
    data_mw = nan(num_subjects, n_ch, n_time);
    data_nomw = nan(num_subjects, n_ch, n_time);
    
    for s = 1:num_subjects
        if ~isempty(all_subjects_results(s).y_mw)
            data_mw(s, :, :) = all_subjects_results(s).y_mw;
            data_nomw(s, :, :) = all_subjects_results(s).y_nomw;
        end
    end
    
    % Statistics
    p_values_raw = nan(n_ch, n_time);
    for ch = 1:n_ch
        for t = 1:n_time
            vals_mw = data_mw(:, ch, t);
            vals_nomw = data_nomw(:, ch, t);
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
    p_values_fdr = reshape(p_fdr_flat, n_ch, n_time);
    
    % Calculate means and SEMs
    mean_mw = squeeze(mean(data_mw, 1, 'omitnan'));
    sem_mw = squeeze(std(data_mw, 0, 1, 'omitnan')) ./ sqrt(num_subjects);
    mean_nomw = squeeze(mean(data_nomw, 1, 'omitnan'));
    sem_nomw = squeeze(std(data_nomw, 0, 1, 'omitnan')) ./ sqrt(num_subjects);
    
    % Calculate y-limits
    all_vals = [mean_mw(:); mean_nomw(:)];
    val_range = max(all_vals) - min(all_vals);
    val_center = (max(all_vals) + min(all_vals)) / 2;
    y_min = val_center - (val_range * y_shrink_factor / 2);
    y_max = val_center + (val_range * y_shrink_factor / 2);
    
    % Channel Groups
    channel_groups = define_channel_groups(all_chan_labels);
    
    % Grouped Plots
    plot_grouped_timecourse('Alpha Time Course (Grouped) - FDR Corrected', ...
                           time_vector, mean_mw, mean_nomw, sem_mw, sem_nomw, ...
                           p_values_fdr, all_chan_labels, channel_groups, ...
                           y_min, y_max);
    
    % Save Individual Channel Plots
    fprintf('Saving individual channel plots to %s...\n', save_dir);
    save_individual_timecourse(time_vector, mean_mw, mean_nomw, sem_mw, sem_nomw, ...
                              p_values_fdr, all_chan_labels, y_min, y_max, save_dir);
    
    fprintf('Done!\n');
end

function groups = define_channel_groups(chan_labels)
    groups = {
        'Frontal', {'Fp1', 'Fpz', 'Fp2', 'AF7', 'AF3', 'AFz', 'AF4', 'AF8', ...
                    'F1', 'F2', 'F3', 'F4', 'F5', 'F6', 'F7', 'F8', 'Fz'};
        'Fronto-Central', {'FC1', 'FC2', 'FC3', 'FC4', 'FC5', 'FC6', 'FCz', 'FT7', 'FT8'};
        'Central', {'C1', 'C2', 'C3', 'C4', 'C5', 'C6', 'Cz'};
        'Temporal', {'T7', 'T8', 'TP7', 'TP8'};
        'Parietal', {'CP5', 'CP6', 'P1', 'P2', 'P3', 'P4', 'P5', 'P6', 'P7', 'P8', 'Pz'};
        'Parieto-Occipital', {'PO3', 'PO4', 'PO7', 'PO8', 'POz'};
        'Occipital', {'O1', 'Oz', 'O2', 'Iz'};
    };
    
    filtered_groups = {};
    for g = 1:length(groups)
        group_name = groups{g, 1};
        group_chans = groups{g, 2};
        existing_chans = {};
        for c = 1:length(group_chans)
            if any(strcmpi(chan_labels, group_chans{c}))
                existing_chans{end+1} = group_chans{c};
            end
        end
        if ~isempty(existing_chans)
            filtered_groups{end+1, 1} = group_name;
            filtered_groups{end, 2} = existing_chans;
        end
    end
    groups = filtered_groups;
end

function plot_grouped_timecourse(fig_name, time_vec, mean_mw, mean_nomw, sem_mw, sem_nomw, ...
                                 p_fdr, all_labels, groups, y_min, y_max)
    num_groups = size(groups, 1);
    cols = ceil(sqrt(num_groups));
    rows = ceil(num_groups / cols);
    
    figure('Name', fig_name, 'Color', 'w', 'Position', [50, 50, 1600, 1000]);
    c_mw = [0 0 0]; c_nomw = [0.2 0.4 0.9];
    
    for g = 1:num_groups
        subplot(rows, cols, g); hold on;
        group_name = groups{g, 1};
        group_chans = groups{g, 2};
        
        % Find channel indices
        chan_indices = [];
        for c = 1:length(group_chans)
            idx = find(strcmpi(all_labels, group_chans{c}));
            if ~isempty(idx), chan_indices(end+1) = idx; end
        end
        
        if isempty(chan_indices), continue; end
        
        % Plot each channel in group
        for i = 1:length(chan_indices)
            ch_idx = chan_indices(i);
            chan_name = group_chans{i};
            
            % Plot with transparency for overlapping lines
            alpha_val = 0.7 / length(chan_indices);
            plot_shaded_error(time_vec, mean_nomw(ch_idx,:), sem_nomw(ch_idx,:), c_nomw, alpha_val);
            plot_shaded_error(time_vec, mean_mw(ch_idx,:), sem_mw(ch_idx,:), c_mw, alpha_val);
            plot(time_vec, mean_nomw(ch_idx,:), 'Color', c_nomw, 'LineWidth', 1.2, ...
                 'DisplayName', [chan_name ' On-Task']);
            plot(time_vec, mean_mw(ch_idx,:), 'Color', c_mw, 'LineWidth', 1.2, ...
                 'DisplayName', [chan_name ' MW']);
            
            % Significance markers
            sig_idx = p_fdr(ch_idx, :) < 0.05;
            if any(sig_idx)
                plot(time_vec(sig_idx), repmat(y_max-0.3, 1, sum(sig_idx)), ...
                     '.', 'Color', 'r', 'MarkerSize', 4);
            end
        end
        
        xline(0, 'k:', 'LineWidth', 1);
        title(group_name, 'FontSize', 11, 'FontWeight', 'bold');
        ylim([y_min y_max]); xlim([time_vec(1) time_vec(end)]);
        ylabel('dB'); xlabel('Time (s)');
        box on;
    end
    
    % Legend
    h = axes('Position', [0 0 1 1], 'Visible', 'off');
    L1 = plot(nan, nan, 'Color', c_mw, 'LineWidth', 2);
    L2 = plot(nan, nan, 'Color', c_nomw, 'LineWidth', 2);
    L3 = plot(nan, nan, '.', 'Color', 'r', 'MarkerSize', 15);
    legend([L1, L2, L3], {'Mind Wandering', 'On Task', 'p < 0.05 (FDR)'}, ...
           'Location', 'northoutside', 'Orientation', 'horizontal', 'FontSize', 12);
    
    sgtitle(fig_name, 'FontSize', 14, 'FontWeight', 'bold');
end

function save_individual_timecourse(time_vec, mean_mw, mean_nomw, sem_mw, sem_nomw, ...
                                   p_fdr, all_labels, y_min, y_max, save_dir)
    c_mw = [0 0 0]; c_nomw = [0.2 0.4 0.9];
    
    for ch = 1:length(all_labels)
        fig = figure('Visible', 'off', 'Color', 'w', 'Position', [100, 100, 600, 500]);
        hold on;
        
        plot_shaded_error(time_vec, mean_nomw(ch,:), sem_nomw(ch,:), c_nomw);
        plot_shaded_error(time_vec, mean_mw(ch,:), sem_mw(ch,:), c_mw);
        plot(time_vec, mean_nomw(ch,:), 'Color', c_nomw, 'LineWidth', 2);
        plot(time_vec, mean_mw(ch,:), 'Color', c_mw, 'LineWidth', 2);
        
        % Significance
        sig_idx = p_fdr(ch, :) < 0.05;
        if any(sig_idx)
            plot(time_vec(sig_idx), repmat(y_max-0.3, 1, sum(sig_idx)), ...
                 '.', 'Color', 'r', 'MarkerSize', 6);
        end
        
        xline(0, 'k:', 'LineWidth', 1);
        title(sprintf('%s - Alpha Power Time Course', all_labels{ch}), ...
              'FontSize', 12, 'FontWeight', 'bold');
        ylabel('dB'); xlabel('Time (s)');
        ylim([y_min y_max]); xlim([time_vec(1) time_vec(end)]);
        box on;
        
        legend({'On Task', 'Mind Wandering', 'p < 0.05 (FDR)'}, ...
               'Location', 'best', 'FontSize', 10);
        
        filename = fullfile(save_dir, sprintf('AlphaTimecourse_%s.png', all_labels{ch}));
        saveas(fig, filename);
        close(fig);
    end
end

function plot_shaded_error(x, y, err, color, alpha_val)
    if nargin < 5, alpha_val = 0.2; end
    valid = ~isnan(y) & ~isnan(err);
    x = x(valid); y = y(valid); err = err(valid);
    if isempty(x), return; end
    upper = y + err; lower = y - err;
    fill([x, fliplr(x)], [upper, fliplr(lower)], color, 'FaceAlpha', alpha_val, 'EdgeColor', 'none');
end

