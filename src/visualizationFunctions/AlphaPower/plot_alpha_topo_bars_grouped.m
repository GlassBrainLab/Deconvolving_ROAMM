function plot_alpha_topo_bars_grouped(all_subjects_results, chanlocs, y_shrink_factor, save_dir)
% PLOT_ALPHA_TOPO_BARS_GROUPED - Grouped bar plots with individual channel saves
%
% Creates:
%   1. Grouped plots by spatial region (reduces number of subplots)
%   2. Individual channel plots saved to res/figures folder
%
% INPUTS:
%   all_subjects_results: Results structure
%   chanlocs: Channel locations
%   y_shrink_factor: (optional) Factor to shrink y-limits (default 1.5)
%   save_dir: (optional) Directory to save individual plots (default 'res/figures')

    if nargin < 3 || isempty(y_shrink_factor), y_shrink_factor = 1.5; end
    if nargin < 4 || isempty(save_dir), save_dir = 'res/figures'; end
    
    % Create save directory if it doesn't exist
    if ~isfolder(save_dir)
        mkdir(save_dir);
        fprintf('Created directory: %s\n', save_dir);
    end
    
    fprintf('--- Alpha Power Bars (Grouped) ---\n');
    
    all_chan_labels = {chanlocs.labels};
    num_channels = numel(all_chan_labels);
    num_subjects = numel(all_subjects_results);
    
    time_vector = all_subjects_results(1).time;
    
    % Define Indices
    pre_idx = time_vector < 0; 
    post_idx = time_vector >= 0 & time_vector <= 0.8;
    
    % Storage
    avg_mw_pre = nan(num_subjects, num_channels);
    avg_nomw_pre = nan(num_subjects, num_channels);
    avg_mw_post = nan(num_subjects, num_channels);
    avg_nomw_post = nan(num_subjects, num_channels);
    
    for s = 1:num_subjects
        if isempty(all_subjects_results(s).y_mw), continue; end
        avg_mw_pre(s, :) = mean(all_subjects_results(s).y_mw(:, pre_idx), 2, 'omitnan');
        avg_nomw_pre(s, :) = mean(all_subjects_results(s).y_nomw(:, pre_idx), 2, 'omitnan');
        avg_mw_post(s, :) = mean(all_subjects_results(s).y_mw(:, post_idx), 2, 'omitnan');
        avg_nomw_post(s, :) = mean(all_subjects_results(s).y_nomw(:, post_idx), 2, 'omitnan');
    end
    
    % Statistics
    stats_pre = run_simple_stats(avg_mw_pre, avg_nomw_pre, num_channels);
    stats_post = run_simple_stats(avg_mw_post, avg_nomw_post, num_channels);
    
    % Calculate y-limits
    all_vals = [stats_pre.means(:); stats_post.means(:)];
    val_range = max(all_vals) - min(all_vals);
    val_center = (max(all_vals) + min(all_vals)) / 2;
    y_min = val_center - (val_range * y_shrink_factor / 2);
    y_max = val_center + (val_range * y_shrink_factor / 2);
    ylims = [y_min, y_max];
    
    % Define Channel Groups (based on spatial proximity)
    channel_groups = define_channel_groups(all_chan_labels);
    
    % --- Create Grouped Plots ---
    plot_grouped_bars('Alpha Power: Pre-Fixation (Grouped)', stats_pre, all_chan_labels, ...
                      channel_groups, ylims);
    plot_grouped_bars('Alpha Power: Post-Fixation (Grouped)', stats_post, all_chan_labels, ...
                      channel_groups, ylims);
    
    % --- Save Individual Channel Plots ---
    fprintf('Saving individual channel plots to %s...\n', save_dir);
    save_individual_bars(stats_pre, stats_post, all_chan_labels, ylims, save_dir);
    
    fprintf('Done!\n');
end

function groups = define_channel_groups(chan_labels)
% Define channel groups based on spatial location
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
    
    % Filter groups to only include channels that exist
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

function plot_grouped_bars(fig_name, stats, all_labels, groups, ylims)
    num_groups = size(groups, 1);
    cols = ceil(sqrt(num_groups));
    rows = ceil(num_groups / cols);
    
    figure('Name', fig_name, 'Color', 'w', 'Position', [50, 50, 1400, 900]);
    c_mw = [0 0 0]; c_nomw = [0.6 0.6 0.6];
    
    for g = 1:num_groups
        subplot(rows, cols, g); hold on;
        group_name = groups{g, 1};
        group_chans = groups{g, 2};
        
        % Find indices of channels in this group
        chan_indices = [];
        for c = 1:length(group_chans)
            idx = find(strcmpi(all_labels, group_chans{c}));
            if ~isempty(idx)
                chan_indices(end+1) = idx;
            end
        end
        
        if isempty(chan_indices), continue; end
        
        % Plot bars for each channel in group
        x_pos = 1:2:(length(chan_indices)*2);
        for i = 1:length(chan_indices)
            ch_idx = chan_indices(i);
            x = x_pos(i);
            
            if ~isnan(stats.mean_mw(ch_idx))
                bar(x, stats.mean_mw(ch_idx), 'FaceColor', c_mw, 'EdgeColor', 'none', 'BarWidth', 0.6);
                bar(x+1, stats.mean_nomw(ch_idx), 'FaceColor', c_nomw, 'EdgeColor', 'none', 'BarWidth', 0.6);
                errorbar(x, stats.mean_mw(ch_idx), stats.sem_mw(ch_idx), 'k', 'LineWidth', 1);
                errorbar(x+1, stats.mean_nomw(ch_idx), stats.sem_nomw(ch_idx), 'k', 'LineWidth', 1);
                
                % Significance
                p = stats.p_fdr(ch_idx);
                if p < 0.05
                    sig_txt = '*'; if p < 0.01, sig_txt = '**'; end; if p < 0.001, sig_txt = '***'; end
                    y_s = max([stats.mean_mw(ch_idx), stats.mean_nomw(ch_idx)]) + 0.3;
                    text(x+0.5, y_s, sig_txt, 'HorizontalAlignment', 'center', 'FontWeight', 'bold', 'FontSize', 10);
                end
            end
        end
        
        set(gca, 'XTick', x_pos+0.5, 'XTickLabel', group_chans(1:length(chan_indices)), ...
            'XTickLabelRotation', 45, 'YLim', ylims);
        title(group_name, 'FontSize', 11, 'FontWeight', 'bold');
        ylabel('dB');
        box on;
    end
    
    % Legend - use patch for reliable legend entries (bar on invisible axes can fail)
    h = axes('Position', [0 0 1 1], 'Visible', 'off');
    L1 = patch(h, [0 0 1 1], [0 1 1 0], c_mw, 'EdgeColor', 'none', 'Visible', 'off');
    L2 = patch(h, [0 0 1 1], [0 1 1 0], c_nomw, 'EdgeColor', 'none', 'Visible', 'off');
    legend([L1, L2], {'Mind Wandering', 'On Task'}, 'Location', 'northoutside', ...
           'Orientation', 'horizontal', 'FontSize', 12);
    
    sgtitle(fig_name, 'FontSize', 14, 'FontWeight', 'bold');
end

function save_individual_bars(stats_pre, stats_post, all_labels, ylims, save_dir)
    c_mw = [0 0 0]; c_nomw = [0.6 0.6 0.6];
    
    for ch = 1:length(all_labels)
        % Pre-Fixation
        fig = figure('Visible', 'off', 'Color', 'w', 'Position', [100, 100, 400, 500]);
        hold on;
        
        if ~isnan(stats_pre.mean_mw(ch))
            bar(1, stats_pre.mean_mw(ch), 'FaceColor', c_mw, 'EdgeColor', 'none', 'BarWidth', 0.6);
            bar(2, stats_pre.mean_nomw(ch), 'FaceColor', c_nomw, 'EdgeColor', 'none', 'BarWidth', 0.6);
            errorbar(1, stats_pre.mean_mw(ch), stats_pre.sem_mw(ch), 'k', 'LineWidth', 1.5);
            errorbar(2, stats_pre.mean_nomw(ch), stats_pre.sem_nomw(ch), 'k', 'LineWidth', 1.5);
            
            p = stats_pre.p_fdr(ch);
            if p < 0.05
                sig_txt = '*'; if p < 0.01, sig_txt = '**'; end; if p < 0.001, sig_txt = '***'; end
                y_s = max([stats_pre.mean_mw(ch), stats_pre.mean_nomw(ch)]) + 0.5;
                text(1.5, y_s, sig_txt, 'HorizontalAlignment', 'center', 'FontWeight', 'bold');
            end
        end
        
        set(gca, 'XTick', [], 'YLim', ylims);
        title(sprintf('%s - Pre-Fixation', all_labels{ch}), 'FontSize', 12, 'FontWeight', 'bold');
        ylabel('dB');
        box on;
        
        filename = fullfile(save_dir, sprintf('AlphaBars_Pre_%s.png', all_labels{ch}));
        saveas(fig, filename);
        close(fig);
        
        % Post-Fixation
        fig = figure('Visible', 'off', 'Color', 'w', 'Position', [100, 100, 400, 500]);
        hold on;
        
        if ~isnan(stats_post.mean_mw(ch))
            bar(1, stats_post.mean_mw(ch), 'FaceColor', c_mw, 'EdgeColor', 'none', 'BarWidth', 0.6);
            bar(2, stats_post.mean_nomw(ch), 'FaceColor', c_nomw, 'EdgeColor', 'none', 'BarWidth', 0.6);
            errorbar(1, stats_post.mean_mw(ch), stats_post.sem_mw(ch), 'k', 'LineWidth', 1.5);
            errorbar(2, stats_post.mean_nomw(ch), stats_post.sem_nomw(ch), 'k', 'LineWidth', 1.5);
            
            p = stats_post.p_fdr(ch);
            if p < 0.05
                sig_txt = '*'; if p < 0.01, sig_txt = '**'; end; if p < 0.001, sig_txt = '***'; end
                y_s = max([stats_post.mean_mw(ch), stats_post.mean_nomw(ch)]) + 0.5;
                text(1.5, y_s, sig_txt, 'HorizontalAlignment', 'center', 'FontWeight', 'bold');
            end
        end
        
        set(gca, 'XTick', [], 'YLim', ylims);
        title(sprintf('%s - Post-Fixation', all_labels{ch}), 'FontSize', 12, 'FontWeight', 'bold');
        ylabel('dB');
        box on;
        
        filename = fullfile(save_dir, sprintf('AlphaBars_Post_%s.png', all_labels{ch}));
        saveas(fig, filename);
        close(fig);
    end
end

function stats = run_simple_stats(mw_data, nomw_data, n_ch)
    stats.p_vals = nan(1, n_ch);
    stats.mean_mw = nan(1, n_ch);
    stats.mean_nomw = nan(1, n_ch);
    stats.sem_mw = nan(1, n_ch);
    stats.sem_nomw = nan(1, n_ch);
    
    for i = 1:n_ch
        mw = mw_data(:, i); nomw = nomw_data(:, i);
        valid = ~isnan(mw) & ~isnan(nomw);
        if sum(valid) > 2
            [~, stats.p_vals(i)] = ttest(mw(valid), nomw(valid));
            stats.mean_mw(i) = mean(mw(valid));
            stats.mean_nomw(i) = mean(nomw(valid));
            stats.sem_mw(i) = std(mw(valid))/sqrt(sum(valid));
            stats.sem_nomw(i) = std(nomw(valid))/sqrt(sum(valid));
        end
    end
    
    if exist('mafdr', 'file'), stats.p_fdr = mafdr(stats.p_vals, 'BHFDR', true);
    else, stats.p_fdr = stats.p_vals; end
    stats.means = [stats.mean_mw(:); stats.mean_nomw(:)];
end

