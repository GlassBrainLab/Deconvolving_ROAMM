function plot_alpha_topo_bars(all_subjects_results, chanlocs, y_shrink_factor)
% PLOT_ALPHA_TOPO_BARS - Visualizes Pre-Calculated Induced Alpha Power.
% Averages the time-bins into "Pre" and "Post" blocks.
%
% INPUTS:
%   all_subjects_results: Results structure
%   chanlocs: Channel locations
%   y_shrink_factor: (optional) Factor to shrink y-limits (default 1.0, larger = more zoomed out)

    if nargin < 3 || isempty(y_shrink_factor), y_shrink_factor = 1.0; end
    
    fprintf('--- Visualizing Alpha Power Bars ---\n');
    all_chan_labels = {chanlocs.labels};
    num_channels = numel(all_chan_labels);
    num_subjects = numel(all_subjects_results);
    
    time_vector = all_subjects_results(1).time;
    
    % Define Indices based on the Time Vector Windows
    pre_idx = time_vector < 0; 
    post_idx = time_vector >= 0 & time_vector <= 0.8;
    
    % Storage
    avg_mw_pre = nan(num_subjects, num_channels);
    avg_nomw_pre = nan(num_subjects, num_channels);
    avg_mw_post = nan(num_subjects, num_channels);
    avg_nomw_post = nan(num_subjects, num_channels);
    
    for s = 1:num_subjects
        if isempty(all_subjects_results(s).y_mw), continue; end
        
        % Data is [Channels x Time]
        % We simply average across the relevant time columns
        
        % Pre-Fixation
        avg_mw_pre(s, :) = mean(all_subjects_results(s).y_mw(:, pre_idx), 2, 'omitnan');
        avg_nomw_pre(s, :) = mean(all_subjects_results(s).y_nomw(:, pre_idx), 2, 'omitnan');
        
        % Post-Fixation
        avg_mw_post(s, :) = mean(all_subjects_results(s).y_mw(:, post_idx), 2, 'omitnan');
        avg_nomw_post(s, :) = mean(all_subjects_results(s).y_nomw(:, post_idx), 2, 'omitnan');
    end
    
    % Statistics
    stats_pre = run_simple_stats(avg_mw_pre, avg_nomw_pre, num_channels);
    stats_post = run_simple_stats(avg_mw_post, avg_nomw_post, num_channels);
    
    % Plotting Limits (with shrink factor)
    all_vals = [stats_pre.means(:); stats_post.means(:)];
    val_range = max(all_vals) - min(all_vals);
    val_center = (max(all_vals) + min(all_vals)) / 2;
    y_min = val_center - (val_range * y_shrink_factor / 2);
    y_max = val_center + (val_range * y_shrink_factor / 2);
    ylims = [y_min, y_max];
    
    plot_grid('Alpha Power: Pre-Fixation', stats_pre, all_chan_labels, ylims);
    plot_grid('Alpha Power: Post-Fixation', stats_post, all_chan_labels, ylims);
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

function plot_grid(fig_name, stats, labels, ylims)
    num_channels = length(labels);
    cols = ceil(sqrt(num_channels)); rows = ceil(num_channels/cols);
    figure('Name', fig_name, 'Color', 'w', 'Position', [50, 50, 1200, 800]);
    c_mw = [0 0 0]; c_nomw = [0.6 0.6 0.6];
    
    for i = 1:num_channels
        subplot(rows, cols, i); hold on;
        if isnan(stats.mean_mw(i)), continue; end
        
        bar(1, stats.mean_mw(i), 'FaceColor', c_mw, 'EdgeColor', 'none', 'BarWidth', 0.6);
        bar(2, stats.mean_nomw(i), 'FaceColor', c_nomw, 'EdgeColor', 'none', 'BarWidth', 0.6);
        errorbar(1, stats.mean_mw(i), stats.sem_mw(i), 'k', 'LineWidth', 1.5);
        errorbar(2, stats.mean_nomw(i), stats.sem_nomw(i), 'k', 'LineWidth', 1.5);
        
        p = stats.p_fdr(i);
        if p < 0.05
            sig_txt = '*'; if p < 0.01, sig_txt = '**'; end; if p < 0.001, sig_txt = '***'; end
            y_s = max([stats.mean_mw(i), stats.mean_nomw(i)]) + 0.5;
            text(1.5, y_s, sig_txt, 'HorizontalAlignment', 'center', 'FontWeight', 'bold');
        end
        title(labels{i}, 'FontSize', 8); set(gca, 'XTick', [], 'YLim', ylims);
        if mod(i-1, cols) == 0, ylabel('dB'); else, set(gca, 'YTickLabel', []); end
    end
    sgtitle(fig_name, 'FontSize', 14, 'FontWeight', 'bold');
end
