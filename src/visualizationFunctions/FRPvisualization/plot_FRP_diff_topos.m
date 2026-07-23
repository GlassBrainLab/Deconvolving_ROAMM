function plot_FRP_diff_topos(all_subjects_results, chanlocs, component_windows)
% PLOT_FRP_DIFF_TOPOS - Plots only the difference (MW - On-Task) topomaps for
% each ERP component window. Similar to the bottom row of plot_FRP_with_components.
% Posterior ROI electrodes are highlighted in white for N1 and Late windows.
%
% Usage:
%   plot_FRP_diff_topos(all_subjects_results, EEG.chanlocs);
%   plot_FRP_diff_topos(all_subjects_results, EEG.chanlocs, component_windows);
%
% Inputs:
%   all_subjects_results - Struct array with .time, .y_mw, .y_nomw per subject.
%   chanlocs             - EEGLAB channel location structure.
%   component_windows    - (Optional) Cell array {'Name', [start_s, end_s]; ...}.
%                          Default: P1_lambda, N1, P2, P3, Late.

    % --- 0. Configuration ---
    POSTERIOR_ROI_CHANNELS = {'PO3', 'PO4', 'PO7', 'PO8', 'POz', 'O1', 'Oz', 'O2', 'Iz'};
    TOPO_LIMS = [-0.5, 0.5];

    % --- 0.5. Save Directory ---
    save_dir = 'FRP_Group_Plots';
    if ~isfolder(save_dir)
        mkdir(save_dir);
    end

    % --- 1. Default component windows ---
    if nargin < 3 || isempty(component_windows)
        component_windows = {
            'P1', [0.06, 0.12];   % 60-120 ms
            'N1',        [0.12, 0.20];   % 120-200 ms
            'P2',        [0.20, 0.30];   % 200-300 ms
            'P3',        [0.30, 0.50];   % 300-500 ms
            'Late',      [0.50, 0.80]    % 500-800 ms
        };
    end

    % --- 2. Data preparation ---
    time_vector = all_subjects_results(1).time;
    num_subjects = numel(all_subjects_results);
    num_channels = size(all_subjects_results(1).y_mw, 1);
    all_chan_names = {chanlocs.labels};

    all_subject_data_mw = nan(num_subjects, num_channels, numel(time_vector));
    all_subject_data_nomw = nan(num_subjects, num_channels, numel(time_vector));
    valid_n = 0;
    for s = 1:num_subjects
        if isfield(all_subjects_results(s), 'y_mw') && ~isempty(all_subjects_results(s).y_mw)
            valid_n = valid_n + 1;
            all_subject_data_mw(s, :, :) = all_subjects_results(s).y_mw;
            all_subject_data_nomw(s, :, :) = all_subjects_results(s).y_nomw;
        end
    end

    grand_avg_diff = squeeze(mean(all_subject_data_mw - all_subject_data_nomw, 1, 'omitnan'));

    % --- 3. FDR-corrected p-values ---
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
    p_values_flat = p_values_raw(:);
    if exist('mafdr', 'file')
        p_fdr_flat = mafdr(p_values_flat, 'BHFDR', true);
    else
        p_fdr_flat = p_values_flat;
    end
    p_values_fdr = reshape(p_fdr_flat, num_channels, numel(time_vector));

    % --- 4. Posterior ROI indices ---
    [~, posterior_chan_idx] = ismember(POSTERIOR_ROI_CHANNELS, all_chan_names);
    posterior_chan_idx = posterior_chan_idx(posterior_chan_idx > 0);

    % --- 5. Figure: single row of topomaps ---
    num_components = size(component_windows, 1);
    fig = figure('Name', 'FRP Difference Topomaps (MW - On-Task)', 'Color', 'w', ...
        'Position', [100, 100, 1600, 450]);
    tiledlayout(1, num_components, 'TileSpacing', 'compact', 'Padding', 'compact');

    for i = 1:num_components
        comp_name = component_windows{i, 1};
        time_win = component_windows{i, 2};
        time_idx = time_vector >= time_win(1) & time_vector <= time_win(2);
        topo_data = mean(grand_avg_diff(:, time_idx), 2);

        % N1 and Late: white highlight for significant Posterior ROI electrodes
        is_n1_or_late = strcmpi(comp_name, 'N1') || strcmpi(comp_name, 'Late');
        topo_args = {'maplimits', TOPO_LIMS, 'electrodes', 'on', 'style', 'map'};
        if is_n1_or_late && ~isempty(posterior_chan_idx)
            p_vals_component = mean(p_values_fdr(:, time_idx), 2);
            posterior_sig = posterior_chan_idx(p_vals_component(posterior_chan_idx) < 0.05);
            if ~isempty(posterior_sig)
                topo_args = [topo_args, {'emarker2', {posterior_sig, 'o', 'w', 8, 1}}];
            end
        end

        ax_topo = nexttile;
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
        cb = colorbar(ax_topo);
        ylabel(cb, 'Amplitude Difference (\muV)', 'FontSize', 19);
    end

    sgtitle('Difference (MW - On-Task) - Posterior ROI electrodes (N1 & Late) in white if significant', ...
        'FontSize', 25, 'FontWeight', 'bold');

    out_path = fullfile(save_dir, 'FRP_Diff_Topomaps.png');
    saveas(fig, out_path);
    fprintf('Saved: %s\n', out_path);
end
