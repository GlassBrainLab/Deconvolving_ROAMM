function results = FRP_statistical_analysis_grouped(all_subjects_results, chanlocs, component_windows)

    fprintf('----------------------------------------\n\n');
    fprintf('FRP Statistical Analysis - ROI Optimized \n');
    fprintf('----------------------------------------\n\n');
    save_dir = '';

    
    % --- 1. Refined Component Windows (Literature-Based A Priori) ---
    % These windows are based on standard deconvolution (Unfold) studies 
    % and mind-wandering literature.
    if nargin < 3 || isempty(component_windows)
        component_windows = {
            'P1_Lambda', [0.06, 0.12]; % 60-120 ms: Primary sensory gating
            'N1',        [0.12, 0.20]; % 120-200 ms: Early discrimination
            'P2',        [0.20, 0.30]; % 200-300 ms: Vigilance/Arousal marker
            'P3',        [0.30, 0.50]; % 300-500 ms: Cognitive resource allocation
            'Late',      [0.50, 0.80]  % 500-800 ms: Slow-wave MW decoupling
        };
    end
    
    % ROI groupings according to MW literature 
    channel_groups = {
        % Sensory Decoupling / Visual Processing
        'Posterior_ROI', {'PO3', 'PO4', 'PO7', 'PO8', 'POz', 'O1', 'Oz', 'O2', 'Iz'};
        
        % Arousal and Vigilance
        'Central_ROI',   {'C1', 'C2', 'C3', 'C4', 'C5', 'C6', 'Cz', 'FC1', 'FC2', 'FC3', 'FC4', 'FC5', 'FC6', 'FCz'};
        
        % Cognitive Resource Allocation (P3b)
        'Parietal_ROI',  {'P1', 'P2', 'P3', 'P4', 'Pz', 'CPz', 'CP5', 'CP6'}; 
    };
    
    % Prepare data 
    fprintf('Preparing data...\n');
    num_subjects = numel(all_subjects_results);
    num_channels = numel(chanlocs);
    time_vector = all_subjects_results(1).time;
    
    % Calculate difference: MW - On-Task
    all_subject_diff = nan(num_subjects, num_channels, numel(time_vector));
    valid_subject_indices = [];
    
    for s = 1:num_subjects
        if isfield(all_subjects_results(s), 'y_mw') && ~isempty(all_subjects_results(s).y_mw)
            valid_subject_indices(end+1) = s;
            all_subject_diff(s, :, :) = all_subjects_results(s).y_mw - all_subjects_results(s).y_nomw;
        end
    end
    
    num_valid_subjects = numel(valid_subject_indices);
    
    % --- 4. Grouped Analysis ---
    all_chan_names = {chanlocs.labels};
    num_groups = size(channel_groups, 1);
    num_components = size(component_windows, 1);
    
    grouped_results = struct();
    grouped_results.p_values = nan(num_groups, num_components);
    grouped_results.mean_diff = nan(num_groups, num_components);
    grouped_results.outliers_removed = zeros(num_groups, num_components);
    
    for grp_idx = 1:num_groups
        group_name = channel_groups{grp_idx, 1};
        group_chans = channel_groups{grp_idx, 2};
        
        [~, chan_indices] = ismember(group_chans, all_chan_names);
        chan_indices = chan_indices(chan_indices > 0);
        
        for comp_idx = 1:num_components
            time_win = component_windows{comp_idx, 2};
            time_idx = time_vector >= time_win(1) & time_vector <= time_win(2);
            
            % Extract Mean Amplitude for this ROI/Window
            group_data_matrix = nan(num_valid_subjects, 1);
            for subj_idx = 1:num_valid_subjects
                s = valid_subject_indices(subj_idx);
                subject_group_time_data = all_subject_diff(s, chan_indices, time_idx);
                group_data_matrix(subj_idx) = mean(subject_group_time_data(:), 'omitnan');
            end
            
            % --- Robust Outlier Removal (MAD) ---
            is_outlier_mask = isoutlier(group_data_matrix, 'median');
            clean_data = group_data_matrix(~is_outlier_mask);
            grouped_results.outliers_removed(grp_idx, comp_idx) = sum(is_outlier_mask);
            
            % --- T-Test ---
            if numel(clean_data) > 2
                [~, p, ~, stats] = ttest(clean_data);
                grouped_results.p_values(grp_idx, comp_idx) = p;
                grouped_results.t_stats(grp_idx, comp_idx) = stats.tstat;
                grouped_results.mean_diff(grp_idx, comp_idx) = mean(clean_data);
            end
        end
    end
    
    % --- 5. FDR Correction ---
    p_vals_flat = grouped_results.p_values(:);
    valid_p = ~isnan(p_vals_flat);
    if sum(valid_p) > 0 && exist('mafdr', 'file')
        p_fdr_flat = nan(size(p_vals_flat));
        p_fdr_flat(valid_p) = mafdr(p_vals_flat(valid_p), 'BHFDR', true);
        grouped_results.p_values_fdr = reshape(p_fdr_flat, num_groups, num_components);
    end
    
    results.grouped_results = grouped_results;
    results.component_windows = component_windows;

    % --- 10. Visualization of ROIs and Topomaps ---
    fprintf('\nGenerating Topomaps for Component Windows...\n');
    
    % Calculate Grand Average Difference across all valid subjects
    grand_avg_diff = squeeze(mean(all_subject_diff(valid_subject_indices, :, :), 1, 'omitnan'));
    
    figure('Color', 'w', 'Name', 'FRP Component Topomaps (MW - On-Task)');
    for comp_idx = 1:num_components
        subplot(1, num_components, comp_idx);
        
        % Get time window and data
        comp_name = component_windows{comp_idx, 1};
        time_win = component_windows{comp_idx, 2};
        t_idx = time_vector >= time_win(1) & time_vector <= time_win(2);
        
        % Calculate mean voltage for this window across channels
        topo_data = mean(grand_avg_diff(:, t_idx), 2, 'omitnan');
        
        % Define which ROI to highlight for this specific component
        % P1/N1 -> Posterior (1); P2 -> Central (2); P3/Late -> Parietal (3)
        if comp_idx <= 2; roi_to_highlight = 1; 
        elseif comp_idx == 3; roi_to_highlight = 2;
        else; roi_to_highlight = 3; end
        
        % Find indices of channels in the chosen ROI for highlighting
        [~, highlight_chans] = ismember(channel_groups{roi_to_highlight, 2}, all_chan_names);
        highlight_chans = highlight_chans(highlight_chans > 0);
        
        % Plot Topomap
        topoplot(topo_data, chanlocs, 'electrodes', 'on', ...
            'style', 'map', 'emarker2', {highlight_chans, 'o', 'w', 4, 1});
        
        title(sprintf('%s\n[%d-%d ms]', comp_name, time_win(1)*1000, time_win(2)*1000));
        colorbar;
        caxis([-0.5, 0.5]); % 
    end
    
    % Save the figure
    saveas(gcf, fullfile(save_dir, 'FRP_Component_Topomaps.png'));


    % --- 11. Export Results to CSV Table ---
    fprintf('\nExporting FDR-corrected p-values to CSV...\n');
    
    % Extract names for headers and row labels
    row_names = channel_groups(:, 1);
    col_names = component_windows(:, 1);
    
    % Clean column names (remove special characters like '/' or spaces for table compatibility)
    col_names_clean = matlab.lang.makeValidName(col_names);
    
    % Create Table from the FDR matrix
    p_table = array2table(grouped_results.p_values_fdr, ...
        'RowNames', row_names, ...
        'VariableNames', col_names_clean);
    
    % Display table in command window for quick review
    fprintf('\n--- FDR-Corrected P-Values Summary ---\n');
    disp(p_table);
    
    % Save to CSV
    csv_filename = fullfile(save_dir, 'FRP_FDR_PValues_Matrix.csv');
    writetable(p_table, csv_filename, 'WriteRowNames', true);
    
    fprintf('Statistical matrix saved to: %s\n', csv_filename);
    
    % Optional: Export Mean Differences as well for Effect Size reporting
    diff_table = array2table(grouped_results.mean_diff, ...
        'RowNames', row_names, ...
        'VariableNames', col_names_clean);
    writetable(diff_table, fullfile(save_dir, 'FRP_Mean_Differences.csv'), 'WriteRowNames', true);
end
