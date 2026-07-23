function results = analyze_by_groups(all_subject_diff, time_vector, component_windows, ...
                                     chanlocs, num_subjects)
% ANALYZE_BY_GROUPS - Performs statistical analysis grouped by electrode regions.

    % Define electrode groups (excluding frontal groups as requested)
    electrode_groups = {
        'Left Parieto-Temporal', {'TP7', 'CP5', 'P5', 'P7'};
        'Right Parieto-Temporal', {'TP8', 'CP6', 'P6', 'P8'};
        'Parietal', {'P1', 'P2', 'P3', 'P4', 'Pz'};
        'Parieto-Occipital', {'PO3', 'PO4', 'PO7', 'PO8', 'POz'};
        'Occipital', {'O1', 'Oz', 'O2', 'Iz'};
        'Central', {'C1', 'C2', 'C3', 'C4', 'C5', 'C6', 'Cz'};
        'Left Temporal', {'T7'};
        'Right Temporal', {'T8'};
    };
    
    all_chan_names = {chanlocs.labels};
    num_groups = size(electrode_groups, 1);
    num_components = size(component_windows, 1);
    
    % Initialize results structure
    results = struct();
    results.group_names = cell(num_groups, 1);
    results.group_channels = cell(num_groups, 1);
    results.p_values = nan(num_groups, num_components);
    results.p_values_fdr = nan(num_groups, num_components);
    results.mean_diff = nan(num_groups, num_components);
    results.std_diff = nan(num_groups, num_components);
    results.sem_diff = nan(num_groups, num_components);
    results.t_stats = nan(num_groups, num_components);
    results.df = nan(num_groups, num_components);
    results.component_names = cell(num_components, 1);
    
    fprintf('Analyzing %d electrode groups across %d component windows...\n', ...
            num_groups, num_components);
    
    % For each component window
    for comp_idx = 1:num_components
        comp_name = component_windows{comp_idx, 1};
        time_win = component_windows{comp_idx, 2};
        results.component_names{comp_idx} = comp_name;
        
        % Find time indices for this window
        time_idx = time_vector >= time_win(1) & time_vector <= time_win(2);
        
        % For each electrode group
        for grp_idx = 1:num_groups
            group_name = electrode_groups{grp_idx, 1};
            group_chans = electrode_groups{grp_idx, 2};
            
            if comp_idx == 1
                results.group_names{grp_idx} = group_name;
                results.group_channels{grp_idx} = group_chans;
            end
            
            % Find channel indices for this group
            [~, chan_indices] = ismember(group_chans, all_chan_names);
            chan_indices = chan_indices(chan_indices > 0);
            
            if isempty(chan_indices)
                continue;
            end
            
            % Extract and average data across channels in this group
            group_data = squeeze(mean(all_subject_diff(:, chan_indices, time_idx), [2, 3], 'omitnan'));
            
            % Remove NaN subjects
            valid_data = group_data(~isnan(group_data));
            
            if numel(valid_data) > 2
                % Two-tailed t-test against zero
                [h, p, ~, stats] = ttest(valid_data);
                results.p_values(grp_idx, comp_idx) = p;
                results.t_stats(grp_idx, comp_idx) = stats.tstat;
                results.df(grp_idx, comp_idx) = stats.df;
                results.mean_diff(grp_idx, comp_idx) = mean(valid_data, 'omitnan');
                results.std_diff(grp_idx, comp_idx) = std(valid_data, 'omitnan');
                results.sem_diff(grp_idx, comp_idx) = std(valid_data, 'omitnan') / sqrt(numel(valid_data));
            end
        end
        
        % FDR correction for this component across all groups
        p_vals_comp = results.p_values(:, comp_idx);
        valid_p = ~isnan(p_vals_comp);
        if sum(valid_p) > 0
            if exist('mafdr', 'file')
                p_fdr_comp = nan(size(p_vals_comp));
                p_fdr_comp(valid_p) = mafdr(p_vals_comp(valid_p), 'BHFDR', true);
                results.p_values_fdr(:, comp_idx) = p_fdr_comp;
            else
                warning('mafdr not found. Using raw p-values.');
                results.p_values_fdr(:, comp_idx) = p_vals_comp;
            end
        end
        
        % Report significance
        n_sig = sum(results.p_values_fdr(:, comp_idx) < 0.05 & valid_p);
        fprintf('  %s: %d/%d groups significant (FDR < 0.05)\n', ...
                comp_name, n_sig, sum(valid_p));
    end
    
end

