function filtered_results = filter_significant_groups(grouped_results)
% FILTER_SIGNIFICANT_GROUPS - Filters out non-significant groups and groups
% with small effect sizes.

    fprintf('Filtering groups based on significance and effect size...\n');
    
    % Copy structure
    filtered_results = grouped_results;
    
    % Find groups that are significant in at least one component
    num_groups = size(grouped_results.p_values_fdr, 1);
    num_components = size(grouped_results.p_values_fdr, 2);
    
    significant_mask = false(num_groups, 1);
    for grp = 1:num_groups
        % Check if significant in any component
        sig_in_any = any(grouped_results.p_values_fdr(grp, :) < 0.05 & ...
                        ~isnan(grouped_results.p_values_fdr(grp, :)));
        
        % Also check effect size (mean difference > 0.1 microvolts)
        mean_effect = mean(abs(grouped_results.mean_diff(grp, :)), 'omitnan');
        has_effect = mean_effect > 0.1;
        
        significant_mask(grp) = sig_in_any || has_effect;
    end
    
    % Filter results
    filtered_results.group_names = grouped_results.group_names(significant_mask);
    filtered_results.group_channels = grouped_results.group_channels(significant_mask);
    filtered_results.p_values = grouped_results.p_values(significant_mask, :);
    filtered_results.p_values_fdr = grouped_results.p_values_fdr(significant_mask, :);
    filtered_results.mean_diff = grouped_results.mean_diff(significant_mask, :);
    filtered_results.std_diff = grouped_results.std_diff(significant_mask, :);
    filtered_results.sem_diff = grouped_results.sem_diff(significant_mask, :);
    filtered_results.t_stats = grouped_results.t_stats(significant_mask, :);
    filtered_results.df = grouped_results.df(significant_mask, :);
    filtered_results.component_names = grouped_results.component_names;
    
    fprintf('  Kept %d/%d groups after filtering\n', sum(significant_mask), num_groups);
    fprintf('  Retained groups: %s\n', strjoin(filtered_results.group_names, ', '));
    
end

