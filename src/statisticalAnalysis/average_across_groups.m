function averaged_results = average_across_groups(filtered_results, component_windows)
% AVERAGE_ACROSS_GROUPS - Averages results across significant groups.

    fprintf('Averaging across %d significant groups...\n', ...
            numel(filtered_results.group_names));
    
    num_components = size(component_windows, 1);
    
    averaged_results = struct();
    averaged_results.component_names = filtered_results.component_names;
    averaged_results.mean_diff = nan(1, num_components);
    averaged_results.sem_diff = nan(1, num_components);
    averaged_results.std_diff = nan(1, num_components);
    averaged_results.p_values = nan(1, num_components);
    averaged_results.p_values_fdr = nan(1, num_components);
    averaged_results.t_stats = nan(1, num_components);
    averaged_results.n_groups = nan(1, num_components);
    
    % For each component, average across groups
    for comp_idx = 1:num_components
        % Average mean differences
        valid_means = filtered_results.mean_diff(:, comp_idx);
        valid_means = valid_means(~isnan(valid_means));
        averaged_results.mean_diff(comp_idx) = mean(valid_means, 'omitnan');
        
        % Pool SEM (weighted by number of groups)
        valid_sems = filtered_results.sem_diff(:, comp_idx);
        valid_sems = valid_sems(~isnan(valid_sems));
        if ~isempty(valid_sems)
            % Pooled SEM = sqrt(sum(SEM^2) / n)
            averaged_results.sem_diff(comp_idx) = sqrt(sum(valid_sems.^2) / numel(valid_sems));
        end
        
        % Average standard deviations
        valid_stds = filtered_results.std_diff(:, comp_idx);
        valid_stds = valid_stds(~isnan(valid_stds));
        averaged_results.std_diff(comp_idx) = mean(valid_stds, 'omitnan');
        
        % Average t-statistics
        valid_t = filtered_results.t_stats(:, comp_idx);
        valid_t = valid_t(~isnan(valid_t));
        averaged_results.t_stats(comp_idx) = mean(valid_t, 'omitnan');
        
        % Minimum p-value across groups (conservative approach)
        valid_p = filtered_results.p_values_fdr(:, comp_idx);
        valid_p = valid_p(~isnan(valid_p));
        if ~isempty(valid_p)
            averaged_results.p_values_fdr(comp_idx) = min(valid_p);
            averaged_results.p_values(comp_idx) = min(filtered_results.p_values(~isnan(filtered_results.p_values(:, comp_idx)), comp_idx));
        end
        
        averaged_results.n_groups(comp_idx) = numel(valid_means);
        
        comp_name = component_windows{comp_idx, 1};
        fprintf('  %s: Mean = %.3f ± %.3f μV, p(FDR) = %.4f (n=%d groups)\n', ...
                comp_name, averaged_results.mean_diff(comp_idx), ...
                averaged_results.sem_diff(comp_idx), ...
                averaged_results.p_values_fdr(comp_idx), ...
                averaged_results.n_groups(comp_idx));
    end
    
end

