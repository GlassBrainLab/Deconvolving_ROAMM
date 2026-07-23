function results = analyze_per_channel(all_subject_diff, time_vector, component_windows, num_subjects)
% ANALYZE_PER_CHANNEL - Performs statistical analysis for each channel
% individually across component windows.

    [num_subjects, num_channels, num_timepoints] = size(all_subject_diff);
    
    % Initialize results structure
    results = struct();
    results.component_names = cell(size(component_windows, 1), 1);
    results.p_values = nan(num_channels, size(component_windows, 1));
    results.p_values_fdr = nan(num_channels, size(component_windows, 1));
    results.mean_diff = nan(num_channels, size(component_windows, 1));
    results.std_diff = nan(num_channels, size(component_windows, 1));
    results.t_stats = nan(num_channels, size(component_windows, 1));
    results.df = nan(num_channels, size(component_windows, 1));
    
    fprintf('Analyzing %d channels across %d component windows...\n', ...
            num_channels, size(component_windows, 1));
    
    % For each component window
    for comp_idx = 1:size(component_windows, 1)
        comp_name = component_windows{comp_idx, 1};
        time_win = component_windows{comp_idx, 2};
        results.component_names{comp_idx} = comp_name;
        
        % Find time indices for this window
        time_idx = time_vector >= time_win(1) & time_vector <= time_win(2);
        
        % For each channel
        for ch = 1:num_channels
            % Extract data for this channel and time window
            channel_data = squeeze(all_subject_diff(:, ch, time_idx));
            % Average across time within window
            channel_mean = mean(channel_data, 2, 'omitnan');
            
            % Remove NaN subjects
            valid_data = channel_mean(~isnan(channel_mean));
            
            if numel(valid_data) > 2
                % Two-tailed t-test against zero
                [h, p, ~, stats] = ttest(valid_data);
                results.p_values(ch, comp_idx) = p;
                results.t_stats(ch, comp_idx) = stats.tstat;
                results.df(ch, comp_idx) = stats.df;
                results.mean_diff(ch, comp_idx) = mean(valid_data, 'omitnan');
                results.std_diff(ch, comp_idx) = std(valid_data, 'omitnan');
            end
        end
        
        % FDR correction for this component across all channels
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
        fprintf('  %s: %d/%d channels significant (FDR < 0.05)\n', ...
                comp_name, n_sig, sum(valid_p));
    end
    
end

