% FRP_STATISTICAL_ANALYSIS - Main function for statistical analysis of FRP data
%
% This function performs statistical analysis on FRP data across component
% windows, with multiple comparison correction, electrode grouping, and
% ROBUST OUTLIER REMOVAL.
%
% Usage:
%   results = FRP_statistical_analysis(all_subjects_results, chanlocs);
%   results = FRP_statistical_analysis(all_subjects_results, chanlocs, component_windows);
%
% Inputs:
%   all_subjects_results - Struct array with results for each subject.
%   chanlocs             - EEGLAB channel location structure.
%   component_windows    - (Optional) Cell array defining component time windows.
%                          Format: {'ComponentName', [start_time, end_time]; ...}
%                          If not provided, uses default windows.

function results = FRP_statistical_analysis(all_subjects_results, chanlocs, component_windows)

    fprintf('----------------------------------------\n\n');
    fprintf('FRP Statistical Analysis \n');
    fprintf('----------------------------------------\n\n');
    
    % --- 1. Define Component Windows (with default if not provided) ---
    if nargin < 3 || isempty(component_windows)
        component_windows = {
            'P1', [0.08, 0.12];      % 80-120 ms
            'N1', [0.13, 0.20];      % 130-200 ms
            'P2', [0.20, 0.25];      % 200-250 ms
            'N2', [0.25, 0.3];       % 250-300 ms
            'P3', [0.3, 0.5];        % 300-500 ms
            'Late', [0.5, 0.8]       % 500-800 ms (late potential after P300)
        };
    end
    
    % --- 2. Define Channel Groupings ---
    channel_groups = {
        'Central', {'C1', 'C2', 'C3', 'C4', 'C5', 'C6', 'Cz', 'FC1', 'FC2', 'FC3', 'FC4', 'FC5', 'FC6', 'FCz'};
        'Left Temporal', {'T7', 'F7', 'FT7'};
        'Right Temporal', {'T8', 'F8', 'FT8'};
        'Left Parieto-Temporal', {'TP7', 'CP5', 'P5', 'P7'};
        'Right Parieto-Temporal', {'TP8', 'CP6', 'P6', 'P8'};
        'Parietal', {'P1', 'P2', 'P3', 'P4', 'Pz'};
        'Parieto-Occipital', {'PO3', 'PO4', 'PO7', 'PO8', 'POz'};
        'Occipital', {'O1', 'Oz', 'O2', 'Iz'};
    };
    
    % --- 3. Prepare Data ---
    fprintf('Preparing data...\n');
    num_subjects = numel(all_subjects_results);
    num_channels = numel(chanlocs);
    if isempty(all_subjects_results)
        error('all_subjects_results is empty.');
    end
    time_vector = all_subjects_results(1).time;
    
    % Calculate difference per subject: y_mw - y_nomw
    all_subject_diff = nan(num_subjects, num_channels, numel(time_vector));
    valid_subject_indices = [];
    
    for s = 1:num_subjects
        if isfield(all_subjects_results(s), 'y_mw') && ~isempty(all_subjects_results(s).y_mw)
            valid_subject_indices(end+1) = s;
            % Calculate difference: MW - On-Task
            all_subject_diff(s, :, :) = all_subjects_results(s).y_mw - all_subjects_results(s).y_nomw;
        end
    end
    
    num_valid_subjects = numel(valid_subject_indices);
    fprintf('Found valid data for %d subjects.\n', num_valid_subjects);
    
    if num_valid_subjects < 2
        error('Need at least 2 valid subjects for statistical analysis.');
    end
    
    % --- 4. Grouped Analysis ---
    fprintf('\n--- Grouped Analysis by Electrode Regions ---\n');
    
    all_chan_names = {chanlocs.labels};
    num_groups = size(channel_groups, 1);
    num_components = size(component_windows, 1);
    
    % Initialize results structure
    grouped_results = struct();
    grouped_results.group_names = cell(num_groups, 1);
    grouped_results.group_channels = cell(num_groups, 1);
    
    % Data matrices storage
    grouped_results.data_matrices = cell(num_groups, 1); 
    
    % Statistics arrays
    grouped_results.p_values = nan(num_groups, num_components);
    grouped_results.p_values_fdr = nan(num_groups, num_components);
    grouped_results.mean_diff = nan(num_groups, num_components);
    grouped_results.sem_diff = nan(num_groups, num_components);
    grouped_results.t_stats = nan(num_groups, num_components);
    grouped_results.df = nan(num_groups, num_components);
    grouped_results.component_names = cell(num_components, 1);
    
    % Store outlier counts for reporting
    grouped_results.outliers_removed = zeros(num_groups, num_components);
    
    fprintf('Analyzing %d electrode groups across %d component windows...\n', ...
            num_groups, num_components);
    
    % For each electrode group
    for grp_idx = 1:num_groups
        group_name = channel_groups{grp_idx, 1};
        group_chans = channel_groups{grp_idx, 2};
        
        grouped_results.group_names{grp_idx} = group_name;
        grouped_results.group_channels{grp_idx} = group_chans;
        
        % Find channel indices for this group
        [~, chan_indices] = ismember(group_chans, all_chan_names);
        chan_indices = chan_indices(chan_indices > 0);
        
        if isempty(chan_indices)
            warning('No channels found for group: %s', group_name);
            continue;
        end
        
        fprintf('  Processing group: %s (%d channels)\n', group_name, numel(chan_indices));
        
        % Initialize data matrix for this group: nsubjects x ncomponents
        group_data_matrix = nan(num_valid_subjects, num_components);
        
        % For each component window
        for comp_idx = 1:num_components
            comp_name = component_windows{comp_idx, 1};
            time_win = component_windows{comp_idx, 2};
            
            if comp_idx == 1
                grouped_results.component_names{comp_idx} = comp_name;
            end
            
            % Find time indices for this window
            time_idx = time_vector >= time_win(1) & time_vector <= time_win(2);
            
            % For each valid subject, calculate average difference
            for subj_idx = 1:num_valid_subjects
                s = valid_subject_indices(subj_idx);
                subject_group_time_data = all_subject_diff(s, chan_indices, time_idx);
                subject_group_data = mean(subject_group_time_data(:), 'omitnan');
                group_data_matrix(subj_idx, comp_idx) = subject_group_data;
            end
            
            % --- ROBUST STATS START ---
            % Extract valid data (removing NaNs)
            raw_data = group_data_matrix(~isnan(group_data_matrix(:, comp_idx)), comp_idx);
            
            if ~isempty(raw_data)
                % Identify outliers using Median Absolute Deviation (MAD)
                % 'median' method is robust to extreme outliers like Subject 34
                is_outlier_mask = isoutlier(raw_data, 'median');
                num_outliers = sum(is_outlier_mask);
                
                % Store count
                grouped_results.outliers_removed(grp_idx, comp_idx) = num_outliers;
                
                % Remove outliers
                clean_data = raw_data(~is_outlier_mask);
                
                if num_outliers > 0
                    fprintf('    %s - %s: Removed %d outlier(s)\n', group_name, comp_name, num_outliers);
                end
                
                % Run t-test on CLEAN data
                if numel(clean_data) > 2
                    [~, p, ~, stats] = ttest(clean_data);
                    grouped_results.p_values(grp_idx, comp_idx) = p;
                    grouped_results.t_stats(grp_idx, comp_idx) = stats.tstat;
                    grouped_results.df(grp_idx, comp_idx) = stats.df;
                    grouped_results.mean_diff(grp_idx, comp_idx) = mean(clean_data, 'omitnan');
                    grouped_results.sem_diff(grp_idx, comp_idx) = std(clean_data, 'omitnan') / sqrt(numel(clean_data));
                end
            end
            % --- ROBUST STATS END ---
        end
        
        % Store the raw data matrix (including outliers) for reference
        grouped_results.data_matrices{grp_idx} = group_data_matrix;
    end
    
    % --- 5. FDR Correction across all group x component combinations ---
    fprintf('\nApplying FDR correction across all tests...\n');
    p_vals_flat = grouped_results.p_values(:);
    valid_p = ~isnan(p_vals_flat);
    
    if sum(valid_p) > 0
        if exist('mafdr', 'file')
            p_fdr_flat = nan(size(p_vals_flat));
            try
                p_fdr_flat(valid_p) = mafdr(p_vals_flat(valid_p), 'BHFDR', true);
            catch
                % Fallback if mafdr has issues with toolboxes
                warning('mafdr failed, using raw p-values.');
                p_fdr_flat = p_vals_flat;
            end
            grouped_results.p_values_fdr = reshape(p_fdr_flat, num_groups, num_components);
        else
            warning('mafdr not found. Using raw p-values.');
            grouped_results.p_values_fdr = grouped_results.p_values;
        end
        
        % Report significance
        n_sig = sum(grouped_results.p_values_fdr(:) < 0.05 & valid_p);
        fprintf('  Found %d/%d significant group x component combinations (FDR < 0.05)\n', ...
                n_sig, sum(valid_p));
    end
    
    % --- 6. Compile Results ---
    results = struct();
    results.grouped_results = grouped_results;
    results.component_windows = component_windows;
    results.num_subjects = num_valid_subjects;
    
    % --- 7. Save Results ---
    save_dir = 'statisticalAnalysis';
    if ~isfolder(save_dir)
        mkdir(save_dir);
    end
    save_path = fullfile(save_dir, 'FRP_statistical_results.mat');
    save(save_path, 'results', '-v7.3');
    fprintf('\nResults saved to: %s\n', save_path);
    
    % --- 8. Generate Summary Report ---
    if exist('generate_summary_report', 'file')
        generate_summary_report(results, save_dir);
    end
    
    % --- 9. Export to CSV ---
    if exist('export_results_to_csv', 'file')
        export_results_to_csv(results, save_dir);
    end
    
    fprintf('\n========================================\n');
    fprintf('Statistical Analysis Complete!\n');
    fprintf('========================================\n');
    
end
