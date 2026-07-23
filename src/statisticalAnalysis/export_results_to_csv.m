function export_results_to_csv(results, save_dir)
% EXPORT_RESULTS_TO_CSV - Exports statistical results to CSV files for
% easy viewing in spreadsheet software.

    fprintf('Exporting results to CSV files...\n');
    
    % --- Export Grouped Results ---
    grouped_file = fullfile(save_dir, 'grouped_results.csv');
    grouped = results.grouped_results;
    num_groups = numel(grouped.group_names);
    num_components = numel(grouped.component_names);
    
    % Create header
    header = cell(1, 1 + num_components * 6);
    header{1} = 'Group';
    col_idx = 2;
    for comp_idx = 1:num_components
        comp_name = grouped.component_names{comp_idx};
        % Ensure comp_name is a character vector
        if iscell(comp_name)
            comp_name = comp_name{1};
        end
        comp_name = char(comp_name);
        header{col_idx} = [comp_name '_Mean'];
        header{col_idx+1} = [comp_name '_SEM'];
        header{col_idx+2} = [comp_name '_p_value'];
        header{col_idx+3} = [comp_name '_p_FDR'];
        header{col_idx+4} = [comp_name '_t_stat'];
        header{col_idx+5} = [comp_name '_df'];
        col_idx = col_idx + 6;
    end
    
    % Write CSV
    fid = fopen(grouped_file, 'w');
    if fid ~= -1
        fprintf(fid, '%s', strjoin(header, ','));
        fprintf(fid, '\n');
        
        for i = 1:num_groups
            row_data = cell(1, numel(header));
            row_data{1} = grouped.group_names{i};
            
            col_idx = 2;
            for comp_idx = 1:num_components
                % Mean
                if isnan(grouped.mean_diff(i, comp_idx))
                    row_data{col_idx} = 'NaN';
                else
                    row_data{col_idx} = sprintf('%.6f', grouped.mean_diff(i, comp_idx));
                end
                col_idx = col_idx + 1;
                
                % SEM
                if isnan(grouped.sem_diff(i, comp_idx))
                    row_data{col_idx} = 'NaN';
                else
                    row_data{col_idx} = sprintf('%.6f', grouped.sem_diff(i, comp_idx));
                end
                col_idx = col_idx + 1;
                
                % p-value (uncorrected)
                if isnan(grouped.p_values(i, comp_idx))
                    row_data{col_idx} = 'NaN';
                else
                    row_data{col_idx} = sprintf('%.6f', grouped.p_values(i, comp_idx));
                end
                col_idx = col_idx + 1;
                
                % p-value (FDR corrected)
                if isnan(grouped.p_values_fdr(i, comp_idx))
                    row_data{col_idx} = 'NaN';
                else
                    row_data{col_idx} = sprintf('%.6f', grouped.p_values_fdr(i, comp_idx));
                end
                col_idx = col_idx + 1;
                
                % t-statistic
                if isnan(grouped.t_stats(i, comp_idx))
                    row_data{col_idx} = 'NaN';
                else
                    row_data{col_idx} = sprintf('%.6f', grouped.t_stats(i, comp_idx));
                end
                col_idx = col_idx + 1;
                
                % df
                if isnan(grouped.df(i, comp_idx))
                    row_data{col_idx} = 'NaN';
                else
                    row_data{col_idx} = sprintf('%.0f', grouped.df(i, comp_idx));
                end
                col_idx = col_idx + 1;
            end
            
            fprintf(fid, '%s', strjoin(row_data, ','));
            fprintf(fid, '\n');
        end
        
        fclose(fid);
        fprintf('  Grouped results: %s\n', grouped_file);
    else
        warning('Could not create grouped results CSV file.');
    end
    
    % --- Export Data Matrices (nsubjects x nTimeWindows for each group) ---
    fprintf('Exporting data matrices...\n');
    for grp_idx = 1:num_groups
        group_name = grouped.group_names{grp_idx};
        data_matrix = grouped.data_matrices{grp_idx};
        
        if isempty(data_matrix)
            continue;
        end
        
        % Create filename (sanitize group name for filesystem)
        safe_group_name = strrep(group_name, ' ', '_');
        safe_group_name = strrep(safe_group_name, '-', '_');
        data_matrix_file = fullfile(save_dir, ['data_matrix_' safe_group_name '.csv']);
        
        % Create header with component names
        header = cell(1, num_components + 1);
        header{1} = 'Subject';
        for comp_idx = 1:num_components
            comp_name = grouped.component_names{comp_idx};
            % Ensure comp_name is a character vector
            if iscell(comp_name)
                comp_name = comp_name{1};
            end
            header{comp_idx + 1} = char(comp_name);
        end
        
        % Write CSV
        fid = fopen(data_matrix_file, 'w');
        if fid ~= -1
            fprintf(fid, '%s', strjoin(header, ','));
            fprintf(fid, '\n');
            
            num_subjects = size(data_matrix, 1);
            for subj_idx = 1:num_subjects
                row_data = cell(1, numel(header));
                row_data{1} = sprintf('Subject_%d', subj_idx);
                
                for comp_idx = 1:num_components
                    val = data_matrix(subj_idx, comp_idx);
                    if isnan(val)
                        row_data{comp_idx + 1} = 'NaN';
                    else
                        row_data{comp_idx + 1} = sprintf('%.6f', val);
                    end
                end
                
                fprintf(fid, '%s', strjoin(row_data, ','));
                fprintf(fid, '\n');
            end
            
            fclose(fid);
            fprintf('  Data matrix for %s: %s\n', group_name, data_matrix_file);
        else
            warning('Could not create data matrix CSV file for group: %s', group_name);
        end
    end
    
    fprintf('CSV export complete!\n');
    
end
