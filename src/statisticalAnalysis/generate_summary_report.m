function generate_summary_report(results, save_dir)
% GENERATE_SUMMARY_REPORT - Generates a text summary report of the analysis.

    report_path = fullfile(save_dir, 'FRP_statistical_summary.txt');
    fid = fopen(report_path, 'w');
    
    if fid == -1
        warning('Could not create summary report file.');
        return;
    end
    
    fprintf(fid, '========================================\n');
    fprintf(fid, 'FRP Statistical Analysis Summary Report\n');
    fprintf(fid, '========================================\n\n');
    
    fprintf(fid, 'Number of Subjects: %d\n\n', results.num_subjects);
    
    % Component windows
    fprintf(fid, '--- Component Windows ---\n');
    for i = 1:size(results.component_windows, 1)
        comp_name = results.component_windows{i, 1};
        time_win = results.component_windows{i, 2};
        fprintf(fid, '  %s: %.0f-%.0f ms\n', comp_name, time_win(1)*1000, time_win(2)*1000);
    end
    fprintf(fid, '\n');
    
    % Grouped results
    fprintf(fid, '--- Grouped Analysis Results ---\n');
    grouped = results.grouped_results;
    num_groups = numel(grouped.group_names);
    num_components = numel(grouped.component_names);
    
    % Count significant results
    n_sig_total = sum(grouped.p_values_fdr(:) < 0.05 & ~isnan(grouped.p_values_fdr(:)));
    fprintf(fid, 'Total significant group x component combinations: %d\n\n', n_sig_total);
    
    % Detailed results for each group
    for grp_idx = 1:num_groups
        group_name = grouped.group_names{grp_idx};
        fprintf(fid, '--- %s ---\n', group_name);
        
        for comp_idx = 1:num_components
            comp_name = grouped.component_names{comp_idx};
            mean_val = grouped.mean_diff(grp_idx, comp_idx);
            sem_val = grouped.sem_diff(grp_idx, comp_idx);
            p_val = grouped.p_values_fdr(grp_idx, comp_idx);
            t_stat = grouped.t_stats(grp_idx, comp_idx);
            
            if ~isnan(p_val)
                sig_str = 'ns';
                if p_val < 0.001
                    sig_str = '***';
                elseif p_val < 0.01
                    sig_str = '**';
                elseif p_val < 0.05
                    sig_str = '*';
                end
                
                fprintf(fid, '  %s: %.3f ± %.3f μV, t(%.0f) = %.3f, p(FDR) = %.4f %s\n', ...
                        comp_name, mean_val, sem_val, grouped.df(grp_idx, comp_idx), ...
                        t_stat, p_val, sig_str);
            end
        end
        fprintf(fid, '\n');
    end
    
    fclose(fid);
    fprintf('Summary report saved to: %s\n', report_path);
    
end
