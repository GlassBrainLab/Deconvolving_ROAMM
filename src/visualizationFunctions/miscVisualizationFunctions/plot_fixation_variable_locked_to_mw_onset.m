function results = plot_fixation_variable_locked_to_mw_onset(data_path, varargin)
% PLOT_FIXATION_VARIABLE_LOCKED_TO_MW_ONSET
% Time-lock fixation-level variables to MW onset and plot grand average.
%
% Usage:
%   results = plot_fixation_variable_locked_to_mw_onset('/path/to/Data');
%   results = plot_fixation_variable_locked_to_mw_onset('/path/to/Data', ...
%       'window_seconds', 15, ...
%       'value_vars', {'ampDeg','pupilAvg'}, ...
%       'bin_width_seconds', 0.25);
%
% Inputs:
%   data_path - Root folder containing subject directories (s*) and Files/.
%
% Name-Value options:
%   'window_seconds'    : Seconds before/after MW onset (default = 10)
%   'value_vars'        : Cell array of fixation variables to average at each fixation
%                         (default = {'ampDeg'})
%   'bin_width_seconds' : Time bin width for aggregation (default = 0.25)
%   'make_plot'         : Whether to create a figure (default = true)
%   'figure_title'      : Plot title string (default auto)
%
% Output:
%   results struct with fields:
%       .time_bin_centers
%       .y_grand_mean
%       .y_grand_sem
%       .n_per_bin
%       .value_vars
%       .window_seconds
%       .bin_width_seconds
%       .n_subjects_included
%       .n_mw_onsets
%       .n_fixation_samples

    parser = inputParser;
    parser.addRequired('data_path', @(x) ischar(x) || isstring(x));
    parser.addParameter('window_seconds', 10, @(x) isnumeric(x) && isscalar(x) && x > 0);
    parser.addParameter('value_vars', {'ampDeg'}, @(x) ischar(x) || isstring(x) || iscellstr(x));
    parser.addParameter('bin_width_seconds', 0.25, @(x) isnumeric(x) && isscalar(x) && x > 0);
    parser.addParameter('make_plot', true, @(x) islogical(x) || isnumeric(x));
    parser.addParameter('figure_title', '', @(x) ischar(x) || isstring(x));
    parser.parse(data_path, varargin{:});

    window_seconds = parser.Results.window_seconds;
    bin_width_seconds = parser.Results.bin_width_seconds;
    make_plot = logical(parser.Results.make_plot);
    figure_title = char(parser.Results.figure_title);

    value_vars = parser.Results.value_vars;
    if ischar(value_vars) || isstring(value_vars)
        value_vars = cellstr(value_vars);
    end
    value_vars = cellfun(@char, value_vars, 'UniformOutput', false);

    files_path = fullfile(char(data_path), 'Files');
    event_csv = fullfile(files_path, 'group_event_label.csv');
    fixation_csv = fullfile(files_path, 'fixation_events.csv');
    saccade_csv = fullfile(files_path, 'saccade_events.csv');

    if ~isfile(event_csv)
        error('Could not find %s', event_csv);
    end
    if ~isfile(fixation_csv)
        error('Could not find %s', fixation_csv);
    end
    if ~isfile(saccade_csv)
        error('Could not find %s', saccade_csv);
    end

    event_table = readtable(event_csv);
    fixation_table = readtable(fixation_csv);
    saccade_table = readtable(saccade_csv);

    required_event_cols = {'sub_id','run','label','mw_onset','task_start'};
    required_fix_cols = {'sub_id','run','tStart'};
    required_sacc_cols = {'sub_id','run','tEnd','ampDeg'};
    assert_required_columns(event_table, required_event_cols, 'group_event_label.csv');
    assert_required_columns(fixation_table, required_fix_cols, 'fixation_events.csv');
    assert_required_columns(saccade_table, required_sacc_cols, 'saccade_events.csv');

    for i = 1:numel(value_vars)
        current_var = value_vars{i};
        if strcmp(current_var, 'ampDeg')
            continue; % ampDeg is sourced from previous saccade, not fixation row.
        end
        if ~ismember(current_var, fixation_table.Properties.VariableNames)
            error('Requested value variable "%s" was not found in fixation_events.csv', value_vars{i});
        end
    end

    subject_dirs = dir(fullfile(char(data_path), 's*'));
    subject_dirs = subject_dirs([subject_dirs.isdir]);
    subject_ids = string({subject_dirs.name});
    if isempty(subject_ids)
        subject_ids = unique(string(event_table.sub_id));
    end

    n_subjects = numel(subject_ids);
    n_bins = floor((2 * window_seconds) / bin_width_seconds) + 1;
    bin_centers = linspace(-window_seconds, window_seconds, n_bins);

    subject_bin_sums = nan(n_subjects, n_bins);
    subject_bin_counts = zeros(n_subjects, n_bins);

    total_mw_onsets = 0;
    total_fixation_samples = 0;
    valid_subject_count = 0;

    for s = 1:n_subjects
        sid = subject_ids(s);
        event_sub = event_table(strcmp(string(event_table.sub_id), sid), :);
        fix_sub = fixation_table(strcmp(string(fixation_table.sub_id), sid), :);
        sacc_sub = saccade_table(strcmp(string(saccade_table.sub_id), sid), :);

        if isempty(event_sub) || isempty(fix_sub) || isempty(sacc_sub)
            continue;
        end

        runs = unique(event_sub.run);
        sub_has_data = false;

        for r = 1:numel(runs)
            run_value = runs(r);
            event_run = event_sub(event_sub.run == run_value, :);
            fix_run = fix_sub(fix_sub.run == run_value, :);
            sacc_run = sacc_sub(sacc_sub.run == run_value, :);
            if isempty(event_run) || isempty(fix_run) || isempty(sacc_run)
                continue;
            end

            mw_rows = event_run(strcmp(event_run.label, 'MW_onset'), :);
            if isempty(mw_rows)
                continue;
            end

            task_start = event_run.task_start(1);
            mw_times_sec = mw_rows.mw_onset - task_start;
            fix_times_sec = (fix_run.tStart / 1000) - task_start;

            y_values = nan(height(fix_run), numel(value_vars));
            for i = 1:numel(value_vars)
                current_var = value_vars{i};
                if strcmp(current_var, 'ampDeg')
                    y_values(:, i) = get_previous_saccade_ampdeg(fix_run, sacc_run);
                else
                    y_values(:, i) = double(fix_run.(current_var));
                end
            end
            y_fix = mean(y_values, 2, 'omitnan');

            valid_fix_mask = ~isnan(fix_times_sec) & ~isnan(y_fix);
            fix_times_sec = fix_times_sec(valid_fix_mask);
            y_fix = y_fix(valid_fix_mask);
            if isempty(fix_times_sec)
                continue;
            end

            for m = 1:numel(mw_times_sec)
                onset_t = mw_times_sec(m);
                rel_t = fix_times_sec - onset_t;
                in_window = rel_t >= -window_seconds & rel_t <= window_seconds;
                if ~any(in_window)
                    continue;
                end

                rel_t_window = rel_t(in_window);
                y_window = y_fix(in_window);
                bin_idx = round((rel_t_window + window_seconds) / bin_width_seconds) + 1;
                bin_idx = max(1, min(n_bins, bin_idx));

                for k = 1:numel(bin_idx)
                    idx = bin_idx(k);
                    if isnan(subject_bin_sums(s, idx))
                        subject_bin_sums(s, idx) = y_window(k);
                    else
                        subject_bin_sums(s, idx) = subject_bin_sums(s, idx) + y_window(k);
                    end
                    subject_bin_counts(s, idx) = subject_bin_counts(s, idx) + 1;
                end

                total_fixation_samples = total_fixation_samples + numel(rel_t_window);
                total_mw_onsets = total_mw_onsets + 1;
                sub_has_data = true;
            end
        end

        if sub_has_data
            valid_subject_count = valid_subject_count + 1;
        end
    end

    subject_bin_means = subject_bin_sums ./ subject_bin_counts;
    subject_bin_means(subject_bin_counts == 0) = nan;

    y_grand_mean = mean(subject_bin_means, 1, 'omitnan');
    y_grand_sem = std(subject_bin_means, 0, 1, 'omitnan') ./ sqrt(sum(~isnan(subject_bin_means), 1));
    n_per_bin = sum(subject_bin_counts, 1);

    results = struct();
    results.time_bin_centers = bin_centers;
    results.y_grand_mean = y_grand_mean;
    results.y_grand_sem = y_grand_sem;
    results.n_per_bin = n_per_bin;
    results.value_vars = value_vars;
    results.window_seconds = window_seconds;
    results.bin_width_seconds = bin_width_seconds;
    results.n_subjects_included = valid_subject_count;
    results.n_mw_onsets = total_mw_onsets;
    results.n_fixation_samples = total_fixation_samples;

    if make_plot
        if isempty(figure_title)
            if numel(value_vars) == 1
                figure_title = sprintf('%s around MW onset', value_vars{1});
            else
                figure_title = sprintf('Mean(%s) around MW onset', strjoin(value_vars, ', '));
            end
        end

        figure('Color', 'w', 'Name', 'Fixation Variable Locked to MW Onset');
        hold on;
        plot(bin_centers, y_grand_mean, 'LineWidth', 2.2, 'Color', [0.1 0.3 0.8]);
        has_sem = ~all(isnan(y_grand_sem));
        if has_sem
            x_fill = [bin_centers, fliplr(bin_centers)];
            y_fill = [y_grand_mean - y_grand_sem, fliplr(y_grand_mean + y_grand_sem)];
            fill(x_fill, y_fill, [0.1 0.3 0.8], 'FaceAlpha', 0.2, 'EdgeColor', 'none');
            plot(bin_centers, y_grand_mean, 'LineWidth', 2.2, 'Color', [0.1 0.3 0.8]);
        end
        xline(0, 'k--', 'LineWidth', 1.3, 'DisplayName', 'MW onset');
        yline(0, 'k-', 'LineWidth', 0.8, 'HandleVisibility', 'off');
        grid on;
        xlabel('Time from MW onset (s)');
        if numel(value_vars) == 1
            ylabel(value_vars{1});
        else
            ylabel(sprintf('Mean(%s)', strjoin(value_vars, ', ')));
        end
        title(figure_title, 'Interpreter', 'none');
        hold off;
    end
end

function assert_required_columns(tbl, required_cols, table_name)
    table_cols = tbl.Properties.VariableNames;
    missing_cols = required_cols(~ismember(required_cols, table_cols));
    if ~isempty(missing_cols)
        error('Missing required columns in %s: %s', table_name, strjoin(missing_cols, ', '));
    end
end

function amp_values = get_previous_saccade_ampdeg(fix_run, sacc_run)
    amp_values = nan(height(fix_run), 1);
    if isempty(fix_run) || isempty(sacc_run)
        return;
    end

    fix_tstart = double(fix_run.tStart);
    sacc_tend = double(sacc_run.tEnd);
    sacc_amp = double(sacc_run.ampDeg);

    valid_sacc = ~isnan(sacc_tend) & ~isnan(sacc_amp);
    sacc_tend = sacc_tend(valid_sacc);
    sacc_amp = sacc_amp(valid_sacc);
    if isempty(sacc_tend)
        return;
    end

    [sacc_tend, order] = sort(sacc_tend);
    sacc_amp = sacc_amp(order);

    for f = 1:numel(fix_tstart)
        t_fix = fix_tstart(f);
        if isnan(t_fix)
            continue;
        end
        idx = find(sacc_tend < t_fix, 1, 'last');
        if ~isempty(idx)
            amp_values(f) = sacc_amp(idx);
        end
    end
end
