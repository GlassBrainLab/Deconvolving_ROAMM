function insert_events_unfold_temp(subject_eeg_path, additional_variables, output_subdir)
    % insert_events_unfold - This function loads ICA-pruned EEG sets and time-locks
    % them to various events such as MW onsets, MW offsets, self-reports, and
    % control events, and inserts these events into the EEG data.
    % Additionally, this function loads saccade data and time-locks them to
    % events such as MW onsets and offsets.
    % INPUT:
    %   - path (string): The absolute path to the EEG datasets for a given subject.
    %
    % OUTPUT:
    %   - Saves new .set files under subject_eeg_path/output_subdir (does not
    %     modify ICAPruned originals).
    %
    % Optional:
    %   output_subdir - Name of folder under .../eeg/ to write (default 'unfold_analysis').
    %{
    EEG label convention:
        1: Reading Start (after instructions and eye calibration)
        10: Reading Page Displayed
        30: Reading Page END
        40: MW Reported
        5: Comprehension Questions
    %}


    if nargin < 3 || isempty(output_subdir)
        output_subdir = 'unfold_analysis';
    end

    % Get Subject ID and Path Information
    [root_path, sub_id] = fileparts(fileparts(subject_eeg_path));
    csv_file = fullfile(root_path, 'Files', 'group_event_label.csv');
    saccade_event_file = fullfile(root_path, 'Files', 'saccade_events.csv');
    fixation_event_file = fullfile(root_path, 'Files', 'fixation_events.csv');

    % Load Data Tables
    saccade_table = readtable(saccade_event_file);
    fixation_table = readtable(fixation_event_file);
    table = readtable(csv_file);

    % Filter for the specific subject
    table = table(strcmp(table.sub_id, sub_id), :);
    saccade_table = saccade_table(strcmp(saccade_table.sub_id, sub_id), :);
    fixation_table = fixation_table(strcmp(fixation_table.sub_id, sub_id), :);

    % Adjust event time by subtracting the task start time (in seconds)
    table.event_time = table.event_time - table.task_start;
    table.mw_onset = table.mw_onset - table.task_start;
    table.mw_offset = table.mw_offset - table.task_start;
    table.page_end = table.page_end - table.task_start;

    % Load EEG Data
    eeg_path = fullfile(subject_eeg_path, 'ICAPruned');
    save_path = fullfile(subject_eeg_path, output_subdir);
    if ~isfolder(save_path), mkdir(save_path); end % Create save directory if it doesn't exist

    eeg_struct = dir(fullfile(eeg_path, '*.set'));
    eeg_files_name = {eeg_struct.name}';
    eeg_files_path = {eeg_struct.folder}';
    sample_rate = 256;

    window_seconds = 2; % lookback window for rate features

    % Ensure key derived features are present
    if ~ismember('is_mw', additional_variables)
        additional_variables{end+1} = 'is_mw';
    end
    if ~ismember('ampDeg', additional_variables)
        additional_variables{end+1} = 'ampDeg';
    end
    if ~ismember('prev_sacc_in_word_reg', additional_variables)
        additional_variables{end+1} = 'prev_sacc_in_word_reg';
    end
    if ~ismember('fix_rate_2s', additional_variables)
        additional_variables{end+1} = 'fix_rate_2s';
    end
    if ~ismember('sacc_freq_2s', additional_variables)
        additional_variables{end+1} = 'sacc_freq_2s';
    end
    if ~ismember('pupil_change_rate_2s', additional_variables)
        additional_variables{end+1} = 'pupil_change_rate_2s';
    end
    if ~ismember('dt_onset', additional_variables)
        additional_variables{end+1} = 'dt_onset';
    end

    % Loop Over Each EEG Run
    for file_index = 1:numel(eeg_files_name)
        eeg_filename = eeg_files_name{file_index};
        eeg_path = eeg_files_path{file_index};
        EEG = pop_loadset('filename', eeg_filename, 'filepath', eeg_path);
        EEG = initialize_event_structure(EEG, additional_variables);

        starting_row = length(EEG.urevent) + 1;
        EEG.event(starting_row:end) = [];
        time_offset = EEG.event(1).latency;

        run_match = regexp(eeg_filename, '(R|r)(\d+)', 'tokens');
        run = str2double(run_match{1}{2});

        % Filter tables for the current run
        table_run = table(table.run == run, :);
        fixation_table_run = fixation_table(fixation_table.run == run, :);
        saccade_table_run = saccade_table(saccade_table.run == run, :);
        
        if isempty(table_run), continue; end % Skip if no events for this run

        % Convert timings to sample points
        table_run.event_time = table_run.event_time * sample_rate + time_offset;
        table_run.mw_onset = table_run.mw_onset * sample_rate + time_offset;
        table_run.mw_offset = table_run.mw_offset * sample_rate + time_offset;
        table_run.page_end = table_run.page_end * sample_rate + time_offset;

        isRightEye_fixation = strcmp(fixation_table_run.eye, 'R');
        isRightEye_saccade = strcmp(saccade_table_run.eye, 'R');
        fixation_table_run = fixation_table_run(isRightEye_fixation, :);
        saccade_table_run = saccade_table_run(isRightEye_saccade, :);

        task_start = table_run.task_start(1);
        fixation_table_run.tStart = ((fixation_table_run.tStart / 1000) - task_start) * sample_rate + time_offset;
        fixation_table_run.tEnd = ((fixation_table_run.tEnd / 1000) - task_start) * sample_rate + time_offset;
        saccade_table_run.tStart = ((saccade_table_run.tStart / 1000) - task_start) * sample_rate + time_offset;
        saccade_table_run.tEnd = ((saccade_table_run.tEnd / 1000) - task_start) * sample_rate + time_offset;

        % Extract Event Times
        mw_rows = table_run(strcmp(table_run.label, 'MW_onset'), :);
        sr_rows = table_run(strcmp(table_run.label, 'self_report'), :);
        control_onset_rows = table_run(strcmp(table_run.label, 'control_onset'), :);
        control_sr_rows = table_run(strcmp(table_run.label, 'control_sr'), :);
        
        mw_onset_events = mw_rows.mw_onset;
        mw_offset_events = mw_rows.mw_offset;
        
        self_report_events = sr_rows.event_time;
        control_onset_events = control_onset_rows.event_time;
        control_sr_events = control_sr_rows.event_time;

        % Insert Events into EEG Dataset
        EEG = insert_event(EEG, mw_onset_events, 'MW_onset', additional_variables, fixation_table_run, saccade_table_run, mw_onset_events, mw_offset_events, sample_rate, window_seconds, mw_rows.key);
        EEG = insert_event(EEG, mw_offset_events, 'MW_offset', additional_variables, fixation_table_run, saccade_table_run, mw_onset_events, mw_offset_events, sample_rate, window_seconds);
        EEG = insert_event(EEG, self_report_events, 'self_report', additional_variables, fixation_table_run, saccade_table_run, mw_onset_events, mw_offset_events, sample_rate, window_seconds, sr_rows.key);
        EEG = insert_event(EEG, control_onset_events, 'control_onset', additional_variables, fixation_table_run, saccade_table_run, mw_onset_events, mw_offset_events, sample_rate, window_seconds, control_onset_rows.key);
        EEG = insert_event(EEG, control_sr_events, 'control_sr', additional_variables, fixation_table_run, saccade_table_run, mw_onset_events, mw_offset_events, sample_rate, window_seconds, control_sr_rows.key);
        EEG = insert_event(EEG, fixation_table_run.tStart, 'FS', additional_variables, fixation_table_run, saccade_table_run, mw_onset_events, mw_offset_events, sample_rate, window_seconds);
        %EEG = insert_event(EEG, saccade_table_run.tStart, 'SS', additional_variables, fixation_table_run, saccade_table_run, mw_onset_events, mw_offset_events);
        
        pop_saveset(EEG, 'filename', EEG.setname, 'filepath', save_path, 'savemode', 'onefile');
    end
end

function EEG = insert_event(EEG, event_times, event_type, variable_names, fixation_table, saccade_table, mw_onsets, mw_offsets, sample_rate, window_seconds, keys)
    %INSERT_EVENT Insert custom events into EEG.event structure.
    
    if nargin < 11, keys = {}; end
    has_keys = ~isempty(keys);

    fixation_table_fieldnames = fixation_table.Properties.VariableNames;
    saccade_table_fieldnames = saccade_table.Properties.VariableNames;

    % Sort for efficient temporal lookup
    if ~isempty(saccade_table) && height(saccade_table) > 1
        saccade_table = sortrows(saccade_table, 'tEnd');
    end
    if ~isempty(fixation_table) && height(fixation_table) > 1
        fixation_table = sortrows(fixation_table, 'tStart');
    end

    for i = 1:numel(event_times)
        latency = round(event_times(i));
        
        is_mw_flag = false;
        for k = 1:length(mw_onsets)
            if latency >= mw_onsets(k) && latency <= mw_offsets(k)
                is_mw_flag = true;
                break;
            end
        end
        
        event = make_event_template(EEG);
        event.type = event_type;
        event.latency = latency;
        event.urevent = 99;
        event.edftype = 0;
        
        for variable_index = 1:numel(variable_names)
            current_var_name = variable_names{variable_index};
            
            if strcmp(current_var_name, 'is_mw')
                event.is_mw = is_mw_flag;
                continue;
            end

            if strcmp(event_type, 'FS')
                if strcmp(current_var_name, 'ampDeg')
                    preceding_indices = find(saccade_table.tEnd < latency);
                    if ~isempty(preceding_indices)
                        saccade_idx = preceding_indices(end);
                        event.ampDeg = saccade_table.ampDeg(saccade_idx);
                    else
                        event.ampDeg = 0;
                    end
                    continue;
                end

                if strcmp(current_var_name, 'prev_sacc_in_word_reg')
                    event.prev_sacc_in_word_reg = compute_prev_sacc_in_word_reg(i, fixation_table, saccade_table, latency);
                    continue;
                end

                if strcmp(current_var_name, 'fix_rate_2s')
                    [fix_rate, ~, ~] = compute_window_features(latency, fixation_table, saccade_table, sample_rate, window_seconds);
                    event.fix_rate_2s = fix_rate;
                    continue;
                end

                if strcmp(current_var_name, 'sacc_freq_2s')
                    [~, sacc_freq, ~] = compute_window_features(latency, fixation_table, saccade_table, sample_rate, window_seconds);
                    event.sacc_freq_2s = sacc_freq;
                    continue;
                end

                if strcmp(current_var_name, 'pupil_change_rate_2s')
                    [~, ~, pupil_change_rate] = compute_window_features(latency, fixation_table, saccade_table, sample_rate, window_seconds);
                    event.pupil_change_rate_2s = pupil_change_rate;
                    continue;
                end

                if strcmp(current_var_name, 'dt_onset') || strcmp(current_var_name, 'time_since_last_mw_onset')
                    event.dt_onset = compute_dt_onset(latency, mw_onsets, sample_rate);
                    if isfield(event, 'time_since_last_mw_onset')
                        event.time_since_last_mw_onset = event.dt_onset;
                    end
                    continue;
                end
                
                if ismember(current_var_name, fixation_table_fieldnames)
                    event.(current_var_name) = fixation_table.(current_var_name)(i);
                else
                    event.(current_var_name) = 0;
                end

            elseif strcmp(event_type, 'SS')
                if ismember(current_var_name, saccade_table_fieldnames)
                    event.(current_var_name) = saccade_table.(current_var_name)(i);
                else
                    event.(current_var_name) = 0;
                end
            else
                event.(current_var_name) = 0;
            end
        end
  
        EEG.event(end + 1) = event;
        
        if has_keys && i <= numel(keys)
             key_event = event;
             key_event.type = keys{i};
             EEG.event(end+1) = key_event;
        end
    end
end

function reg_flag = compute_prev_sacc_in_word_reg(fix_idx, fixation_table, saccade_table, fix_latency)
    % Binary flag: previous saccade is a likely in-word regression.
    % Heuristic: backward saccade (xEnd < xStart) and previous/current fixation
    % are on the same word index. 
    % TODO: NExt line heuristic 
    reg_flag = 0;

    if fix_idx <= 1 || isempty(saccade_table) || height(saccade_table) < 1
        return;
    end

    prev_sacc_idx = find(saccade_table.tEnd < fix_latency, 1, 'last');
    if isempty(prev_sacc_idx)
        return;
    end

    if ~(ismember('xStart', saccade_table.Properties.VariableNames) && ismember('xEnd', saccade_table.Properties.VariableNames))
        return;
    end

    if ~ismember('fixed_word_index', fixation_table.Properties.VariableNames)
        return;
    end

    prev_word = fixation_table.fixed_word_index(fix_idx - 1);
    curr_word = fixation_table.fixed_word_index(fix_idx);
    same_word = ~(isnan(prev_word) || isnan(curr_word)) && (prev_word == curr_word);
    backward = saccade_table.xEnd(prev_sacc_idx) < saccade_table.xStart(prev_sacc_idx);

    reg_flag = double(same_word && backward);
end

function [fix_rate, sacc_freq, pupil_change_rate] = compute_window_features(latency, fixation_table, saccade_table, sample_rate, window_seconds)
    window_samples = window_seconds * sample_rate;
    t0 = latency - window_samples;
    t1 = latency;

    fix_rate = 0;
    sacc_freq = 0;
    pupil_change_rate = 0;

    if ~isempty(fixation_table)
        fix_mask = fixation_table.tStart >= t0 & fixation_table.tStart <= t1;
        fix_count = sum(fix_mask);
        fix_rate = fix_count / window_seconds;

        if ismember('pupilAvg', fixation_table.Properties.VariableNames)
            t_fix = fixation_table.tStart(fix_mask);
            y = fixation_table.pupilAvg(fix_mask);
            valid = ~isnan(t_fix) & ~isnan(y);
            if sum(valid) >= 2
                x_sec = (double(t_fix(valid)) - double(t_fix(valid(1)))) / sample_rate;
                p = polyfit(x_sec, double(y(valid)), 1);
                pupil_change_rate = p(1);
            end
        end
    end

    if ~isempty(saccade_table)
        sacc_mask = saccade_table.tStart >= t0 & saccade_table.tStart <= t1;
        sacc_count = sum(sacc_mask);
        sacc_freq = sacc_count / window_seconds;
    end
end

function dt_seconds = compute_dt_onset(latency, mw_onsets, sample_rate)
    dt_seconds = 0;
    if isempty(mw_onsets)
        return;
    end

    previous_onsets = mw_onsets(mw_onsets <= latency);
    if ~isempty(previous_onsets)
        last_onset = previous_onsets(end);
        dt_seconds = (double(latency) - double(last_onset)) / sample_rate;
        return;
    end

    next_onsets = mw_onsets(mw_onsets > latency);
    if ~isempty(next_onsets)
        next_onset = next_onsets(1);
        dt_seconds = (double(latency) - double(next_onset)) / sample_rate;
    end
end

function EEG = initialize_event_structure(EEG, variable_names)
    if isempty(EEG.event), return; end
    default_values = num2cell(zeros(1, numel(EEG.event)));
    for i = 1:numel(variable_names)
        if ~isfield(EEG.event, variable_names{i})
            [EEG.event.(variable_names{i})] = default_values{:};
        end
    end
end

function event = make_event_template(EEG)
    event = EEG.event(1);
    event_fields = fieldnames(event);

    for i = 1:numel(event_fields)
        event.(event_fields{i}) = [];
    end
end
