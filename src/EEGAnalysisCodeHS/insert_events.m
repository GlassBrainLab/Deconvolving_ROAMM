function insert_events(path)
% insert_events - This function loads ICA-pruned EEG sets and time-locks
% them to various events such as MW onsets, MW offsets, self-reports, and
% control events, and inserts these events into the EEG data.
% 
% INPUT:
%   - path (string): The absolute path to the EEG datasets for a given subject.
%
% OUTPUT:
%   - This function updates the ICA-pruned EEG sets by adding event markers 
%     like MW_onset, self_report, and control events. These updates are 
%     saved by overwriting the existing EEG datasets.

% Created by HS
% Updated 10/2/24 by HS -- exclude overlapping offset and self-report events
% 2/18/25 by HS -- use new event files generated from eye-tracking data
%                  to insert events
% 7/1/25 by HS -- use separate control trials for MW onset and self-report

    % Get Subject ID and Path Information
    % Get the subject ID from the provided path
    [root_path, sub_id] = fileparts(fileparts(path));

    % Construct the path to the group_event_label.csv file
    csv_file = fullfile(root_path, 'Files', 'group_event_label.csv');

    % Load the event label table from the CSV file
    table = readtable(csv_file);

    % Filter events for the specific subject (sub_id)
    table = table(strcmp(table.sub_id, sub_id), :);

    % Adjust event time by subtracting the task start time
    table.event_time = table.event_time - table.task_start;
    table.mw_onset = table.mw_onset - table.task_start;
    table.mw_offset = table.mw_offset - table.task_start;
    table.page_end = table.page_end - table.task_start;

    % Load EEG Data from the ICAPruned Folder
    % Set path to the ICAPruned EEG folder
    eeg_path = fullfile(path, 'ICAPruned');
    
    % List all .set files in the ICAPruned folder
    eeg_struct = dir(fullfile(eeg_path, '*.set'));
    eeg_files_name = {eeg_struct.name}';
    eeg_files_path = {eeg_struct.folder}';
    sample_rate = 256; % EEG sample rate

    % Loop Over Each EEG Run and Insert Events
    for file_index = 1:numel(eeg_files_name)
        eeg_filename = eeg_files_name{file_index};
        eeg_path = eeg_files_path{file_index};

        % Load the EEG dataset
        EEG = pop_loadset('filename', eeg_filename, 'filepath', eeg_path);

        % Clear existing events in the EEG structure
        starting_row = length(EEG.urevent) + 1;
        EEG.event(starting_row:end) = [];

        % Get the time offset based on the first event (assumed to be task_start)
        time_offset = EEG.event(1).latency;

        % Extract run number from the EEG file name (e.g., 'R1', 'R2', etc.)
        run = regexp(eeg_filename, '(R|r)[1-5]', 'match');
        run = run{1};
        run = str2double(run(end));

        % Filter the event table to only include events for the current run
        table_run = table(table.run == run, :);
        table_run.event_time = table_run.event_time * sample_rate + time_offset;
        table_run.mw_onset = table_run.mw_onset * sample_rate + time_offset;
        table_run.mw_offset = table_run.mw_offset * sample_rate + time_offset;
        table_run.page_end =table_run.page_end * sample_rate + time_offset;

        % Extract MW Events
        % Find rows corresponding to MW_onset events
        mw_rows = table_run(strcmp(table_run.label, 'MW_onset'), :);

        % extract self-report events
        % Reason not using page end point for self-report: it's possible
        % (it should not be though) that in the event label file, 
        % self_report and MW_onset samples are not corresponded
        sr_rows = table_run(strcmp(table_run.label, 'self_report'), :);
        
        % NOTE: 
        % insert all labels and later set data points beyond time
        % boundaries (page onset and self-report) moment to Nan during
        % anlsysis and plotting

        % Extract Control Events
        % Find rows corresponding to control events
        control_onset_rows = table_run(strcmp(table_run.label, 'control_onset'), :);
        control_sr_rows = table_run(strcmp(table_run.label, 'control_sr'), :);

        % Extract Event Times
        % Extract the event times for MW_onset, self_report, and control
        mw_onset_events = mw_rows.mw_onset;
        mw_offset_events = mw_rows.mw_offset;
        self_report_events = sr_rows.event_time;
        control_onset_events = control_onset_rows.event_time;
        control_sr_events = control_sr_rows.event_time;

        % Insert Events into EEG Dataset
        % MW Onset Events
        EEG = insert_event(EEG, mw_onset_events, 'MW_onset', mw_rows.key);

        % MW Offset Events
        EEG = insert_event(EEG, mw_offset_events, 'MW_offset');

        % Self-Report Events
        EEG = insert_event(EEG, self_report_events, 'self_report', sr_rows.key);

        % Control Onset Events
        EEG = insert_event(EEG, control_onset_events, 'control_onset', control_onset_rows.key);

        % control sr Events
        EEG = insert_event(EEG, control_sr_events, 'control_sr', control_sr_rows.key);

        % Save the EEG Dataset with Inserted Events
        pop_saveset(EEG, 'filename', EEG.setname, 'filepath', EEG.filepath, 'savemode', 'onefile');
    end
end


% Helper Function to Insert Events
function EEG = insert_event(EEG, event_times, event_type, keys)
%INSERT_EVENT Insert custom events into EEG.event structure.
%
% INPUT:
%   EEG         - EEGLAB EEG structure
%   event_times - Vector of event latencies (in samples)
%   event_type  - String or cell array of event types
%
% OUTPUT:
%   EEG         - Updated EEG structure with appended events
    
    has_keys = nargin >= 4 && ~isempty(keys);

    % Insert each event
    for i = 1:numel(event_times)
        latency = round(event_times(i));
        event = struct( ...
            'type', event_type, ...
            'latency', latency, ...
            'urevent', 99, ...
            'edftype', 0 ...
        );
        EEG.event(end+1) = event;

        if has_keys
            key = keys{i};
            event = struct( ...
                'type', key, ...
                'latency', latency, ...
                'urevent', 99, ...
                'edftype', 0 ...
            );
            EEG.event(end+1) = event;
        end
    end
end