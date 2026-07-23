function EEG_after_exclusion = exclude_artifacts(EEG)
% exclude_artifacts - Identifies and marks periods for exclusion in continuous EEG data.
%
% This function is designed to work with concatenated EEG datasets containing
% multiple runs. It identifies three types of periods to exclude from
% subsequent unfold analysis:
%   1. The time before the very first task start ('condition 1').
%   2. The time between a self-report and the start of the next reading page.
%   3. The 2-second interval immediately preceding each self-report.
%   4. The entire duration of comprehension questions at the end of each run.
%
% INPUT:
%   EEG (struct): An EEGLAB data structure with a populated .event field.
%
% OUTPUT:
%   EEG_after_exclusion (struct): A new EEG structure where the specified
%       periods have been marked for exclusion in the unfold.X design matrix.

% --- 1. Identify Latencies of All Relevant Event Types ---
disp('Identifying event latencies for artifact exclusion...');
all_types = {EEG.event.type};
all_latencies = [EEG.event.latency];

% Find latencies for each specific event type
task_start_latencies = all_latencies(strcmp(all_types, 'condition 1'));
self_report_latencies = all_latencies(strcmp(all_types, 'self_report'));
page_start_latencies = all_latencies(strcmp(all_types, 'condition 10'));
question_latencies = all_latencies(strcmp(all_types, 'condition 5'));
boundary_latencies = all_latencies(strcmp(all_types, 'boundary'));

% Initialize the matrix to store [start, end] sample points for exclusion
exclude_periods = [];

% --- Criterion 1: Exclude anything before the very FIRST task start ---
% With concatenated data, we only care about the time before the first run.
if ~isempty(task_start_latencies)
    first_task_start = min(task_start_latencies);
    if first_task_start > 1
        exclude_periods(end+1, :) = [1, first_task_start - 1];
        fprintf('Marking period before first task start: samples [1, %d]\n', first_task_start - 1);
    end
else
    warning('Could not find any "condition 1" events. Cannot exclude time before task start.');
end

% --- Loop through each self-report to handle criteria 2 and 3 ---
for i = 1:length(self_report_latencies)
    current_report_latency = self_report_latencies(i);

    % --- Criterion 2: Exclude time between self-report and the next page start ---
    % Find the first 'condition 10' event that occurs AFTER the current self-report
    next_page_start_idx = find(page_start_latencies > current_report_latency, 1, 'first');

    if ~isempty(next_page_start_idx)
        next_page_start_latency = page_start_latencies(next_page_start_idx);
        exclude_periods(end+1, :) = [current_report_latency, next_page_start_latency];
        fprintf('Marking self-report to page-start period: samples [%d, %d]\n', current_report_latency, next_page_start_latency);
    else
        % If no next page, this might be the end of a run. Find the next boundary or task_start
        next_boundary_idx = find(boundary_latencies > current_report_latency, 1, 'first');
        next_task_start_idx = find(task_start_latencies > current_report_latency, 1, 'first');
        
        end_latency = EEG.pnts; % Default to end of file
        if ~isempty(next_boundary_idx)
            end_latency = boundary_latencies(next_boundary_idx);
        elseif ~isempty(next_task_start_idx)
            end_latency = task_start_latencies(next_task_start_idx);
        end
        exclude_periods(end+1, :) = [current_report_latency, end_latency];
        fprintf('No subsequent page start found; marking period until next run/boundary: samples [%d, %d]\n', current_report_latency, end_latency);
    end

    % --- Criterion 3: Exclude the 2 seconds prior to the self-report ---
    two_seconds_in_samples = 2 * EEG.srate;
    start_exclusion = current_report_latency - two_seconds_in_samples;
    
    if start_exclusion < 1, start_exclusion = 1; end % Ensure start doesn't go below 1
    
    exclude_periods(end+1, :) = [start_exclusion, current_report_latency];
    fprintf('Marking 2-sec pre-self-report period: samples [%d, %d]\n', start_exclusion, current_report_latency);
end

% --- Criterion 4: Exclude entire comprehension question periods ---
% These periods typically start with the first 'condition 5' and end at the next run boundary or new task start.
if ~isempty(question_latencies)
    % Combine task starts and boundaries to serve as end-points for question periods
    run_delimiters = sort([task_start_latencies, boundary_latencies, EEG.pnts]);

    for i = 1:length(question_latencies)
        current_question_latency = question_latencies(i);
        
        % Check if this is the start of a new block of questions
        % (i.e., it's the first question, or the previous event was not a question)
        if i == 1 || (question_latencies(i-1) < current_question_latency - (1 * EEG.srate)) % Heuristic to detect gaps
            
            % Find the end of this question block
            end_of_block_latency = find(run_delimiters > current_question_latency, 1, 'first');
            if ~isempty(end_of_block_latency)
                end_latency = run_delimiters(end_of_block_latency);
                exclude_periods(end+1, :) = [current_question_latency, end_latency];
                fprintf('Marking comprehension question period: samples [%d, %d]\n', current_question_latency, end_latency);
            end
        end
    end
end


% --- 5. Call the Unfold Function with the combined exclusion matrix ---
if ~isempty(exclude_periods)
    % Remove duplicate or overlapping periods for efficiency
    exclude_periods = sortrows(exclude_periods);
    % Optional: code to merge overlapping intervals can be added here if needed
    
    fprintf('\nTotal of %d periods marked for exclusion.\n', size(exclude_periods, 1));
    
    % Prepare the configuration structure as per the documentation
    cfg = [];
    cfg.winrej = exclude_periods;
    
    % Call the function
    EEG_after_exclusion = uf_continuousArtifactExclude(EEG, cfg);
    
    disp('Artifact exclusion complete. The updated dataset is returned.');
else
    disp('No periods were identified for exclusion.');
    EEG_after_exclusion = EEG; % Return original EEG if no changes were made
end

end