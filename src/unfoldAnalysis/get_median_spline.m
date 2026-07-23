function median_spline = get_median_spline(subject_unfolded, variable_prefix)
% GET_MEDIAN_SPLINE - Calculates the predicted ERP response at the
% median value of a continuous variable from eye-tracking data.
%
% This function finds all run-specific eye-tracking files. If the variable
% is 'duration', it reads from Fixation.csv files. For all other variables,
% it reads from Saccade.csv files. It then calculates the median of the
% specified variable and uses Unfold's uf_predictContinuous function to
% generate the predicted ERP waveform at that median value.
%
% Inputs:
%   subject_unfolded - An Unfold structure for a single subject after model fitting.
%   variable_prefix  - String name of the variable (e.g., 'ampDeg', 'duration').
%
% Outputs:
%   median_spline    - The predicted ERP data structure from uf_predictContinuous.

    % --- Input Validation ---
    if ~isfield(subject_unfolded, 'filepath') || isempty(subject_unfolded.filepath)
        error('The input structure "subject_unfolded" must have a non-empty "filepath" field.');
    end
    
    fprintf('--- Starting median prediction for variable: %s ---\n', variable_prefix);
    
    % --- 1. Navigate to the subject's main data directory ---
    subject_base_path = fileparts(fileparts(subject_unfolded.filepath));
    eye_data_path = fullfile(subject_base_path, 'eye');
    
    % --- 2. Find all run-specific data folders ---
    run_dirs = dir(fullfile(eye_data_path, '*_data'));
    run_dirs = run_dirs([run_dirs.isdir]);
    
    if isempty(run_dirs)
        warning('No run data folders (ending in "_data") found in: %s', eye_data_path);
        median_spline = [];
        return;
    end
    
    % --- 3. Loop through runs, find relevant files, and aggregate data ---
    all_variable_values = [];
    fprintf('Found %d run directories. Searching for eye-tracking files...\n', numel(run_dirs));
    
    for i = 1:numel(run_dirs)
        current_run_path = fullfile(run_dirs(i).folder, run_dirs(i).name);
        
        % *** MODIFICATION: Conditionally choose which file to load ***
        if strcmp(variable_prefix, 'duration')
            % If the variable is 'duration', look for the Fixation file.
            file_pattern = '*_Fixation.csv';
            file_type_for_messages = 'Fixation';
        else
            % For any other variable, look for the Saccade file.
            file_pattern = '*_Saccade.csv';
            file_type_for_messages = 'Saccade';
        end
        
        % Find the appropriate file based on the pattern set above
        file_info = dir(fullfile(current_run_path, file_pattern));
        
        if isempty(file_info)
            warning('No %s.csv file found in: %s. Skipping this run.', file_type_for_messages, current_run_path);
            continue;
        end
        
        % Read the data table (either fixation or saccade)
        data_table = readtable(fullfile(file_info.folder, file_info.name));
        
        % Check if the requested variable exists as a column in the table
        if ismember(variable_prefix, data_table.Properties.VariableNames)
            % Extract the column data and append it to our master list
            current_values = data_table.(variable_prefix);
            all_variable_values = [all_variable_values; current_values]; %#ok<AGROW>
        else
            warning('Column "%s" not found in %s file: %s. Skipping.', variable_prefix, file_type_for_messages, file_info.name);
        end
    end
    
    % --- 4. Calculate the median value ---
    if isempty(all_variable_values)
        error('Could not extract any "%s" data from any files. Cannot calculate median.', variable_prefix);
    end
    
    median_value = median(all_variable_values, 'omitnan');
    fprintf('Calculated median value for "%s" across all runs: %.4f\n', variable_prefix, median_value);
    
    % --- 5. Use uf_predictContinuous to get the ERP response at the median ---
    fprintf('Calling uf_predictContinuous with median value...\n');
    median_spline = uf_predictContinuous(uf_condense(subject_unfolded), 'predictAt', {{variable_prefix, median_value}});
    
    fprintf('--- Median spline prediction complete. ---\n');
  
end