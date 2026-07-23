function combine_across_participants(base_data_path, saveString)
% COMBINE_ACROSS_PARTICIPANTS - Finds, loads, and processes individual subject
% .set files to create a combined results structure.
%
% This function scans a base data directory for subject folders (expected to
% start with 's'), finds specific 'unfolded' result files for each,
% checks for necessary directory structures, extracts and calculates ERP
% data, and saves a consolidated summary to a .mat file.
%
% This script requires the 'unfold' toolbox to be in the MATLAB path to use
% functions like `uf_condense`.
%
% Usage:
%   base_path = '/Volumes/brainlab/Mindless Reading/Data';
%   output_file = 'all_subjects_mindless_reading_results.mat';
%   combine_across_participants(base_path, output_file);
%
% Inputs:
%   base_data_path - String. The absolute path to the main data directory 
%                    containing all subject folders (e.g., '/path/to/Data').
%   saveString     - String. The name of the .mat file to save the final 
%                    results structure (e.g., 'group_results.mat').

    % --- Initial Setup ---
    fprintf('--- Starting Data Combination Process ---\n');
    
    % Ensure the unfold toolbox is available
    if ~exist('uf_condense', 'file')
        error('The "unfold" toolbox is not in the MATLAB path. Please add it before running this script.');
    end
    
    % --- Find Subject Directories ---
    % Look for all directories within the base_data_path that start with 's'
    subject_dirs = dir(fullfile(base_data_path, 's*'));
    subject_dirs = subject_dirs([subject_dirs.isdir]); % Keep only directories
    
    if isempty(subject_dirs)
        error('No subject directories found starting with "s" in the specified path: %s', base_data_path);
    end
    
    num_subjects = numel(subject_dirs);
    fprintf('Found %d potential subject directories.\n', num_subjects);
    
    % --- Initialize Results Structure ---
    all_subjects_results = [];
    processed_subject_count = 0;
    
    % --- Loop Through Each Subject ---
    for i = 1:num_subjects
        % The subject ID is the name of the folder (e.g., 's10123')
        subject_id = subject_dirs(i).name;
        fprintf('\n--- Processing Subject %d/%d: %s ---\n', i, num_subjects, subject_id);
        
        % --- Construct Paths and Check for Existence ---
        ica_pruned_path = fullfile(base_data_path, subject_id, 'eeg');
        unfold_analysis_path = fullfile(ica_pruned_path, 'unfold_analysis');
        unfolded_filename = sprintf('%s.set', subject_id);
        unfolded_filepath = fullfile(unfold_analysis_path, unfolded_filename);
        
        % Check if the required directories and file exist before proceeding
        if ~exist(ica_pruned_path, 'dir')
            warning('Directory not found, skipping subject %s: %s', subject_id, ica_pruned_path);
            continue; % Skip to the next subject
        end
        
        if ~exist(unfold_analysis_path, 'dir')
            warning('Directory not found, skipping subject %s: %s', subject_id, unfold_analysis_path);
            continue; % Skip to the next subject
        end
        
        if ~exist(unfolded_filepath, 'file')
            warning('Unfolded .set file not found, skipping subject %s: %s', subject_id, unfolded_filepath);
            continue; % Skip to the next subject
        end
        
        % --- Load Data and Process ---
        try
            % Load the uncondensed unfold dataset for the subject
            fprintf('Loading file: %s\n', unfolded_filepath);
            EEG = pop_loadset('filename', unfolded_filename, 'filepath', unfold_analysis_path);
            
            % Condense the data to get beta coefficients
            fprintf('Condensing unfold data...\n');
            EEG_condensed = EEG.unfold;
            
            % --- Extract Betas and Calculate Conditions ---
            % This section replicates the logic from your analysis script to
            % calculate the ERPs for your conditions of interest.
            fprintf('Extracting betas and calculating conditions...\n');
            
            betas = EEG_condensed.beta_dc; % Get beta coefficients (channels x time x predictors)
            time_vector = EEG_condensed.times;   % Get time vector
            predictor_names = EEG_condensed.colnames; % Get predictor names
            
            % Find the indices for the predictors dynamically. This is more robust
            % than using fixed indices. have to change soon but most likely
            % wont be a problem 
            idx_intercept = 1;
            idx_is_mw = 2;
            % For the spline predictor, we find the one closest to the mean
            % 1. Get all 'amp_deg' values from the relevant events in the model.
            % The event structure contains the raw values for the continuous predictor.
            if ~isfield(EEG.event, 'ampDeg')
                error('The "amp_deg" field was not found in EEG.event. Cannot calculate median.');
            end
            

            


            % Check that all necessary predictors were found
            if isempty(idx_intercept) || isempty(idx_is_mw) 
                error('Could not find all required predictors (Intercept, is_mw, amp_deg_spl) in the model for subject %s.', subject_id);
            end

            amp_deg_beta   = get_median_spline(EEG, 'ampDeg');
            % Extract the beta values for each predictor
            intercept_beta = amp_deg_beta.beta(:, :, idx_intercept);
            is_mw_beta     = amp_deg_beta.beta(:,:, idx_is_mw);
            
            
            % Calculate predicted ERPs for your two main conditions
            % y_noMW = Intercept + Effect_of_amp_deg
            y_nomw_calc = intercept_beta + amp_deg_beta.beta(:,:,end);
            
            % y_MW = Intercept + Effect_of_amp_deg + Effect_of_is_mw
            y_mw_calc = intercept_beta + amp_deg_beta.beta(:,:,end) + is_mw_beta;
            
            % --- Store Results for Current Subject ---
            current_subject_results.subject_id = subject_id;
            current_subject_results.time = time_vector;
            current_subject_results.y_mw = y_mw_calc;
            current_subject_results.y_nomw = y_nomw_calc;
            current_subject_results.intercept = intercept_beta;
            current_subject_results.amp_deg_beta = amp_deg_beta.beta(:,:,end);
            current_subject_results.mw = is_mw_beta;
            
            % Append the current subject's data to the main results array
            all_subjects_results = [all_subjects_results, current_subject_results];
            processed_subject_count = processed_subject_count + 1;
            
            fprintf('Successfully processed and stored results for %s.\n', subject_id);
            
        catch ME
            % Catch any errors during loading or processing
            warning('An error occurred while processing subject %s: %s. Skipping.', subject_id, ME.message);
            % You can inspect ME for more details on the error
            for k=1:length(ME.stack)
                disp(ME.stack(k));
            end
            continue;
        end
        
    end % --- End of Subject Loop ---
    
    % --- Finalize and Save ---
    if processed_subject_count > 0
        fprintf('\n--- Processing Complete ---\n');
        fprintf('Successfully processed %d out of %d subjects.\n', processed_subject_count, num_subjects);
        fprintf('Saving combined results to: %s\n', saveString);
        save(saveString, 'all_subjects_results');
        fprintf('File saved successfully.\n');
    else
        warning('No subjects were processed successfully. No output file was saved.');
    end

end % --- End of Function ---