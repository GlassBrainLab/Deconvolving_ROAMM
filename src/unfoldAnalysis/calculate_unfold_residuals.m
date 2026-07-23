function calculate_unfold_residuals(data_path, unfold_output_subdir, unfolded_filename_suffix)
% Function to calculate Unfold residuals by subtracting the Unfold model prediction from the original EEG data
%
% Inputs: 
%   data_path: path to the data folder (e.g. '/Users/yourusername/data')
%   unfold_output_subdir: path to the unfold output folder (e.g. 'ICAPruned/unfold_analysis')
%   unfolded_filename_suffix: suffix of the unfolded filename (e.g. '_all_unfolded.set')
%
% This function loads the Uncondensed Unfold model, generates the continuous
% predicted EEG based on that model, and subtracts it from the original
% EEG data. The result is the "Residual EEG" (Induced activity + Noise).
%
% Saves a new file 'sXXX_residuals.set' in the subject's unfold folder.
% The output will be used to calculate statistics of each model and compare models.

    % Setup
    if nargin < 2 || isempty(unfold_output_subdir)
        unfold_output_subdir = 'ICAPruned/unfold_analysis'; 
    end
    if nargin < 3 || isempty(unfolded_filename_suffix)
        unfolded_filename_suffix = '_all_unfolded.set'; 
    end

    % Get Subject List (sXXX folders)
    subject_dirs = dir(fullfile(data_path, 's*'));
    subject_dirs = subject_dirs([subject_dirs.isdir]);
    
    fprintf('Calculating Unfold Residuals for %d subjects\n', length(subject_dirs));
    
    for i = 1:length(subject_dirs)
        subj_id = subject_dirs(i).name;
        fprintf('\nProcessing %s\n', subj_id);
        
        % Define Paths to the Unfold output folder
        subj_unfold_path = fullfile(data_path, subj_id, 'eeg', unfold_output_subdir);
        
        % Find the Raw/Merged EEG file (sXXX_all.set)
        % That file is essentially just the oringinal EEG data with the events inserted
        % It should be in the same folder or the parent 'insert_events' folder
        % or in the unfold output folder
        
        raw_file_struct = dir(fullfile(subj_unfold_path, '*_all.set'));
        % Filter out the _unfolded.set files to find the raw one
        raw_file = '';
        for k=1:length(raw_file_struct)
            if ~contains(raw_file_struct(k).name, 'unfolded')
                raw_file = raw_file_struct(k).name;
                break;
            end
        end
        
        if isempty(raw_file)
            warning('Could not find raw merged file (*_all.set) for %s', subj_id); continue;
        end
        
        % now find the Uncondensed Model file 
        model_file = [subj_id, unfolded_filename_suffix];
        if ~exist(fullfile(subj_unfold_path, model_file), 'file')
            warning('Could not find Unfold model file: %s', model_file); continue;
        end
        
        try
            % Load Data
            fprintf('  Loading Raw EEG: %s\n', raw_file);
            EEG_Raw = pop_loadset('filename', raw_file, 'filepath', subj_unfold_path);
            
            fprintf('  Loading Unfold Model: %s\n', model_file);
            EEG_Model = pop_loadset('filename', model_file, 'filepath', subj_unfold_path);
            
            % Generate Prediction
            fprintf('  Generating Continuous Prediction (this may take a moment)...\n');
            % uf_predictContinuous uses the design matrix in EEG_Model to reconstruct the signal
            EEG_Pred = uf_predictContinuous(EEG_Model);
            
            % --- Validation Check ---
            if size(EEG_Pred.data, 2) ~= size(EEG_Raw.data, 2)
                warning('Sample mismatch! Raw: %d, Pred: %d. Skipping.', size(EEG_Raw.data, 2), size(EEG_Pred.data, 2));
                continue;
            end
            
            % --- Calculate Residuals ---
            fprintf('  Subtracting Model from Raw Data...\n');
            EEG_Res = EEG_Raw; % Copy structure
            EEG_Res.data = EEG_Raw.data - EEG_Pred.data; % The Subtraction
            
            % Update metadata
            EEG_Res.setname = [subj_id, '_residuals'];
            EEG_Res.comments = 'Unfold Residuals: Raw Data minus uf_predictContinuous()';
            
            % --- Verify Variance Reduction (Sanity Check) ---
            var_raw = var(EEG_Raw.data(:));
            var_res = var(EEG_Res.data(:));
            reduction = (1 - (var_res/var_raw)) * 100;
            
            fprintf('  Variance Reduction: %.2f%% (Higher is better)\n', reduction);
            
            if reduction < 0
                warning('Residual variance is HIGHER than raw variance. Model may be overfitting or misaligned.');
            end
            
            % --- Save ---
            save_name = [subj_id, '_residuals.set'];
            fprintf('  Saving: %s\n', save_name);
            pop_saveset(EEG_Res, 'filename', save_name, 'filepath', subj_unfold_path);
            
        catch ME
            warning('Error processing %s: %s', subj_id, ME.message);
        end
    end
    fprintf('\n=== Done. ===\n');
end
