function all_subjects_results = run_all_unfold(formula, saveString, data_path, unfold_output_subdir, merged_subdir, unfolded_filename_suffix, unfold_location, insert_events_subdir)
    % Config
    % data_path = path to data folder. This would be the directory containing subject folders
    % unfold_output_subdir = subdirectory under eeg/ for saving unfold results (uf_designmat output, etc.)
    % merged_subdir = reserved / legacy (not used in pipeline body; kept for API compatibility)
    % unfolded_filename_suffix = suffix for saved uncondensed unfold files - normally '_all_unfolded.set'
    % unfold_location = path to unfold main folder - normally '/Users/lincolnlewisesquerre/Documents/Masters Research/unfold-main'
    % insert_events_subdir = subdirectory under eeg/ where per-run insert-events .set files live and where
    %                        merge_runs reads/writes (MR_s*_r*.set -> s*_all.set). If omitted, defaults to
    %                        unfold_output_subdir (same folder as unfold outputs).
    formula = normalize_formula_string(formula);
    validate_formula_string(formula);
    overwrite_existing_formula_outputs = false;

    this_file_dir = fileparts(mfilename('fullpath'));
    local_unfold_helpers = fullfile(this_file_dir, 'unfoldAnalysis');

    if nargin < 6
        unfolded_filename_suffix = '';
    end
    if isempty(unfolded_filename_suffix)
        unfolded_filename_suffix = build_formula_suffix(formula);
    end

    if nargin < 7
        unfold_location = '';
    end

    if nargin < 8 || isempty(insert_events_subdir)
        if ~isempty(unfold_location) && ~exist(unfold_location, 'dir')
            insert_events_subdir = unfold_location;
            unfold_location = '';
        else
            insert_events_subdir = unfold_output_subdir;
        end
    end

    if ~isempty(unfold_location) && exist(unfold_location, 'dir')
        addpath(unfold_location)
    end
    addpath(local_unfold_helpers)
    init_unfold

    required_event_vars = extract_formula_event_vars(formula);

    % Subject Directories
    subject_dirs = dir(fullfile(data_path, 's*')); % Find directories starting with 's'
    subject_dirs = subject_dirs([subject_dirs.isdir]); % Keep only actual directories
    
    if isempty(subject_dirs)
        error('No subject directories found starting with "s" in %s', data_path);
    end
    
    num_subjects = numel(subject_dirs);
    fprintf('Found %d potential subject directories.\n', num_subjects);

    existing_formula_output_count = count_existing_formula_outputs(subject_dirs, data_path, unfold_output_subdir, unfolded_filename_suffix);
    if existing_formula_output_count > 0
        prompt = sprintf(['Detected %d existing unfold output file(s) for formula "%s". ' ...
            'Do you want to overwrite them with newly generated files? [y/N]: '], ...
            existing_formula_output_count, formula);
        user_choice = strtrim(lower(input(prompt, 's')));
        overwrite_existing_formula_outputs = any(strcmp(user_choice, {'y', 'yes'}));
        if overwrite_existing_formula_outputs
            fprintf('Overwrite enabled for existing unfold outputs matching this formula.\n');
        else
            fprintf('Keeping existing unfold outputs. Cached files will be reused when available.\n');
        end
    end
    
    % Init Results Structure
    % Pre-allocate for slightly better performance, initialize fields
    all_subjects_results = repmat(struct( ...
        'subject_id', [], 'time', [], 'y_mw', [], 'y_nomw', [], ...
        'predictor_names', [], 'beta_dc', []), 1, num_subjects);
    
    % Each subject
    for i = 1:num_subjects %skipping the ones that are already done 
        subject_id = subject_dirs(i).name;
        fprintf('\n--- Processing Subject %d/%d: %s ---\n', i, num_subjects, subject_id);

        if strcmp(subject_id, 's10052')
            warning('Skipping subject %s due to unstable/unconverged unfold fitting observed previously.', subject_id);
            all_subjects_results(i).subject_id = sprintf('%s_SKIPPED_UNSTABLE', subject_id);
            continue;
        end
        
        % Path Definitions
        subject_base_path = fullfile(data_path, subject_id);
        subject_eeg_path = fullfile(subject_base_path, 'eeg');
        subject_unfold_path = fullfile(subject_eeg_path, unfold_output_subdir);
        subject_insert_path = fullfile(subject_eeg_path, insert_events_subdir);
        
        % Make sure paths exist
        if ~exist(subject_eeg_path, 'dir')
            warning('EEG path not found for subject %s, skipping: %s', subject_id, subject_eeg_path);
            all_subjects_results(i).subject_id = sprintf('%s_SKIPPED', subject_id); % Mark as skipped
            continue; % Skip to the next subject
        end
         if ~exist(subject_unfold_path, 'dir')
             mkdir(subject_unfold_path); % Create unfold analysis directory if needed
             fprintf('Created directory: %s\n', subject_unfold_path);
         end
         if ~exist(subject_insert_path, 'dir')
             mkdir(subject_insert_path); % insert-events + merge_runs location
             fprintf('Created directory: %s\n', subject_insert_path);
         end
         
         mr_pattern = fullfile(subject_insert_path, 'MR_s*_r*.set');
         mr_files = dir(mr_pattern);
         insert_cache_stale = false;
         if ~isempty(mr_files)
            insert_cache_stale = sets_missing_predictors(subject_insert_path, mr_files, required_event_vars);
         end
         % if isempty(mr_files) || insert_cache_stale
         %    if isempty(mr_files)
         %        fprintf('No per-run insert .set files in %s. Running insert_events...\n', subject_insert_path);
         %    else
         %        fprintf('Per-run insert-events cache is missing required predictors (%s). Rebuilding...\n', strjoin(required_event_vars, ', '));
         %    end
         %    try
         %        insert_events_unfold_temp(subject_eeg_path, required_event_vars, insert_events_subdir);
         %    catch ME
         %        warning('Error during insert_events_unfold_temp for subject %s: %s. Skipping subject.', subject_id, ME.message);
         %        all_subjects_results(i).subject_id = sprintf('%s_ERROR_INSERT', subject_id); % Mark error
         %        continue; % Skip to the next subject
         %    end
         % else
         %     fprintf('Insert-events runs found (%d file(s)). Continuing...\n', numel(mr_files));
         % end
         % 
         try
             insert_events_unfold_temp(subject_eeg_path, required_event_vars, insert_events_subdir);
         catch ME
             warning('Error during insert_events_unfold_temp for subject %s: %s. Skipping subject.', subject_id, ME.message);
             all_subjects_results(i).subject_id = sprintf('%s_ERROR_INSERT', subject_id); % Mark error
             continue; % Skip to the next subject
         end 
         merged_pattern = fullfile(subject_insert_path, 's*_all.set');
         merged_files = dir(merged_pattern);
         merged_cache_stale = false;
         if ~isempty(merged_files)
            merged_cache_stale = sets_missing_predictors(subject_insert_path, merged_files, required_event_vars);
         end
         if isempty(merged_files) || merged_cache_stale
            if isempty(merged_files)
                fprintf('No merged s*_all.set in %s. Running merge_runs...\n', subject_insert_path);
            else
                fprintf('Merged cache is missing required predictors (%s). Rebuilding...\n', strjoin(required_event_vars, ', '));
            end
            try
               merge_runs(subject_insert_path);
            catch ME
                warning('Error during merge_runs for subject %s: %s. Skipping subject.', subject_id, ME.message);
                all_subjects_results(i).subject_id = sprintf('%s_ERROR_MERGE', subject_id); % Mark error
                continue; % Skip to the next subject
            end
         else 
             fprintf('Merged file already exists. Continuing...\n');
         end 

        % Load Merged Data
        file_pattern = 's*_all.set';
        fprintf('Loading merged set from: %s\n', subject_insert_path);
        merge_search_path = fullfile(subject_insert_path, file_pattern);

        % Use dir to find all files matching the pattern
        matching_merge_files = dir(merge_search_path);
        if isempty(matching_merge_files)
            fprintf('No merged s*_all.set in %s. Skipping subject.\n', subject_insert_path);
            continue;
        else
            try
                subject_all = pop_loadset('filename', matching_merge_files(1).name, 'filepath', subject_insert_path);
            catch ME
                warning('Error loading merged set for subject %s: %s. Skipping subject.', subject_id, ME.message);
                all_subjects_results(i).subject_id = sprintf('%s_ERROR_LOAD', subject_id); % Mark error
                continue; % Skip to the next subject
            end
        end
        unfolded_savename = [subject_id, unfolded_filename_suffix];
        cached_unfold_file = fullfile(subject_unfold_path, unfolded_savename);
        should_run_unfold = overwrite_existing_formula_outputs || ~exist(cached_unfold_file, 'file');

        if should_run_unfold
            % Unfold Analysis
            if ~isempty(dir(fullfile(subject_unfold_path, '*.set')))
                fprintf('Cached unfold file %s not found; running unfold analysis for %s...\n', unfolded_savename, subject_id);
            else
                fprintf('Running unfold analysis for %s...\n', subject_id);
            end
            try
                % Create Design Matrix
                subject_all_unfold = uf_designmat(subject_all, 'eventtypes', {'FS'}, 'formula', formula); 
                % Time-expand Design Matrix
                % Make sure timelimits are appropriate for your analysis
                subject_all_unfold = uf_timeexpandDesignmat(subject_all_unfold, 'timelimits', [-0.31 0.8]); 
                % Exclude artifact periods 
                subject_all_unfold  = exclude_artifacts(subject_all_unfold);

                % Skip subjects with invalid design matrices to avoid futile long fits.
                if isfield(subject_all_unfold.unfold, 'Xdc') && any(isnan(subject_all_unfold.unfold.Xdc(:)))
                    warning('Subject %s has NaN values in unfold.Xdc. Skipping subject before uf_glmfit.', subject_id);
                    all_subjects_results(i).subject_id = sprintf('%s_ERROR_UNFOLD_NAN', subject_id);
                    continue;
                end

                % Fit 
                cfg = [];
                cfg.method = 'lsmr';
                cfg.lsmriterations = 1000;
                subject_all_unfold = uf_glmfit(subject_all_unfold,cfg);
                
                % Condense Results
                subject_all_unfold_condensed = uf_condense(subject_all_unfold);
            catch ME
                 warning('Error during unfold analysis steps for subject %s: %s. Skipping subject.', subject_id, ME.message);
                 all_subjects_results(i).subject_id = sprintf('%s_ERROR_UNFOLD', subject_id); % Mark error
                 continue; % Skip to the next subject
            end
        else
            fprintf('Unfold output already exists. Loading cached results for %s...\n', subject_id);

            try
                subject_all_unfold = pop_loadset('filename', unfolded_savename, 'filepath', subject_unfold_path);
                subject_all_unfold_condensed = uf_condense(subject_all_unfold);
            catch ME
                warning('Error loading cached unfold set for subject %s: %s. Skipping subject.', subject_id, ME.message);
                all_subjects_results(i).subject_id = sprintf('%s_ERROR_UNFOLD_CACHE', subject_id);
                continue;
            end

        end

        % Save uncondensed unfold data
        unfolded_savename = [subject_id, unfolded_filename_suffix];
        unfolded_savepath = subject_unfold_path; % Save in the main unfold analysis directory
        if should_run_unfold
            fprintf('Saving uncondensed unfold results to: %s\n', fullfile(unfolded_savepath, unfolded_savename));
            try
                pop_saveset(subject_all_unfold, 'filename', unfolded_savename, 'filepath', unfolded_savepath);
            catch ME
                 warning('Error saving uncondensed unfold set for subject %s: %s.', subject_id, ME.message);
                 % Continue processing even if saving fails, but log the issue.
                 all_subjects_results(i).subject_id = sprintf('%s_WARN_SAVE', subject_id); 
            end
        else
            fprintf('Skipping save for %s to preserve existing unfold output.\n', subject_id);
        end

        % Extract Betas and Calculate Conditions
        fprintf('Extracting betas and calculating y_mw/y_nomw for %s...\n', subject_id);
        try
            betas = subject_all_unfold_condensed.unfold.beta_dc; % Get beta coefficients (channels x time x predictors)
            time_vector = subject_all_unfold_condensed.times;     % Get time vector
            predictor_names = get_predictor_names(subject_all_unfold_condensed);
            idx_intercept = find(strcmpi(predictor_names, '(Intercept)') | strcmpi(predictor_names, 'Intercept'), 1);
            idx_is_mw = find(strcmpi(predictor_names, 'is_mw'), 1);

            if isempty(idx_intercept)
                idx_intercept = 1;
            end

            intercept_beta = betas(:, :, idx_intercept);
            y_nomw_calc = intercept_beta;
            y_mw_calc = intercept_beta;

            model_vars = extract_formula_event_vars(formula);
            model_vars = model_vars(~strcmp(model_vars, 'is_mw'));
            nomw_excluded_vars = {'dt_onset'};

            for var_idx = 1:numel(model_vars)
                var_name = model_vars{var_idx};
                var_effect = get_variable_effect_at_median(subject_all_unfold, var_name);
                if isempty(var_effect)
                    continue;
                end

                y_mw_calc = y_mw_calc + var_effect;
                if ~ismember(var_name, nomw_excluded_vars)
                    y_nomw_calc = y_nomw_calc + var_effect;
                end
            end

            if ~isempty(idx_is_mw)
                y_mw_calc = y_mw_calc + betas(:, :, idx_is_mw);
            end
            
            % Store Results for current subject
            all_subjects_results(i).subject_id = subject_id;
            all_subjects_results(i).time = time_vector;
            all_subjects_results(i).y_mw = y_mw_calc;     % Store the calculated MW condition ERPs
            all_subjects_results(i).y_nomw = y_nomw_calc; % Store the calculated no-MW condition ERPs
            % Per-predictor condensed betas (channels x time x predictor); names align with dim 3
            all_subjects_results(i).predictor_names = predictor_names;
            all_subjects_results(i).beta_dc = betas;

            fprintf('Successfully processed and stored results for %s.\n', subject_id);
            
        catch ME
            warning('Error during beta extraction/calculation for subject %s: %s. Skipping results storage for this subject.', subject_id, ME.message);
            if isempty(all_subjects_results(i).subject_id) % Avoid overwriting previous error messages
                 all_subjects_results(i).subject_id = sprintf('%s_ERROR_CALC', subject_id); % Mark error
            end
             continue; % Skip storing results if calculation failed
        end
        
    end % subject loop end

    % Remove entries that were skipped or had errors

    save(saveString, 'all_subjects_results');
    if isempty(all_subjects_results)
        warning('No subjects were processed successfully.');
    else
        fprintf('\n--- Processing Complete. Results stored for %d subjects. ---\n', numel(all_subjects_results));
    end
    
end % EOF

function required_event_vars = extract_formula_event_vars(formula)
    rhs = regexprep(formula, '^\s*y\s*~\s*', '');
    tokens = regexp(rhs, '[A-Za-z]\w*', 'match');

    excluded_tokens = {'y', 'spl', 'cat', '1'};
    required_event_vars = {};

    for i = 1:numel(tokens)
        token = tokens{i};
        if ismember(token, excluded_tokens)
            continue;
        end
        if ~ismember(token, required_event_vars)
            required_event_vars{end+1} = token; 
        end
    end
end

function missing_predictors = sets_missing_predictors(base_path, file_structs, required_event_vars)
    missing_predictors = false;

    if isempty(required_event_vars) || isempty(file_structs)
        return;
    end

    try
        EEG = pop_loadset('filename', file_structs(1).name, 'filepath', base_path);
    catch ME
        warning('Could not inspect cached set %s: %s. Treating cache as stale.', file_structs(1).name, ME.message);
        missing_predictors = true;
        return;
    end

    if isempty(EEG.event)
        missing_predictors = true;
        return;
    end

    event_fields = fieldnames(EEG.event);
    missing_predictors = ~all(ismember(required_event_vars, event_fields));
end

function existing_formula_output_count = count_existing_formula_outputs(subject_dirs, data_path, unfold_output_subdir, unfolded_filename_suffix)
    existing_formula_output_count = 0;

    for subject_idx = 1:numel(subject_dirs)
        subject_id = subject_dirs(subject_idx).name;
        subject_output_path = fullfile(data_path, subject_id, 'eeg', unfold_output_subdir);
        if ~exist(subject_output_path, 'dir')
            continue;
        end

        output_file = fullfile(subject_output_path, [subject_id, unfolded_filename_suffix]);
        if exist(output_file, 'file')
            existing_formula_output_count = existing_formula_output_count + 1;
        end
    end
end

function unfolded_filename_suffix = build_formula_suffix(formula)
    rhs = regexprep(formula, '^\s*y\s*~\s*', '');
    readable = lower(rhs);
    readable = regexprep(readable, '\s+', '');
    readable = strrep(readable, '+', '_plus_');
    readable = strrep(readable, '*', '_x_');
    readable = strrep(readable, ',', '_');
    readable = strrep(readable, '(', '_');
    readable = strrep(readable, ')', '_');
    readable = regexprep(readable, '[^a-z0-9_]', '_');
    readable = regexprep(readable, '_+', '_');
    readable = regexprep(readable, '^_|_$', '');

    if isempty(readable)
        readable = 'model';
    end

    max_len = 60;
    if strlength(readable) > max_len
        readable = extractBefore(readable, max_len + 1);
    end

    unfolded_filename_suffix = ['_all_unfolded_', char(readable), '.set'];
end

function formula = normalize_formula_string(formula)
    formula = strtrim(formula);
    formula = regexprep(formula, '\s+', ' ');
    formula = regexprep(formula, '\+\s*\+', '+');
    formula = regexprep(formula, '~\s*\+', '~');
end

function validate_formula_string(formula)
    if isempty(regexp(formula, '^\s*y\s*~', 'once'))
        error('Invalid unfold formula "%s". Expected formula to start with "y ~ ...".', formula);
    end

    n_open = count(formula, '(');
    n_close = count(formula, ')');
    if n_open ~= n_close
        error('Invalid unfold formula "%s". Unbalanced parentheses detected.', formula);
    end
end

function predictor_names = get_predictor_names(subject_all_unfold_condensed)
    predictor_names = {};

    if isfield(subject_all_unfold_condensed, 'unfold') && isfield(subject_all_unfold_condensed.unfold, 'cols')
        predictor_names = subject_all_unfold_condensed.unfold.cols;
    elseif isfield(subject_all_unfold_condensed, 'unfold') && isfield(subject_all_unfold_condensed.unfold, 'colnames')
        predictor_names = subject_all_unfold_condensed.unfold.colnames;
    end

    if isstring(predictor_names)
        predictor_names = cellstr(predictor_names);
    end
end

function var_effect = get_variable_effect_at_median(subject_all_unfold, variable_name)
    var_effect = [];

    try
        fs_events = subject_all_unfold.event(strcmp({subject_all_unfold.event.type}, 'FS'));
        if isempty(fs_events) || ~isfield(fs_events, variable_name)
            return;
        end

        values = [fs_events.(variable_name)];
        values = values(~isnan(values));
        if isempty(values)
            return;
        end

        median_value = median(values);
        pred = uf_predictContinuous(uf_condense(subject_all_unfold), 'predictAt', {{variable_name, median_value}});
        if isfield(pred, 'beta') && ~isempty(pred.beta)
            var_effect = pred.beta(:, :, end);
        end
    catch
        % If the variable is not modeled as continuous in the current formula,
        % we skip adding an effect rather than failing the whole subject.
        var_effect = [];
    end
end
