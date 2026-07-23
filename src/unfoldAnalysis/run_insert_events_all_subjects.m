function run_insert_events_all_subjects(data_path, additional_variables, output_subdir)
% RUN_INSERT_EVENTS_ALL_SUBJECTS - Run insert_events_unfold_temp for every subject.
%
% Saves outputs to Data/<sub_id>/eeg/<output_subdir>/ so existing
% unfold_analysis (or any other prior insert-events output) is not overwritten
% unless you explicitly pass the same folder name.
%
% Usage:
%   addpath(genpath('src/unfoldAnalysis'));
%   run_insert_events_all_subjects('/path/to/Data');
%   run_insert_events_all_subjects('/path/to/Data', {'ampDeg','duration'});
%   run_insert_events_all_subjects('/path/to/Data', {}, 'unfold_analysis_insert_events');
%
% Inputs:
%   data_path            - Root folder containing subject directories sXXXXX.
%   additional_variables - Cell array of event field names (optional; default {}).
%                          insert_events_unfold_temp adds defaults (is_mw, ampDeg, etc.).
%   output_subdir        - Subfolder name under each subject's eeg/ (optional).
%                          Default: 'unfold_analysis_insert_events'

    if nargin < 1 || isempty(data_path)
        error('data_path is required (path to Data folder with s* subject dirs).');
    end
    if nargin < 2 || isempty(additional_variables)
        additional_variables = {};
    end
    if nargin < 3 || isempty(output_subdir)
        output_subdir = 'unfold_analysis_insert_events';
    end

    subject_dirs = dir(fullfile(data_path, 's*'));
    subject_dirs = subject_dirs([subject_dirs.isdir]);

    if isempty(subject_dirs)
        error('No subject directories matching s* in %s', data_path);
    end

    fprintf('Insert-events output subfolder (per subject): %s\n', output_subdir);
    fprintf('Found %d subject directories.\n', numel(subject_dirs));

    for i = 1:numel(subject_dirs)
        subject_id = subject_dirs(i).name;
        subject_eeg_path = fullfile(data_path, subject_id, 'eeg');

        fprintf('\n--- [%d/%d] %s ---\n', i, numel(subject_dirs), subject_id);

        if ~isfolder(subject_eeg_path)
            warning('Skipping %s: missing eeg folder: %s', subject_id, subject_eeg_path);
            continue;
        end

        icap_path = fullfile(subject_eeg_path, 'ICAPruned');
        if ~isfolder(icap_path)
            warning('Skipping %s: missing ICAPruned: %s', subject_id, icap_path);
            continue;
        end

        set_files = dir(fullfile(icap_path, '*.set'));
        if isempty(set_files)
            warning('Skipping %s: no .set files in %s', subject_id, icap_path);
            continue;
        end

        try
            insert_events_unfold_temp(subject_eeg_path, additional_variables, output_subdir);
            fprintf('  OK: wrote %s\n', fullfile(subject_eeg_path, output_subdir));
        catch ME
            warning('insert_events_unfold_temp failed for %s: %s', subject_id, ME.message);
        end
    end

    fprintf('\nDone. Outputs are under each subject: eeg/%s/\n', output_subdir);
end
