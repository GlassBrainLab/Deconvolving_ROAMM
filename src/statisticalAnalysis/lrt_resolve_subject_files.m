function files = lrt_resolve_subject_files(data_path, subject_id, cfg)
%LRT_RESOLVE_SUBJECT_FILES  Locate continuous EEG and unfold model .set paths.
%
%   Uses explicit filename patterns from cfg when files exist; otherwise falls
%   back to searching unfold_analysis for *unfolded* files matching tokens.

    eeg_root = fullfile(data_path, subject_id, 'eeg');
    files.continuous = fullfile(eeg_root, cfg.continuous_subdir, sprintf(cfg.continuous_pattern, subject_id));
    files.base_model = fullfile(eeg_root, cfg.unfold_subdir, sprintf(cfg.base_model_pattern, subject_id));
    files.complex_model = fullfile(eeg_root, cfg.unfold_subdir, sprintf(cfg.complex_model_pattern, subject_id));

    if ~exist(files.continuous, 'file')
        alt = fullfile(eeg_root, cfg.unfold_subdir, sprintf(cfg.continuous_pattern, subject_id));
        if exist(alt, 'file')
            files.continuous = alt;
        end
    end

    unfold_dir = fullfile(eeg_root, cfg.unfold_subdir);
    if ~exist(files.base_model, 'file')
        files.base_model = lrt_find_by_tokens(unfold_dir, cfg.base_search_tokens, subject_id);
    end
    if ~exist(files.complex_model, 'file')
        files.complex_model = lrt_find_by_tokens(unfold_dir, cfg.complex_search_tokens, subject_id);
    end
end

function fpath = lrt_find_by_tokens(folder, tokens, subject_id)
    fpath = '';
    if ~exist(folder, 'dir')
        return;
    end

    listing = dir(fullfile(folder, '*.set'));
    for k = 1:numel(listing)
        name = listing(k).name;
        if ~contains(name, 'unfolded', 'IgnoreCase', true)
            continue;
        end
        if ~contains(name, subject_id(2:end), 'IgnoreCase', true) && ~contains(name, subject_id, 'IgnoreCase', true)
            continue;
        end
        if all(contains(name, tokens, 'IgnoreCase', true))
            fpath = fullfile(folder, name);
            return;
        end
    end
end
