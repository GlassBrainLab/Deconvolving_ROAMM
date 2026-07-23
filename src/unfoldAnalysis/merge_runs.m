function merge_runs(path)
    file_list = dir(fullfile(path, 'MR_s*_r*.set'));
    if isempty(file_list)
        error('No MR_s*_r*.set files found in %s', path);
    end

    EEG = pop_loadset(fullfile(path, file_list(1).name));

    for i = 2:numel(file_list)
        EEG_i = check_empty_rows(pop_loadset(fullfile(path, file_list(i).name)));
        EEG = pop_mergeset(EEG, EEG_i, 1);
    end

    id_tokens = regexp(file_list(1).name, '(s\d+)', 'tokens', 'once');
    if isempty(id_tokens)
        [~, id] = fileparts(fileparts(path));
    else
        id = id_tokens{1};
    end

    filename = sprintf('%s_all.set', id);
    pop_saveset(EEG, filename, path);
end

