function fs_event_indices = lrt_find_valid_fs_event_indices(EEG)
%LRT_FIND_VALID_FS_EVENT_INDICES  FS fixations inside valid reading-page windows.
%
%   Returns indices into EEG.event for fixation-start ('FS') events that fall
%   after a page-start (type 10) and before the next page-end (30, 40, or 5).
%   Logic matches calculate_alpha_power_epochs.m / run_induced_alpha_analysis.m.

    fs_event_indices = [];

    if isempty(EEG.event)
        return;
    end

    ev_types = {EEG.event.type};
    ev_lats = [EEG.event.latency];

    numeric_types = nan(size(ev_types));
    if isnumeric(EEG.event(1).type)
        numeric_types = [EEG.event.type];
    else
        for k = 1:numel(ev_types)
            val = ev_types{k};
            if ischar(val) || isstring(val)
                val_clean = regexprep(char(val), '[^0-9]', '');
                if ~isempty(val_clean)
                    numeric_types(k) = str2double(val_clean);
                end
            elseif isnumeric(val)
                numeric_types(k) = val;
            end
        end
    end

    page_starts = ev_lats(numeric_types == 10);
    page_ends = ev_lats(numeric_types == 30 | numeric_types == 40 | numeric_types == 5);

    for i = 1:numel(EEG.event)
        if ~strcmp(EEG.event(i).type, 'FS')
            continue;
        end

        lat = EEG.event(i).latency;
        prev_start_idx = find(page_starts < lat, 1, 'last');
        if isempty(prev_start_idx)
            continue;
        end

        ps = page_starts(prev_start_idx);
        next_end_idx = find(page_ends > ps, 1, 'first');
        if isempty(next_end_idx)
            continue;
        end

        if lat < page_ends(next_end_idx)
            fs_event_indices(end+1) = i; %#ok<AGROW>
        end
    end
end
