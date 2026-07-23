function [EEG_ep, n_epochs] = lrt_epoch_continuous_residuals(EEG_cont, fs_event_indices, epoch_win)
%LRT_EPOCH_CONTINUOUS_RESIDUALS  Epoch continuous residual EEG at FS events.
%
%   EEG_cont.data holds continuous residuals (channels x samples).
%   Uses pop_epoch on a temporary copy retaining only valid FS events.

    if isempty(fs_event_indices)
        EEG_ep = [];
        n_epochs = 0;
        return;
    end

    EEG_tmp = EEG_cont;
    EEG_tmp.event = EEG_cont.event(fs_event_indices);

    try
        EEG_ep = pop_epoch(EEG_tmp, {}, epoch_win, 'epochinfo', 'yes', 'verbose', 'off');
    catch ME
        warning('lrt_epoch_continuous_residuals:EpochFailed', ...
            'pop_epoch failed: %s', ME.message);
        EEG_ep = [];
        n_epochs = 0;
        return;
    end

    n_epochs = EEG_ep.trials;
    if n_epochs == 0
        EEG_ep = [];
    end
end
