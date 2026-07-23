function [sse, time_vector] = lrt_sse_from_epoched_data(EEG_ep)
%LRT_SSE_FROM_EPOCHED_DATA  Sum of squared epoched residuals per channel/time.
%
%   For epoched data [nChannels x nTimepoints x nTrials],
%       SSE(ch, t) = sum_{trials} epsilon(ch, t, trial)^2.

    if isempty(EEG_ep) || EEG_ep.trials == 0
        sse = [];
        time_vector = [];
        return;
    end

    sse = sum(EEG_ep.data .^ 2, 3);
    time_vector = EEG_ep.times;
end
