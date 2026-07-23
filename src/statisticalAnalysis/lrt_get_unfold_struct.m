function uf = lrt_get_unfold_struct(EEG)
%LRT_GET_UNFOLD_STRUCT  Return the unfold struct from a loaded EEGLAB/unfold .set.
%
%   Saved unfold outputs may store coefficients under EEG.unfold (uncondensed fit)
%   or inside a condensed ufresult wrapper. This helper normalizes access.

    if isfield(EEG, 'unfold') && ~isempty(EEG.unfold)
        uf = EEG.unfold;
        return;
    end

    if isfield(EEG, 'ufresult')
        if isstruct(EEG.ufresult) && isfield(EEG.ufresult, 'unfold')
            uf = EEG.ufresult.unfold;
            return;
        end
        if isstruct(EEG.ufresult) && isfield(EEG.ufresult, 'beta_dc')
            uf = EEG.ufresult;
            return;
        end
    end

    error('lrt_get_unfold_struct:NoUnfold', ...
        'Could not find unfold/ufresult fields in %s.', EEG.setname);
end
