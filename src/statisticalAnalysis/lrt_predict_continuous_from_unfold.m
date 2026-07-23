function Y_hat = lrt_predict_continuous_from_unfold(EEG_model)
%LRT_PREDICT_CONTINUOUS_FROM_UNFOLD  Reconstruct continuous prediction Y_hat.
%
%   Computes Y_hat = Xdc * beta for each channel, matching unfold's time-expanded
%   layout. beta_dc is [nChannels x nTimepoints x nPredictors]; Xdc is
%   [nSamples x (nTimepoints * nPredictors)] with columns ordered like reshape of
%   beta_dc(channel,:,:) in column-major (time index varies fastest within each
%   predictor column block — same convention as unfold's internal calc_r2).
%
%   Tries uf_predictContinuous first when the unfold toolbox is on the path.

    uf = lrt_get_unfold_struct(EEG_model);

    if ~isfield(uf, 'Xdc')
        error('Unfold struct is missing Xdc (time-expanded design matrix).');
    end
    if ~isfield(uf, 'beta_dc')
        error('Unfold struct is missing beta_dc. Load the uncondensed *_unfolded*.set after uf_glmfit.');
    end

    Xdc = uf.Xdc;
    beta_dc = uf.beta_dc;

    n_samples = size(Xdc, 1);
    n_chan = size(beta_dc, 1);
    n_time = size(beta_dc, 2);
    n_pred = size(beta_dc, 3);
    n_cols_expected = n_time * n_pred;

    if size(Xdc, 2) ~= n_cols_expected
        error(['Xdc has %d columns but beta_dc implies %d time points x %d predictors = %d columns.'], ...
            size(Xdc, 2), n_time, n_pred, n_cols_expected);
    end

    % --- Built-in unfold prediction (preferred when available) ---
    if exist('uf_predictContinuous', 'file') == 2
        try
            EEG_pred = uf_predictContinuous(EEG_model);
            Y_hat = EEG_pred.data;
            if size(Y_hat, 2) ~= n_samples
                warning('lrt_predict_continuous_from_unfold:SizeMismatch', ...
                    'uf_predictContinuous returned %d samples; expected %d. Using manual multiply.', ...
                    size(Y_hat, 2), n_samples);
            else
                return;
            end
        catch ME
            warning('lrt_predict_continuous_from_unfold:PredictFailed', ...
                'uf_predictContinuous failed (%s). Using Xdc * beta.', ME.message);
        end
    end

    % --- Manual: Y_hat(ch,:) = Xdc * vec(beta_dc(ch,:,:)) ---
    Y_hat = zeros(n_chan, n_samples);
    for ch = 1:n_chan
        beta_mat = squeeze(beta_dc(ch, :, :));  % [nTime x nPred]
        if size(beta_mat, 1) ~= n_time || size(beta_mat, 2) ~= n_pred
            beta_mat = reshape(beta_mat, n_time, n_pred);
        end
        beta_vec = beta_mat(:);               % column-major flatten (unfold layout)
        Y_hat(ch, :) = (Xdc * beta_vec).';
    end
end
