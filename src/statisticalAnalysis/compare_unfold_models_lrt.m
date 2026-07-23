function lrt_results = compare_unfold_models_lrt(base_stats, complex_stats, df_diff, varargin)
%COMPARE_UNFOLD_MODELS_LRT  Mass-univariate LRT for nested unfold GLMs.
%
%   Compares a restricted "base" GLM (e.g., mind-wandering category only) to a
%   larger "complex" GLM (e.g., MW + oculomotor covariates) at every channel and
%   deconvolution time point. Computes the likelihood-ratio chi-square statistic,
%   uncorrected p-values, Benjamini-Hochberg FDR-corrected p-values, and a
%   significance mask (FDR q < 0.05).
%
%   Syntax
%       lrt_results = compare_unfold_models_lrt(base_stats, complex_stats, df_diff)
%       lrt_results = compare_unfold_models_lrt(..., 'Metric', 'loglikelihood')
%       lrt_results = compare_unfold_models_lrt(..., 'Metric', 'sse', 'n_obs', n)
%
%   Inputs
%       base_stats    - [nChannels x nTime] matrix OR struct with goodness-of-fit
%                       fields (see extract_gof_matrix). Base / restricted model.
%       complex_stats - Same format as base_stats for the larger model.
%       df_diff       - Positive integer: extra parameters in complex vs. base
%                       (difference in column count of time-expanded design matrices).
%
%   Name-Value Pairs
%       'Metric'  - 'loglikelihood' (default) or 'sse'.
%                   For 'sse', Gaussian log-likelihood is assumed and D is derived
%                   from residual sums of squares (see Notes).
%       'n_obs'   - Required when Metric is 'sse': scalar or [nChannels x nTime]
%                   effective number of modeled samples (rows of Xdc with any
%                   predictor active), identical for both models.
%
%   Output struct lrt_results
%       .D_statistic      - [nChannels x nTime] LRT chi-square statistic (>= 0)
%       .p_uncorrected    - [nChannels x nTime] p-values (chi-square, df_diff)
%       .p_fdr            - [nChannels x nTime] BH-FDR adjusted p-values
%       .significant_mask - logical, true where p_fdr < 0.05
%       .df_diff          - copy of input df_diff
%       .metric           - 'loglikelihood' or 'sse'
%
%   Notes (Gaussian GLM / SSE)
%       If log-likelihood is not stored, under i.i.d. Gaussian errors with common
%       variance per test,
%           log L = const - (n/2) * log(SSE),
%       so the LRT statistic is
%           D = n * (log(SSE_base) - log(SSE_complex)).
%       The complex model should fit at least as well (SSE_complex <= SSE_base).
%
%   % 2) Degrees of freedom = difference in number of predictors in Xdc
%   %    (time-expanded columns; same for every channel/time in standard unfold)
%   df_diff = size(EEG_complex.unfold.Xdc, 2) - size(EEG_base.unfold.Xdc, 2);
%
%   % 3) Build [channels x times] matrices (your pipeline may already store these)
%   %    Log-likelihood example (if you export logL per deconvolution time):
%   %       base_stats.log_likelihood    = logL_base;      % negative values
%   %       complex_stats.log_likelihood = logL_complex;
%   %    lrt_results = compare_unfold_models_lrt(base_stats, complex_stats, df_diff);
%
%   %    SSE example (time-resolved residual SS, same logic as uf_checkmodelfit):
%   %       n_obs = sum(any(EEG_base.unfold.Xdc, 2));   % modeled samples only
%   %       sse_base    = compute_unfold_sse_grid(EEG_base);    % your helper
%   %       sse_complex = compute_unfold_sse_grid(EEG_complex);
%   %       lrt_results = compare_unfold_models_lrt(sse_base, sse_complex, df_diff, ...
%   %           'Metric', 'sse', 'n_obs', n_obs);
%
%   % 4) Inspect significance
%   %    imagesc(EEG_base.unfold.times, 1:nCh, lrt_results.p_fdr);
%   %    sum(lrt_results.significant_mask(:))
%
%   See also: chi2cdf, mafdr, uf_glmfit, uf_checkmodelfit

    % --- Parse optional arguments ---
    p = inputParser;
    addParameter(p, 'Metric', 'loglikelihood', @(x) ismember(lower(x), {'loglikelihood', 'sse'}));
    addParameter(p, 'n_obs', [], @(x) isempty(x) || isnumeric(x));
    parse(p, varargin{:});
    metric = lower(p.Results.Metric);
    n_obs = p.Results.n_obs;

    if ~isscalar(df_diff) || df_diff < 1 || df_diff ~= round(df_diff)
        error('df_diff must be a positive integer.');
    end

    % --- Pull [nChannels x nTime] goodness-of-fit matrices from inputs ---
    gof_base = extract_gof_matrix(base_stats, metric);
    gof_complex = extract_gof_matrix(complex_stats, metric);

    if ~isequal(size(gof_base), size(gof_complex))
        error('Base and complex metrics must have the same size. Got [%s] vs [%s].', ...
            num2str(size(gof_base)), num2str(size(gof_complex)));
    end

    % --- LRT statistic D (chi-square under nested model) ---
    switch metric
        case 'loglikelihood'
            % Inputs are log-likelihoods log(L), typically negative.
            % D = -2 * ln(L_base / L_complex) = -2 * (logL_base - logL_complex)
            lrt_results.D_statistic = -2 .* (gof_base - gof_complex);

        case 'sse'
            if isempty(n_obs)
                error('Metric ''sse'' requires name-value ''n_obs'' (scalar or matching matrix).');
            end
            if isscalar(n_obs)
                n_obs = repmat(n_obs, size(gof_base));
            elseif ~isequal(size(n_obs), size(gof_base))
                error('n_obs must be scalar or match the [%s] GOF matrix size.', num2str(size(gof_base)));
            end
            if any(gof_base <= 0, 'all') || any(gof_complex <= 0, 'all')
                error('SSE values must be strictly positive.');
            end
            % D = n * (log SSE_base - log SSE_complex)
            lrt_results.D_statistic = n_obs .* (log(gof_base) - log(gof_complex));
    end

    % Invalid / undefined tests (NaN inputs, non-finite D) stay NaN downstream
    bad = isnan(gof_base) | isnan(gof_complex) | isnan(lrt_results.D_statistic) ...
        | ~isfinite(lrt_results.D_statistic);
    lrt_results.D_statistic(bad) = NaN;

    % Negative D can occur with numerical noise when models are near-identical;
    % clamp tiny negatives to zero before chi-square CDF.
    tiny_neg = lrt_results.D_statistic < 0 & ~bad;
    if any(tiny_neg(:))
        warning('compare_unfold_models_lrt:NegativeD', ...
            '%d tests had D < 0 (complex fit worse than base); clamped to 0.', nnz(tiny_neg));
        lrt_results.D_statistic(tiny_neg) = 0;
    end

    % --- Uncorrected p-values (upper tail of chi-square) ---
    lrt_results.p_uncorrected = 1 - chi2cdf(lrt_results.D_statistic, df_diff);
    lrt_results.p_uncorrected(bad) = NaN;

    % --- FDR (Benjamini-Hochberg) across all channel-time tests ---
    p_flat = lrt_results.p_uncorrected(:);
    valid = ~isnan(p_flat);
    p_fdr_flat = nan(size(p_flat));

    if any(valid)
        if exist('mafdr', 'file')
            p_fdr_flat(valid) = mafdr(p_flat(valid), 'BHFDR', true);
        else
            warning('compare_unfold_models_lrt:NoMafdr', ...
                'mafdr not found; using local Benjamini-Hochberg implementation.');
            p_fdr_flat(valid) = benjamini_hochberg_fdr(p_flat(valid));
        end
    end

    lrt_results.p_fdr = reshape(p_fdr_flat, size(lrt_results.p_uncorrected));

    % --- Significance mask (default alpha = 0.05) ---
    lrt_results.significant_mask = lrt_results.p_fdr < 0.05;

    % --- Metadata ---
    lrt_results.df_diff = df_diff;
    lrt_results.metric = metric;

    n_sig = nnz(lrt_results.significant_mask);
    n_valid = nnz(valid);
    fprintf('LRT: %d / %d channel-time tests FDR-significant (q < 0.05), df = %d.\n', ...
        n_sig, n_valid, df_diff);
end

% =========================================================================
function gof = extract_gof_matrix(stats, metric)
%EXTRACT_GOF_MATRIX  Normalize unfold GOF inputs to a [channels x time] matrix.

    if isnumeric(stats)
        gof = double(stats);
        return;
    end

    if ~isstruct(stats)
        error('base_stats/complex_stats must be numeric matrices or structs.');
    end

    switch metric
        case 'loglikelihood'
            field_candidates = {'log_likelihood', 'logLikelihood', 'loglik', 'logLik', 'll', 'LL'};
        case 'sse'
            field_candidates = {'sse', 'SSE', 'residSS', 'resid_ss', 'ss_resid', 'sum_squared_errors'};
    end

    gof = [];
    for k = 1:numel(field_candidates)
        fn = field_candidates{k};
        if isfield(stats, fn)
            gof = double(stats.(fn));
            break;
        end
    end

    if isempty(gof)
        error('Struct is missing a recognized %s field. Tried: %s', metric, strjoin(field_candidates, ', '));
    end
end

% =========================================================================
function p_adj = benjamini_hochberg_fdr(p)
%BENJAMINI_HOCHBERG_FDR  BH-adjusted p-values (fallback when mafdr unavailable).

    p = p(:);
    m = numel(p);
    [p_sorted, sort_ix] = sort(p, 'ascend');
    ranks = (1:m)';

    % Adjusted p-values (Benjamini-Hochberg step-up)
    p_adj_sorted = nan(m, 1);
    running_min = 1;
    for i = m:-1:1
        adj_i = p_sorted(i) * m / ranks(i);
        running_min = min(running_min, adj_i);
        p_adj_sorted(i) = min(running_min, 1);
    end

    p_adj = nan(m, 1);
    p_adj(sort_ix) = p_adj_sorted;
end
