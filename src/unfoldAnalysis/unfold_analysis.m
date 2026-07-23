function [EEG, residualVariance] = unfold_analysis(eegFilePath, formulaString)
% analyzeEEGWithGLM Loads an EEG dataset, fits a GLM model using a specified
% formula, and calculates the residual variance.
%
% NOTE: See run all unfold function first 
% Args:
%   eegFilePath (char): Full path to the EEG .set file.
%   formulaString (char): Formula string for the GLM model (e.g., 'y ~ 1 + condition').
%
% Returns:
%   EEG (struct): EEG structure after design matrix creation and GLM fitting.
%   residualVariance (struct): Structure containing the residual variance
%                              for each channel.

% Add EEGlab to the MATLAB path (ensure it's installed and accessible)
if ~exist('eeglab', 'file')
    error('EEGLAB not found in MATLAB path. Please add it.');
end
eeglab;

% Load dataset
[~, filename, ext] = fileparts(eegFilePath);
path = fileparts(eegFilePath);
EEG = pop_loadset([filename, ext], path);

% Create design matrix
try
    EEG = uf_designmat(EEG, 'eventtypes', {'all'}, 'formula', formulaString);
catch ME
    error('Error creating design matrix using formula: %s\n%s', formulaString, ME.message);
end

% Time expand design matrix
EEG = uf_timeexpandDesignmat(EEG, 'timelimits', [-0.3 0.8]); % Adjust timelimits as needed

% Fit GLM
EEG = uf_glmfit(EEG);

% Calculate residual variance
residualVariance = uf_checkmodelfit(EEG, 'method', 'residualVar');

end
