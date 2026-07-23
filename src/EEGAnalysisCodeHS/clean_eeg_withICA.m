function clean_eeg_withICA(path)
%   Run an ICA decomposition of all EEG datasets in the path using 'runica' 
%   algorithm from EEGLAB and flag and remove artifact components using 
%   default threshold values. 
%
%   INPUT:
%       -path is the absolute path to the EEG datasets
%
%   OUTPUT:
%       -ICA pruned eeg sets are saved to ICAPrunned folder
%
%   Created by HS

    % load data from preprocessed folder
    loading_path = [path filesep 'Preprocessed'];
    % create cell array of each .set filename in the given folder path
    eeg_struct = dir(fullfile(loading_path,'*.set'));   % list all *.set files
    eeg_files = {eeg_struct.name}';

    % save ICA pruned EEG sets
    saving_path = [path filesep 'ICAPruned'];
    if not(isfolder(saving_path))
        mkdir(saving_path);
    end

    for i=1:numel(eeg_files)
        % for each file, get full filepath, subject, and session numbers
        % extract file name
        filename = eeg_files{i};
        % load .set dataset
        EEG = pop_loadset('filename', filename, 'filepath', loading_path);
        
        % calculate the effective rank for the current eeg data
        eeg_rank = sum(eig(cov(double(EEG.data'))) > 1E-7);
        % run Logistic infomax ICA algorithm 
        EEG = pop_runica(EEG, 'icatype', 'runica', 'extended', 1, 'pca', eeg_rank, 'interrupt', 'on');

        % remove artifact components
        EEG = pop_iclabel(EEG, 'default');
        EEG = pop_icflag(EEG, [NaN NaN;0.5 1;0.5 1;0.5 1;0.5 1;0.5 1;0.9 1]);
        EEG = pop_subcomp( EEG, [], 0);

        % save post ICA dataset
        filename_parts = strsplit(filename, '_');
        filename = join(filename_parts(1:end-1), '_');
        EEG.setname = [filename{1} '_ICAPruned'];
        pop_saveset(EEG, 'filename', EEG.setname,...
                    'filepath', saving_path);

    end
        

end

