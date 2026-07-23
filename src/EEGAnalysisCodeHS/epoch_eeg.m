function epoch_eeg(path)
%   This function epochs 10-second eeg based on event MW onset and offset, 
%   control, and self-report. The 
%   
%
%   INPUT:
%       -path is the absolute path to the EEG datasets
%
%   OUTPUT:
%       -epochs with specific file name are saved to Epochs folder.
%
%   Created by HS

    % load data from preprocessed folder
    loading_path = [path filesep 'ICAPruned'];
    % create cell array of each .set filename in the given folder path
    eeg_struct = dir(fullfile(loading_path,'*.set'));   % list all *.set files
    eeg_files = {eeg_struct.name}';

    % save epoched EEG sets
    saving_path = [path filesep 'Epochs'];
    if not(isfolder(saving_path))
        mkdir(saving_path);
    end

    % declare epoch length
    epoch_win = [-5 5];

    % declare events
    events = {'MW_onset', 'MW_offset', 'control', 'self-report'};
    %events = {'FS'};
    
    % for each eeg file 
    for eeg_index = 1:numel(eeg_files)
        % for each file, get full filepath, subject, and session numbers
        % extract file name
        filename = eeg_files{eeg_index};

        % save epoched eeg set
        filename_parts = strsplit(filename, '_');
        filename_prefix = join(filename_parts(1:end-1), '_');

        % load .set dataset
        EEG = pop_loadset('filename', filename, 'filepath', loading_path);
        
        % for each event type
        for event_index = 1:numel(events)
            try
                % epoch EEG using current event type
                event = events{event_index};
                epoched_EEG = pop_epoch( EEG, {  event  }, epoch_win, ...
                    'newname', 'epoched EEG', 'epochinfo', 'yes');
                % rename report events
                if strcmp(event, '40')
                    event = 'report';
                end
                % save epoched eeg set
                epoched_EEG.setname = [filename_prefix{1} '_' event '_epoch'];
                pop_saveset(epoched_EEG, 'filename', epoched_EEG.setname,...
                        'filepath', saving_path);
            catch
                warning('%s %s not epoched', filename, event);
            end
        end
    end
end

