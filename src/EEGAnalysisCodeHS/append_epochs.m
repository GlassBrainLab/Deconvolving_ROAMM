function append_epochs(path)
%   This function searches subject epochs from given path and append them
%   into a large group epoch file for further group analysis. 
%
%   INPUT:
%       -path is the absolute path to the EEG datasets
%
%   OUTPUT:
%       -group epoch files are saved to GroupEpoch folder
%
%   Created by HS

    % save group epoched EEG sets
    saving_path = [path filesep 'GroupEpoch'];
    if not(isfolder(saving_path))
        mkdir(saving_path);
    else
        epochs = dir(fullfile(saving_path, '*.set'));
        if ~isempty(epochs)
            for i=1:numel(epochs)
                delete(fullfile(epochs(i).folder, epochs(i).name))
            end
        end
    end
    
    % control
    ctr_filelist = dir(fullfile(path, '**/*control_epoch.set'));
    [ALLEEG EEG CURRENTSET ALLCOM] = eeglab;
    for i=1:numel(ctr_filelist)
        file = ctr_filelist(i);
        EEG = pop_loadset('filename',file.name,'filepath',file.folder);
        [ALLEEG, EEG, CURRENTSET] = eeg_store( ALLEEG, EEG, 0 );
    end

    EEG = pop_mergeset( ALLEEG, 1:numel(ALLEEG), 1);
    [ALLEEG, EEG, CURRENTSET] = pop_newset(ALLEEG, EEG, CURRENTSET, 'gui','off');
    pop_saveset(EEG,'filename','group_control_epochs','filepath',saving_path);

    % onset
    onset_filelist = dir(fullfile(path, '**/*onset*.set'));
    [ALLEEG EEG CURRENTSET ALLCOM] = eeglab;
    for i=1:numel(onset_filelist)
        file = onset_filelist(i);
        EEG = pop_loadset('filename',file.name,'filepath',file.folder);
        [ALLEEG, EEG, CURRENTSET] = eeg_store( ALLEEG, EEG, 0 );
    end

    EEG = pop_mergeset( ALLEEG, 1:numel(ALLEEG), 1);
    [ALLEEG, EEG, CURRENTSET] = pop_newset(ALLEEG, EEG, CURRENTSET, 'gui','off');
    pop_saveset(EEG,'filename','group_onset_epochs','filepath',saving_path);

    % offset
    offset_filelist = dir(fullfile(path, '**/*offset*.set'));
    [ALLEEG EEG CURRENTSET ALLCOM] = eeglab;
    for i=1:numel(offset_filelist)
        file = offset_filelist(i);
        EEG = pop_loadset('filename',file.name,'filepath',file.folder);
        [ALLEEG, EEG, CURRENTSET] = eeg_store( ALLEEG, EEG, 0 );
    end

    EEG = pop_mergeset( ALLEEG, 1:numel(ALLEEG), 1);
    [ALLEEG, EEG, CURRENTSET] = pop_newset(ALLEEG, EEG, CURRENTSET, 'gui','off');
    pop_saveset(EEG,'filename','group_offset_epochs','filepath',saving_path);

%     % FS
%     fs_filelist = dir(fullfile(path, '**/*FS_epoch.set'));
%     [ALLEEG EEG CURRENTSET ALLCOM] = eeglab;
%     for i=1:numel(fs_filelist)
%         file = fs_filelist(i);
%         EEG = pop_loadset('filename',file.name,'filepath',file.folder);
%         [ALLEEG, EEG, CURRENTSET] = eeg_store( ALLEEG, EEG, 0 );
%     end
% 
%     EEG = pop_mergeset( ALLEEG, 1:numel(ALLEEG), 1);
%     [ALLEEG, EEG, CURRENTSET] = pop_newset(ALLEEG, EEG, CURRENTSET, 'gui','off');
%     pop_saveset(EEG,'filename','group_fs_epochs','filepath',saving_path);

    % Report
    report_filelist = dir(fullfile(path, '**/*self-report_epoch.set'));
    [ALLEEG EEG CURRENTSET ALLCOM] = eeglab;
    for i=1:numel(report_filelist)
        file = report_filelist(i);
        EEG = pop_loadset('filename',file.name,'filepath',file.folder);
        [ALLEEG, EEG, CURRENTSET] = eeg_store( ALLEEG, EEG, 0 );
    end

    EEG = pop_mergeset( ALLEEG, 1:numel(ALLEEG), 1);
    [ALLEEG, EEG, CURRENTSET] = pop_newset(ALLEEG, EEG, CURRENTSET, 'gui','off');
    pop_saveset(EEG,'filename','group_report_epochs','filepath',saving_path);
end

