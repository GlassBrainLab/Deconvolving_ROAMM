function load_and_preprocess_eeg(path)
%   This function loads and applies standard preprocessing procedures to
%   original EEG (.bdf files from BioSemi) sets. Specifically, it 
%   resamples, re-references, filters, rejects and interpolates noisy 
%   channels on loaded EEG datasets.
%   
%
%   INPUT:
%       -path is the absolute path to the EEG datasets
%
%   OUTPUT:
%       -preprocessed eeg sets are saved to the Proprocessed folder under
%        eeg folder
%
%   Created by HS

    eeg_struct = dir(fullfile(path,'*.bdf'));
    eeg_files = {eeg_struct.name}';
    
    % save preprocessed EEG sets
    saving_path = [path filesep 'Preprocessed'];
    if not(isfolder(saving_path))
        mkdir(saving_path);
    end

    for file_index = 1:numel(eeg_files)
        eeg_filename = eeg_files{file_index};
        eeg_path = [path filesep eeg_filename];
        
        % extract run number
%         run = regexp(eeg_filename, '(R|r)[1-5]', 'match');
%         run = run{1};
%         run = str2double(run(end));
    
        % load biosemi EEG file into EEG struct
        EEG = pop_biosig(eeg_path);
        EEG = pop_chanedit(EEG, 'lookup',['ChanLocFiles' filesep 'standard_1005.elc']);
        EEG = pop_editset(EEG, 'run', [], 'chanlocs', ['ChanLocFiles' filesep 'BioSemi64.loc']);
        % resample
        % apply anti aliasing filter
        resample_rate = 256;
        EEG = pop_eegfiltnew(EEG,'locutoff',0,'hicutoff',resample_rate/2,'plotfreqz',0);
        EEG = pop_resample(EEG, resample_rate);
        
        % reference
        EEG = pop_reref( EEG, []);
    
        % filter (bandpass 0.5-50 Hz)
        EEG = pop_eegfiltnew(EEG, 'locutoff',0.5,'hicutoff',50,'plotfreqz',1);
        close;

        % reject and interpolate channels
        % save channel locations before removing any channels
        raw_chanlocs = EEG.chanlocs;
        flat_line = 5;      % remove channel if it is flat for more than (seconds)
        noise_std = 4;      % max acceptable high-frequency noise std dev
        chan_corr = 0.8;    % min acceptable correlation with nearby chans
        EEG = pop_clean_rawdata(EEG, 'FlatlineCriterion',flat_line,'ChannelCriterion',chan_corr,...
                        'LineNoiseCriterion',noise_std,'Highpass','off', 'BurstCriterion','off',...
                        'WindowCriterion','off','BurstRejection','off','Distance','Euclidian');
        EEG = pop_interp(EEG, raw_chanlocs, 'spherical');

        % save the cleaned data into Preprocessed folder
        filename_parts = strsplit(eeg_filename, '.');
        filename = [filename_parts{1}, '_preprocessed'];
        EEG.setname = filename;  
        pop_saveset(EEG, 'filename', filename,...
                    'filepath', saving_path);

    end
end

