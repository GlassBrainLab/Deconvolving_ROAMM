% This is the main script that calls other function analyze EEG data for
% Mindless Reading project

% Created 11/8/23 by HS
% updated 5/16/24 by HS - documentation

%{
EEG label convention:
    1: Reading Start (after instructions and eye calibration)
    10: Reading Page Displayed
    30: Reading Page END
    40: MW Reported
    5: Comprehension Questions
%}

%% Single subject analysis
% define the data path
path = uigetdir('C:\Users\LocalAdmin\Documents\MindlessReading\Data\');
%path = uigetdir('/Users/hsun11/Documents/GlassBrainLab/MindlessReading/DataCollection/');
eeg_path = [path filesep 'eeg'];
load_and_preprocess_eeg(eeg_path)

% % clean up the EEG sets with ICA
clean_eeg_withICA(eeg_path)

% insert event
insert_events(eeg_path)

% epoch EEG
epoch_eeg(eeg_path)


%% Group analyses
path = 'C:\Users\LocalAdmin\Documents\MindlessReading\Data\';
%path = '/Users/hsun11/Documents/GlassBrainLab/MindlessReading/DataCollection/';
% list all subfolders named 'eeg'
sub_folders = struct2cell(dir([path '*' filesep 'eeg']));
% get unique folder(s)
% the second array contains all folders' paths
target_folders = unique(sub_folders(2, :));
% loop through each folder path
for i = 1:length(target_folders)
    eeg_path = target_folders{i};

    ica_folder = [eeg_path filesep 'ICAPruned'];
%     if not(isfolder(ica_folder))
%         % load data
%         %load_and_preprocess_eeg(eeg_path)
% 
%         % clean up the EEG sets with ICA
%         %clean_eeg_withICA(eeg_path)
% 
%         % insert event
%         insert_events(eeg_path)
% 
%         % epoch EEG
%         epoch_eeg(eeg_path)
%     end

    % insert event
    insert_events(eeg_path)

    % epoch EEG
    epoch_eeg(eeg_path)
end


%% Append all epochs file
%path = '/Users/hsun11/Documents/GlassBrainLab/MindlessReading/DataCollection/';
path = 'C:\Users\LocalAdmin\Documents\MindlessReading\Data\';
append_epochs(path);


%% Plot freq on every channel (onset)
EEG = pop_loadset('filename','group_onset_epochs.set','filepath','C:\\Users\\LocalAdmin\\Documents\\MindlessReading\\Data\\GroupEpoch\\');
saving_path = 'C:\Users\LocalAdmin\Documents\MindlessReading\Data\GroupEpoch\Plot\Onset\';
for chan_index = 1:numel(EEG.chanlocs)
    figure;
    pop_newtimef( EEG, 1, chan_index, [-5000  4996], [3 0.8] , 'ntimesout', 50,...
        'topovec', chan_index, 'elocs', EEG.chanlocs, 'chaninfo', EEG.chaninfo, ...
        'caption', EEG.chanlocs(chan_index).labels, 'baseline',0, 'alpha',0.05, ...
        'mcorrect', 'fdr', 'plotphase', 'off', 'padratio', 1, 'winsize', 1280);
    saveas(gcf, [saving_path EEG.chanlocs(chan_index).labels '_onset'], 'png');
    close;
    figure;
    pop_newtimef( EEG, 1, chan_index, [-5000  4996], [3 0.8] , 'ntimesout', 50,...
        'topovec', chan_index, 'elocs', EEG.chanlocs, 'chaninfo', EEG.chaninfo, ...
        'caption', EEG.chanlocs(chan_index).labels, 'baseline', 0, ...
        'plotphase', 'off', 'padratio', 1, 'winsize', 1280);
    saveas(gcf, [saving_path EEG.chanlocs(chan_index).labels '_onset_raw'], 'png');
    close;
end

% Plot freq on every channel (offset)
EEG = pop_loadset('filename','group_offset_epochs.set','filepath','C:\\Users\\LocalAdmin\\Documents\\MindlessReading\\Data\\GroupEpoch\\');
saving_path = 'C:\Users\LocalAdmin\Documents\MindlessReading\Data\GroupEpoch\Plot\Offset\';
for chan_index = 1:numel(EEG.chanlocs)
    figure;
    pop_newtimef( EEG, 1, chan_index, [-5000  4996], [3 0.8] , 'ntimesout', 50,...
        'topovec', chan_index, 'elocs', EEG.chanlocs, 'chaninfo', EEG.chaninfo, ...
        'caption', EEG.chanlocs(chan_index).labels, 'baseline',0, 'alpha',0.05, ...
        'mcorrect', 'fdr', 'plotphase', 'off', 'padratio', 1, 'winsize', 1280);
    saveas(gcf, [saving_path EEG.chanlocs(chan_index).labels '_offset'], 'png');
    close;
    figure;
    pop_newtimef( EEG, 1, chan_index, [-5000  4996], [3 0.8] , 'ntimesout', 50,...
        'topovec', chan_index, 'elocs', EEG.chanlocs, 'chaninfo', EEG.chaninfo, ...
        'caption', EEG.chanlocs(chan_index).labels, 'baseline', 0, ...
        'plotphase', 'off', 'padratio', 1, 'winsize', 1280);
    saveas(gcf, [saving_path EEG.chanlocs(chan_index).labels '_offset_raw'], 'png');
    close;
end

% Plot freq on every channel (FS)
EEG = pop_loadset('filename','group_fs_epochs.set','filepath','C:\\Users\\LocalAdmin\\Documents\\MindlessReading\\Data\\GroupEpoch\\');
saving_path = 'C:\Users\LocalAdmin\Documents\MindlessReading\Data\GroupEpoch\Plot\FS\';
for chan_index = 1:numel(EEG.chanlocs)
    figure;
    pop_newtimef( EEG, 1, chan_index, [-5000  4996], [3 0.8] , 'ntimesout', 50,...
        'topovec', chan_index, 'elocs', EEG.chanlocs, 'chaninfo', EEG.chaninfo, ...
        'caption', EEG.chanlocs(chan_index).labels, 'baseline',0, 'alpha',0.05, ...
        'mcorrect', 'fdr', 'plotphase', 'off', 'padratio', 1, 'winsize', 1280);
    saveas(gcf, [saving_path EEG.chanlocs(chan_index).labels '_fs'], 'png');
    close;
    figure;
    pop_newtimef( EEG, 1, chan_index, [-5000  4996], [3 0.8] , 'ntimesout', 50,...
        'topovec', chan_index, 'elocs', EEG.chanlocs, 'chaninfo', EEG.chaninfo, ...
        'caption', EEG.chanlocs(chan_index).labels, 'baseline', 0, ...
        'plotphase', 'off', 'padratio', 1, 'winsize', 1280);
    saveas(gcf, [saving_path EEG.chanlocs(chan_index).labels '_fs_raw'], 'png');
    close;
end

% Plot freq on every channel (report)
EEG = pop_loadset('filename','group_report_epochs.set','filepath','C:\\Users\\LocalAdmin\\Documents\\MindlessReading\\Data\\GroupEpoch\\');
saving_path = 'C:\Users\LocalAdmin\Documents\MindlessReading\Data\GroupEpoch\Plot\Report\';
for chan_index = 1:numel(EEG.chanlocs)
    figure;
    pop_newtimef( EEG, 1, chan_index, [-5000  4996], [3 0.8] , 'ntimesout', 50,...
        'topovec', chan_index, 'elocs', EEG.chanlocs, 'chaninfo', EEG.chaninfo, ...
        'caption', EEG.chanlocs(chan_index).labels, 'baseline',0, 'alpha',0.05, ...
        'mcorrect', 'fdr', 'plotphase', 'off', 'padratio', 1, 'winsize', 1280);
    saveas(gcf, [saving_path EEG.chanlocs(chan_index).labels '_report'], 'png');
    close;
    figure;
    pop_newtimef( EEG, 1, chan_index, [-5000  4996], [3 0.8] , 'ntimesout', 50,...
        'topovec', chan_index, 'elocs', EEG.chanlocs, 'chaninfo', EEG.chaninfo, ...
        'caption', EEG.chanlocs(chan_index).labels, 'baseline', 0, ...
        'plotphase', 'off', 'padratio', 1, 'winsize', 1280);
    saveas(gcf, [saving_path EEG.chanlocs(chan_index).labels '_report_raw'], 'png');
    close;
end


%% ERSP Comparison
% load control EEG epochs
ctr_EEG = pop_loadset('filename','group_control_epochs.set','filepath','C:\\Users\\LocalAdmin\\Documents\\MindlessReading\\Data\\GroupEpoch\\');

% onset
epoch_type = 'onset';
filename = sprintf('group_%s_epochs.set', epoch_type);
EEG = pop_loadset('filename',filename,'filepath','C:\\Users\\LocalAdmin\\Documents\\MindlessReading\\Data\\GroupEpoch\\');
saving_path = ['C:\Users\LocalAdmin\Documents\MindlessReading\Data\GroupEpoch\Plot\' epoch_type filesep];
for chan_index = 1:numel(EEG.chanlocs)
    % original comparison
    figure;
    chan_label = EEG.chanlocs(chan_index).labels;
    titles = {[epoch_type ' ' chan_label], ['control ' chan_label], ['diff ' chan_label]};
    ERSP_comparison( EEG, ctr_EEG, chan_index, [3 0.8] , 'topovec', chan_index, ...
        'elocs', EEG.chanlocs, 'chaninfo', EEG.chaninfo, 'freqs', [1 55], ...
        'title', titles, 'plotphase', 'off', 'padratio', 1, 'baseline',NaN);
    set(gcf, 'Units', 'Normalized', 'OuterPosition', [0, 0.04, 1, 0.96]);
    saveas(gcf, [saving_path EEG.chanlocs(chan_index).labels '_' epoch_type], 'png');
    close all;
    % permutation
    figure;
    titles = {[epoch_type ' ' chan_label ' perm'], ['control ' chan_label ' perm'], ['diff ' chan_label ' perm']};
    ERSP_comparison( EEG, ctr_EEG, chan_index, [3 0.8] , 'topovec', chan_index, ...
        'elocs', EEG.chanlocs, 'chaninfo', EEG.chaninfo, 'title', titles, ...
        'alpha',0.05, 'freqs', [1 55], 'plotphase', 'off', 'padratio', 1, 'baseline',NaN);
    set(gcf, 'Units', 'Normalized', 'OuterPosition', [0, 0.04, 1, 0.96]);
    saveas(gcf, [saving_path EEG.chanlocs(chan_index).labels '_' epoch_type '_perm'], 'png');
    close all;
end

% offset
epoch_type = 'offset';
filename = sprintf('group_%s_epochs.set', epoch_type);
EEG = pop_loadset('filename',filename,'filepath','C:\\Users\\LocalAdmin\\Documents\\MindlessReading\\Data\\GroupEpoch\\');
saving_path = ['C:\Users\LocalAdmin\Documents\MindlessReading\Data\GroupEpoch\Plot\' epoch_type filesep];
for chan_index = 1:numel(EEG.chanlocs)
    % original comparison
    figure;
    chan_label = EEG.chanlocs(chan_index).labels;
    titles = {[epoch_type ' ' chan_label], ['control ' chan_label], ['diff ' chan_label]};
    ERSP_comparison( EEG, ctr_EEG, chan_index, [3 0.8] , 'topovec', chan_index, ...
        'elocs', EEG.chanlocs, 'chaninfo', EEG.chaninfo, 'freqs', [1 55], ...
        'title', titles, 'plotphase', 'off', 'padratio', 1, 'baseline',NaN);
    set(gcf, 'Units', 'Normalized', 'OuterPosition', [0, 0.04, 1, 0.96]);
    saveas(gcf, [saving_path EEG.chanlocs(chan_index).labels '_' epoch_type], 'png');
    close all;
    % permutation
    figure;
    titles = {[epoch_type ' ' chan_label ' perm'], ['control ' chan_label ' perm'], ['diff ' chan_label ' perm']};
    ERSP_comparison( EEG, ctr_EEG, chan_index, [3 0.8] , 'topovec', chan_index, ...
        'elocs', EEG.chanlocs, 'chaninfo', EEG.chaninfo, 'title', titles, ...
        'alpha',0.05, 'freqs', [1 55], 'plotphase', 'off', 'padratio', 1, 'baseline',NaN);
    set(gcf, 'Units', 'Normalized', 'OuterPosition', [0, 0.04, 1, 0.96]);
    saveas(gcf, [saving_path EEG.chanlocs(chan_index).labels '_' epoch_type '_perm'], 'png');
    close all;
end

% self-report
epoch_type = 'report';
filename = sprintf('group_%s_epochs.set', epoch_type);
EEG = pop_loadset('filename',filename,'filepath','C:\\Users\\LocalAdmin\\Documents\\MindlessReading\\Data\\GroupEpoch\\');
saving_path = ['C:\Users\LocalAdmin\Documents\MindlessReading\Data\GroupEpoch\Plot\' epoch_type filesep];
for chan_index = 1:numel(EEG.chanlocs)
    % original comparison
    figure;
    chan_label = EEG.chanlocs(chan_index).labels;
    titles = {[epoch_type ' ' chan_label], ['control ' chan_label], ['diff ' chan_label]};
    ERSP_comparison( EEG, ctr_EEG, chan_index, [3 0.8] , 'topovec', chan_index, ...
        'elocs', EEG.chanlocs, 'chaninfo', EEG.chaninfo, 'freqs', [1 55], ...
        'title', titles, 'plotphase', 'off', 'padratio', 1, 'baseline',NaN);
    set(gcf, 'Units', 'Normalized', 'OuterPosition', [0, 0.04, 1, 0.96]);
    saveas(gcf, [saving_path EEG.chanlocs(chan_index).labels '_' epoch_type], 'png');
    close all;
    % permutation
    figure;
    titles = {[epoch_type ' ' chan_label ' perm'], ['control ' chan_label ' perm'], ['diff ' chan_label ' perm']};
    ERSP_comparison( EEG, ctr_EEG, chan_index, [3 0.8] , 'topovec', chan_index, ...
        'elocs', EEG.chanlocs, 'chaninfo', EEG.chaninfo, 'title', titles, ...
        'alpha',0.05, 'freqs', [1 55], 'plotphase', 'off', 'padratio', 1, 'baseline',NaN);
    set(gcf, 'Units', 'Normalized', 'OuterPosition', [0, 0.04, 1, 0.96]);
    saveas(gcf, [saving_path EEG.chanlocs(chan_index).labels '_' epoch_type '_perm'], 'png');
    close all;
end

%% ERSP across multi channels
% load control EEG epochs
ctr_EEG = pop_loadset('filename','group_control_epochs.set','filepath','C:\\Users\\LocalAdmin\\Documents\\MindlessReading\\Data\\GroupEpoch\\');

% onset
% load target EEG epochs
epoch_type = 'onset';
filename = sprintf('group_%s_epochs.set', epoch_type);
EEG = pop_loadset('filename',filename,'filepath','C:\\Users\\LocalAdmin\\Documents\\MindlessReading\\Data\\GroupEpoch\\');
all_labels = {EEG.chanlocs.labels};
saving_path = ['C:\Users\LocalAdmin\Documents\MindlessReading\Data\GroupEpoch\Plot\' epoch_type filesep];
% define region of interests
locations = {{'TP8', 'T8', 'PO8', 'P8', 'P6', 'CP6', 'C6'}, {'Fz', 'FCz', 'F3', 'F1', 'Cz'}, {'Afz', 'AF8', 'AF4', 'AF3'}};
plot_labels = {'multi-channels (right temporoparietal)', 'multi-channels (central)', 'multi-channels (bilateral frontal)'};
% loop through each ROI
for loc_ind = 1:numel(locations)
    % get label and elecrodes for the current ROI
    plot_label = plot_labels{loc_ind};
    chans_label = locations{loc_ind};

    % convert channel labels into index values (int)
    chans_index = zeros(1, length(chans_label));
    for i = 1:numel(chans_label)
            chan_label = chans_label{i};
            chan_ind = find(strcmpi(all_labels, chan_label));
            chans_index(i) = chan_ind;
    end

    % run ERSP comparison task and plot time-frequency results
    % original comparison
    figure;
    titles = {[epoch_type ' ' plot_label], ['control ' plot_label], ['diff ' plot_label]};
    ERSP_comparison( EEG, ctr_EEG, chans_index, [3 0.8] ,  ...
        'elocs', EEG.chanlocs, 'chaninfo', EEG.chaninfo, 'freqs', [1 55], ...
        'title', titles, 'plotphase', 'off', 'padratio', 1, 'baseline',NaN);
    set(gcf, 'Units', 'Normalized', 'OuterPosition', [0, 0.04, 1, 0.96]);
    saveas(gcf, [saving_path plot_label '_' epoch_type], 'png');
    close all;
    
    % permutation
    figure;
    titles = {[epoch_type ' ' plot_label ' perm'], ['control ' plot_label ' perm'], ['diff ' plot_label ' perm']};
    ERSP_comparison( EEG, ctr_EEG, chans_index, [3 0.8] ,  ...
        'elocs', EEG.chanlocs, 'chaninfo', EEG.chaninfo, 'title', titles, ...
        'alpha',0.05, 'freqs', [1 55], 'plotphase', 'off', 'padratio', 1, 'baseline',NaN);
    set(gcf, 'Units', 'Normalized', 'OuterPosition', [0, 0.04, 1, 0.96]);
    saveas(gcf, [saving_path plot_label '_' epoch_type '_perm'], 'png');
    close all;
end

%% ERSP comparison multi channels (self-report)
% load control EEG epochs
ctr_EEG = pop_loadset('filename','group_control_epochs.set','filepath','C:\\Users\\LocalAdmin\\Documents\\MindlessReading\\Data\\GroupEpoch\\');

% self-report
% load target EEG epochs
epoch_type = 'report';
filename = sprintf('group_%s_epochs.set', epoch_type);
EEG = pop_loadset('filename',filename,'filepath','C:\\Users\\LocalAdmin\\Documents\\MindlessReading\\Data\\GroupEpoch\\');
all_labels = {EEG.chanlocs.labels};
saving_path = ['C:\Users\LocalAdmin\Documents\MindlessReading\Data\GroupEpoch\Plot\' epoch_type filesep];
% define region of interests
locations = {{'TP7', 'Pz', 'POz', 'P10', 'P9', 'P8', 'P7', 'P6', 'O2', 'O1', 'Iz'}, {'Fz', 'Fpz', 'Fp2', 'Fp1', 'F1', 'Afz', 'AF8', 'AF3'}, {'Cz', 'CPz', 'C5', 'C2'}};
plot_labels = {'multi-channels (parieto-occipital)', 'multi-channels (frontal)', 'multi-channels (central)'};
% loop through each ROI
for loc_ind = 1:numel(locations)
    % get label and elecrodes for the current ROI
    plot_label = plot_labels{loc_ind};
    chans_label = locations{loc_ind};

    % convert channel labels into index values (int)
    chans_index = zeros(1, length(chans_label));
    for i = 1:numel(chans_label)
            chan_label = chans_label{i};
            chan_ind = find(strcmpi(all_labels, chan_label));
            chans_index(i) = chan_ind;
    end

    % run ERSP comparison task and plot time-frequency results
    % original comparison
    figure;
    titles = {[epoch_type ' ' plot_label], ['control ' plot_label], ['diff ' plot_label]};
    ERSP_comparison( EEG, ctr_EEG, chans_index, [3 0.8] ,  ...
        'elocs', EEG.chanlocs, 'chaninfo', EEG.chaninfo, 'freqs', [1 55], ...
        'title', titles, 'plotphase', 'off', 'padratio', 1, 'baseline',NaN);
    set(gcf, 'Units', 'Normalized', 'OuterPosition', [0, 0.04, 1, 0.96]);
    saveas(gcf, [saving_path plot_label '_' epoch_type], 'png');
    close all;
    
    % permutation
    figure;
    titles = {[epoch_type ' ' plot_label ' perm'], ['control ' plot_label ' perm'], ['diff ' plot_label ' perm']};
    ERSP_comparison( EEG, ctr_EEG, chans_index, [3 0.8] ,  ...
        'elocs', EEG.chanlocs, 'chaninfo', EEG.chaninfo, 'title', titles, ...
        'alpha',0.05, 'freqs', [1 55], 'plotphase', 'off', 'padratio', 1, 'baseline',NaN);
    set(gcf, 'Units', 'Normalized', 'OuterPosition', [0, 0.04, 1, 0.96]);
    saveas(gcf, [saving_path plot_label '_' epoch_type '_perm'], 'png');
    close all;
end


