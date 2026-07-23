function all_subjects_results = calculate_alpha_power_epochs(data_path, epoch_window, alpha_band)
% To calculate the alpha power epochs for all subjects in the data path based on the fixations events
% This is a more classical epoching analysis and doesnt use deconvolution but instead epochs each fixation
% event. I think that the frequency analysis can be more closely reviwed considering the overlap problem.
% Perhaps a different approach using unfold's results with classical frequency analysis can be used. Im not sure
% 
% I recommend that you rename the return variable to something more descriptive, such as 'alpha_power_epochs_results'
% 
% This function is optimized for the 'unfold_analysis' folder structure
% It relies on the 'is_mw' field already existing in the EEG.event structure, or another mw variable.
% you need something to distinguish between conditions - youll have to change the code if you use dt_onset or something else
%
% Pipeline:
%   1. Looks in: Data/sXXX/eeg/unfold_analysis/
%   2. Loads the per subject per run file: sXXX_all.set (which would be either pre or post unfold analysis)
%  remember, we are not taking the unfold analysis for frequency stuff, we need to epoch the data around fixation events
%  and analyze the data around the fixation events
%   3. Filters for Fixation Start ('FS') events that occur within valid reading pages
%   4. Checks EEG.event.is_mw to categorize as Mind-Wandering vs On-Task
%   5. Calculates Induced Power (400ms window, 20ms step) 
%   The window and step should be adjusted based on literature, not results
%
% INPUTS:
%   data_path: Path to 'Data' folder.
%   epoch_window: [start end] in seconds (default [-0.5 0.8])
%   alpha_band: [min max] in Hz (default [8 12])

    % Defaults 
    if nargin < 2 || isempty(epoch_window), epoch_window = [-0.5 0.8]; end
    if nargin < 3 || isempty(alpha_band), alpha_band = [8 12]; end
    
    fprintf('Alpha Power (Induced) - Using Combined Sets\n');
    
    % Setup Directories
    subject_dirs = dir(fullfile(data_path, 's*'));
    subject_dirs = subject_dirs([subject_dirs.isdir]);
    num_subjects = numel(subject_dirs);
    
    all_subjects_results = repmat(struct('subject_id', [], 'time', [], 'y_mw', [], 'y_nomw', []), 1, num_subjects);
    
    % Main Subject Loop
    for sub_idx = 1:num_subjects
        subject_id = subject_dirs(sub_idx).name;
        fprintf('\nProcessing Subject %d/%d: %s\n', sub_idx, num_subjects, subject_id);
        
        try 
            % Path to 'unfold_analysis'
            subject_folder = fullfile(data_path, subject_id, 'eeg', 'unfold_analysis');
            
            % Find the combined .set file (Pattern: sXXXX_all.set)
            % If that doesn't exist, we look for any .set that isn't an ICA file
            dir_files = dir(fullfile(subject_folder, '*.set'));
            
            target_file = '';
            for k = 1:length(dir_files)
                % Look for pattern 's[0-9]+_all.set' OR just '_all.set'
                if contains(dir_files(k).name, '_all.set')
                    target_file = dir_files(k).name;
                    break;
                end
            end
            
            if isempty(target_file)
                warning('Could not find *_all.set file in %s', subject_folder);
                continue;
            end
            
            % Process Subject
            fprintf('  Loading: %s\n', target_file);
            [time_vec, y_mw, y_nomw, chanlocs] = process_combined_set(...
                fullfile(subject_folder, target_file), epoch_window, alpha_band);
            
            % Store Results
            all_subjects_results(sub_idx).subject_id = subject_id;
            all_subjects_results(sub_idx).time = time_vec;
            all_subjects_results(sub_idx).y_mw = y_mw;
            all_subjects_results(sub_idx).y_nomw = y_nomw;
            all_subjects_results(sub_idx).chanlocs = chanlocs;
            
        catch ME
            warning('Error on %s: %s', subject_id, ME.message);
        end
    end
    
    valid_idx = ~cellfun(@isempty, {all_subjects_results.subject_id});
    all_subjects_results = all_subjects_results(valid_idx);
    fprintf('\n=== Done. Processed %d subjects. ===\n', sum(valid_idx));
end

%% Processing Function
function [time_centers, y_mw, y_nomw, chanlocs] = process_combined_set(filepath, epoch_win, alpha_band)

    EEG = pop_loadset(filepath);
    chanlocs = EEG.chanlocs;
    sample_rate = EEG.srate;
    
    % Check for is_mw field
    if ~isfield(EEG.event, 'is_mw')
        error('EEG.event does not contain "is_mw" field. Run insert_events first.');
    end
    
    % READING PAGE VALIDATION 
    % We strictly want fixations between Page Start (10) and Page End (30, 40, 5)
    
    ev_types = {EEG.event.type};
    ev_lats = [EEG.event.latency];
    
    % Convert event types to numeric
    numeric_types = nan(size(ev_types));
    if isnumeric(ev_types{1})
        numeric_types = [EEG.event.type];  % Already numeric
    else
        for k=1:length(ev_types)  % Loop through event types
            val = ev_types{k};
            if ischar(val) || isstring(val)  % If string, convert to numeric
                val_clean = regexprep(char(val), '[^0-9]', '');  % Remove non-numeric characters
                if ~isempty(val_clean), numeric_types(k) = str2double(val_clean); end  % Convert to numeric
            elseif isnumeric(val)  % If numeric, keep as is
                numeric_types(k) = val;
            end
        end
    end
    
    % Define Pages
    % 10 = Start
    % 30 = End, 40 = MW Report (Stop reading), 5 = Questions (Stop reading)
    page_starts = ev_lats(numeric_types == 10);
    page_ends   = ev_lats(numeric_types == 30 | numeric_types == 40 | numeric_types == 5);
    
    valid_fs_indices = [];
    
    % Find valid Fixation Start (FS) events 
    % valid as in within a valid page window
    for i = 1:length(EEG.event)
        if strcmp(EEG.event(i).type, 'FS')
            lat = EEG.event(i).latency;
            
            % Check if inside a valid page window
            % Find the last start before this latency 
            prev_start_idx = find(page_starts < lat, 1, 'last');
            if ~isempty(prev_start_idx)
                ps = page_starts(prev_start_idx);
                
                % Find the immediate next end after that specific start
                next_end_idx = find(page_ends > ps, 1, 'first');
                if ~isempty(next_end_idx)
                    pe = page_ends(next_end_idx);
                    
                    % If fixation is before the end event, it's valid reading
                    if lat < pe
                        valid_fs_indices = [valid_fs_indices, i];
                    end
                end
            end
        end
    end
    
    fprintf('Found %d valid reading fixations\n', length(valid_fs_indices));
    
    if isempty(valid_fs_indices)
        y_mw=[]; y_nomw=[]; time_centers=[]; return; 
    end
    
    % epoching around valid fixation events
    % Create temp EEG with only valid events for pop_epoch
    EEG_Clean = EEG;
    EEG_Clean.event = EEG.event(valid_fs_indices);
    
    try
        EEG_Epoched = pop_epoch(EEG_Clean, {}, epoch_win, 'epochinfo', 'yes', 'verbose', 'no');
    catch
        y_mw=[]; y_nomw=[]; time_centers=[]; return;
    end
    
    if isempty(EEG_Epoched.data)
        y_mw=[]; y_nomw=[]; time_centers=[]; return;
    end
    
    % split into MW and non-MW epochs
    mw_idx = []; 
    nomw_idx = [];
    
    for ep = 1:EEG_Epoched.trials
        % The locking event is at latency 0. In EEG_Epoched.event, this corresponds to the FS
        % We just check the .is_mw field of the event that generated this epoch
        % pop_epoch keeps the original event structure in .epoch(n).event
        
        ep_event_indices = EEG_Epoched.epoch(ep).event;
        ep_event_lats = [EEG_Epoched.epoch(ep).eventlatency{:}];
        
        % Find the event at time 0
        zero_idx = find(abs(ep_event_lats) < 20, 1); % Tolerance
        
        if ~isempty(zero_idx)
            % Get the field from the epoched event structure
            % EEG_Epoched.event contains the subset of events
            target_event_idx = ep_event_indices(zero_idx);
            
            % Check is_mw on the ORIGINAL EEG structure using urevent if possible,
            % or rely on pop_epoch having carried the field over.
            % pop_epoch usually carries over fields
            
            if isfield(EEG_Epoched.event, 'is_mw')
               val = EEG_Epoched.event(target_event_idx).is_mw;
               if val == 1
                   mw_idx = [mw_idx, ep];
               else
                   nomw_idx = [nomw_idx, ep];
               end
            end
        end
    end
    
    fprintf('    MW Epochs: %d | OnTask Epochs: %d\n', length(mw_idx), length(nomw_idx));
    
    % To calculate power 
    data_mw = []; 
    if ~isempty(mw_idx), data_mw = EEG_Epoched.data(:,:,mw_idx); end
    
    data_nomw = [];
    if ~isempty(nomw_idx), data_nomw = EEG_Epoched.data(:,:,nomw_idx); end
    
    [y_mw, time_centers] = calc_induced_power_3d(data_mw, sample_rate, alpha_band, epoch_win);
    [y_nomw, ~] = calc_induced_power_3d(data_nomw, sample_rate, alpha_band, epoch_win);
end

%% Math Helper 
function [power_avg, time_centers] = calc_induced_power_3d(data_3d, srate, band, epoch_win)
    if isempty(data_3d), power_avg = []; time_centers = []; return; end  % If no data, return empty

    [n_ch, n_time, n_trials] = size(data_3d);  % Get the size of the data
    
    % Settings: 400ms Window / 20ms Step
    win_sec = 0.40;  % 400ms window
    step_sec = 0.043;  % 20ms step
    
    win_pts = round(win_sec * srate);  % Convert to samples
    step_pts = round(step_sec * srate);  
    
    idx_start = floor(win_pts/2) + 1;
    idx_end = n_time - ceil(win_pts/2) + 1;
    center_indices = (idx_start : step_pts : idx_end);
    n_wins = length(center_indices);
    
    raw_time = linspace(epoch_win(1), epoch_win(2), n_time);
    time_centers = raw_time(center_indices);
    
    nfft = 2^nextpow2(win_pts);  % Next power of 2 for FFT
    f = srate * (0:(nfft/2)) / nfft;  % Frequency vector
    freq_idx = f >= band(1) & f <= band(2);  % Frequency index
    
    if sum(freq_idx) == 0, power_avg = nan(n_ch, n_wins); return; end  % If no frequency in the band, return nan
    
    h_win = hamming(win_pts)';  % Hamming window
    sum_power = zeros(n_ch, n_wins);
    valid_trials = 0;
    
    % Loop Trials (Induced Power)
    for tr = 1:n_trials
        trial_data = squeeze(data_3d(:, :, tr)); 
        trial_res = nan(n_ch, n_wins);
        has_nan = false;
        
        for w = 1:n_wins
            % indexes 
            c = center_indices(w);
            i1 = round(c - floor(win_pts/2));
            i2 = round(c + ceil(win_pts/2) - 1);
            
            if i1 < 1 || i2 > n_time, continue; end  % If out of bounds, continue
            
            segment = trial_data(:, i1:i2);
            if any(isnan(segment(:))), has_nan = true; break; end
            
            % FFT
            segment = segment - mean(segment, 2);
            segment = segment .* h_win;
            Y = fft(segment, nfft, 2);
            P2 = abs(Y/win_pts);
            P1 = P2(:, 1:nfft/2+1);  % Power spectrum
            P1(:, 2:end-1) = 2*P1(:, 2:end-1);
            
            % Power -> dB
            trial_res(:, w) = 10 * log10(mean(P1(:, freq_idx).^2, 2)); 
        end
        
        if ~has_nan
            sum_power = sum_power + trial_res;
            valid_trials = valid_trials + 1;
        end
    end
    
    if valid_trials > 0
        power_avg = sum_power / valid_trials;
    else
        power_avg = nan(n_ch, n_wins);
    end
end
