    function plot_power_spectrum(all_subjects_results, time_window, chanlocs)
% PLOT_POWER_SPECTRUM - Compares the frequency power of FRPs between Mind
% Wandering and On Task conditions using a Fast Fourier Transform (FFT).
% Generates multiple figures: one for the overall power spectrum for each
% channel, and one for bar plots of key frequency bands.
%
% Usage:
%   % Analyze and plot the power spectrum for the 0 to 500ms window
%   plot_power_spectrum(all_subjects_results, [0 0.5]);
%
% Inputs:
%   all_subjects_results - Struct array with results for each subject.
%   time_window          - A 1x2 vector with the [start end] time in seconds
%                          to analyze (e.g., [0 0.5]).

    % --- 1. Data Preparation ---
    fprintf('Preparing data and calculating grand averages...\n');
    num_subjects = numel(all_subjects_results);
    num_channels = size(all_subjects_results(1).y_mw, 1);
    time_vector = all_subjects_results(1).time;
    srate = 1 / (time_vector(2) - time_vector(1)); % Calculate sampling rate
    all_chan_labels = {chanlocs.labels};

    % Aggregate all subject data
    all_subject_data_mw = nan(num_subjects, num_channels, numel(time_vector));
    all_subject_data_nomw = nan(num_subjects, num_channels, numel(time_vector));
    for s = 1:num_subjects
        if isfield(all_subjects_results(s), 'y_mw') && ~isempty(all_subjects_results(s).y_mw)
            all_subject_data_mw(s, :, :) = all_subjects_results(s).y_mw;
            all_subject_data_nomw(s, :, :) = all_subjects_results(s).y_nomw;
        end
    end
    
    grand_avg_mw = squeeze(mean(all_subject_data_mw, 1, 'omitnan'));
    grand_avg_nomw = squeeze(mean(all_subject_data_nomw, 1, 'omitnan'));

    % --- 2. Calculate Power Spectrum using FFT ---
    fprintf('Calculating power spectrum via FFT for the time window [%.2f, %.2f]s...\n', time_window(1), time_window(2));
    
    time_indices = time_vector >= time_window(1) & time_vector <= time_window(2);
    L = sum(time_indices); % Length of the signal segment
    
    f = srate*(0:(L/2))/L; % Define the frequency vector for the FFT

    power_mw = nan(num_channels, length(f));
    power_nomw = nan(num_channels, length(f));

    for chan = 1:num_channels
        segment_mw = grand_avg_mw(chan, time_indices);
        segment_nomw = grand_avg_nomw(chan, time_indices);
        
        % --- FFT Calculation for MW ---
        Y_mw = fft(segment_mw);
        P2_mw = abs(Y_mw/L);
        P1_mw = P2_mw(1:floor(L/2)+1);
        P1_mw(2:end-1) = 2*P1_mw(2:end-1);
        power_mw(chan, :) = 10 * log10(P1_mw); % Convert to log power (dB)
        
        % --- FFT Calculation for On Task ---
        Y_nomw = fft(segment_nomw);
        P2_nomw = abs(Y_nomw/L);
        P1_nomw = P2_nomw(1:floor(L/2)+1);
        P1_nomw(2:end-1) = 2*P1_nomw(2:end-1);
        power_nomw(chan, :) = 10 * log10(P1_nomw); % Convert to log power (dB)
    end

    % --- 3. Calculate Average Power in Key Frequency Bands ---
    bands = {'Delta (1-4 Hz)', [1 4];
             'Theta (4-8 Hz)', [4 8];
             'Alpha (8-12 Hz)', [8 12];
             'Beta (12-30 Hz)', [12 30]};
         
    mean_band_power = zeros(2, size(bands, 1));
    sem_band_power = zeros(2, size(bands, 1));

    for i = 1:size(bands, 1)
        freq_idx = f >= bands{i, 2}(1) & f <= bands{i, 2}(2);
        
        band_power_mw = mean(power_mw(:, freq_idx), 2);
        band_power_nomw = mean(power_nomw(:, freq_idx), 2);
        
        mean_band_power(1, i) = mean(band_power_mw);
        sem_band_power(1, i) = std(band_power_mw) / sqrt(num_channels);
        
        mean_band_power(2, i) = mean(band_power_nomw);
        sem_band_power(2, i) = std(band_power_nomw) / sqrt(num_channels);
    end

    % --- 4. Plotting ---
    
    %% Figure 1: Overall Power Spectrum FOR EACH CHANNEL
    plots_per_figure = 9; % e.g., 3x3 grid per figure
    num_figures = ceil(num_channels / plots_per_figure);

    for fig_num = 1:num_figures
        figure('Name', sprintf('Power Spectrum per Channel (Figure %d)', fig_num), 'Color', 'w', 'Position', [50 + (fig_num-1)*50, 50, 1000, 900]);
        t_channel = tiledlayout(3, 3, 'Padding', 'compact', 'TileSpacing', 'compact');
        
        current_channels_start_idx = (fig_num - 1) * plots_per_figure + 1;
        current_channels_end_idx = min(fig_num * plots_per_figure, num_channels);
        
        for i = current_channels_start_idx:current_channels_end_idx
            chan_idx = i;
            ax_spectrum_chan = nexttile(t_channel);
            hold(ax_spectrum_chan, 'on');
            
            plot(ax_spectrum_chan, f, power_mw(chan_idx, :), 'r-', 'LineWidth', 1.5, 'DisplayName', 'Mind Wandering');
            plot(ax_spectrum_chan, f, power_nomw(chan_idx, :), 'b-', 'LineWidth', 1.5, 'DisplayName', 'On Task');
            
            grid on;
            title(all_chan_labels{chan_idx});
            xlabel('Frequency (Hz)');
            ylabel('Log Power (dB)');
            xlim([0 40]);
            
            if i == current_channels_start_idx % Add legend to first subplot of each figure
                legend('Location', 'northeast');
            end
            hold(ax_spectrum_chan, 'off');
        end
        sgtitle(t_channel, sprintf('Individual Channel Power Spectra (%.0f-%.0f ms)', time_window(1)*1000, time_window(2)*1000), 'FontSize', 14, 'FontWeight', 'bold');
    end
    
    %% Figure 2: Bar graphs for each frequency band (overall averages)
    figure('Name', 'Frequency Band Power Comparison (Overall Averages)', 'Color', 'w', 'Position', [150, 150, 900, 700]);
    t_bands = tiledlayout(2, 2, 'Padding', 'compact', 'TileSpacing', 'compact');
    
    color_mw = [0.8500, 0.3250, 0.0980];
    color_nomw = [0, 0.4470, 0.7410];
    
    for i = 1:size(bands, 1)
        ax_bar = nexttile(t_bands);
        b = bar(ax_bar, 1:2, [mean_band_power(1, i), mean_band_power(2, i)], 'FaceColor', 'flat');
        b.CData(1,:) = color_mw;
        b.CData(2,:) = color_nomw;
        
        hold(ax_bar, 'on');
        errorbar(ax_bar, 1:2, [mean_band_power(1, i), mean_band_power(2, i)], ...
                 [sem_band_power(1, i), sem_band_power(2, i)], ...
                 'k.', 'LineWidth', 1.5);
        hold(ax_bar, 'off');
        
        set(ax_bar, 'XTickLabel', {'MW', 'On Task'});
        ylabel('Mean Log Power (dB)');
        title(bands{i, 1});
        grid on;
    end
    sgtitle(t_bands, sprintf('Overall Average Band Power Comparison (%.0f-%.0f ms)', time_window(1)*1000, time_window(2)*1000), 'FontSize', 14, 'FontWeight', 'bold');
    
    fprintf('--- All power spectrum visualizations complete. ---\n');
end