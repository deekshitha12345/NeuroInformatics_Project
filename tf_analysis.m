
clear; close all; clc;
eeglab;

participant = 1;
bids_root = '.';
subject = sprintf('sub-%03d', participant);
task = 'MovieMemory';

preprocessed_file = sprintf('%s_task-%s_preprocessed_continuous.set', subject, task);
preprocessed_path = pwd;
events_file = fullfile(bids_root, subject, 'eeg', ...
    sprintf('%s_task-%s_events.tsv', subject, task));

if ~exist(fullfile(preprocessed_path, preprocessed_file), 'file')
    error('Preprocessed file not found: %s', fullfile(preprocessed_path, preprocessed_file));
end
if ~exist(events_file, 'file')
    error('Events.tsv file not found: %s', events_file);
end

tfa_channels = {'Fz', 'Pz'};
tfa_freqs = [4 50];
tfa_nfreqs = 40;
tfa_cycles = [3 0.5]; 
stat_naccu = 200;
stat_alpha = 0.05; 


ncol = 256;
mid = round(ncol/2);

cmap = zeros(ncol,3);


for i = 1:mid
    t = (i-1)/(mid-1);
    cmap(i,:) = [0*(1-t) + 0*t ,  0*(1-t) + 1*t , 1*(1-t) + 0*t];
end


for i = mid:ncol
    t = (i-mid)/(ncol-mid);
    cmap(i,:) = [0*(1-t) + 1*t ,  1*(1-t) + 0*t , 0*(1-t) + 0*t];
end


% =========================================================================
%% === PART 1: STIMULUS-LOCKED TFA ===
% =========================================================================
fprintf('\n=== STARTING PART 1: STIMULUS-LOCKED TFA ===\n');
%% --- PART 1: LOAD & PREPARE DATA ---
EEG_Stim = pop_loadset('filename', preprocessed_file, 'filepath', preprocessed_path);
fprintf('Epoching data for Stimulus-Locked analysis...\n');
epoch_events = {'startOfRememberedClipFirstWatch', ...
                'startOfRecognisedClipFirstWatch', ...
                'startOfNotRecognisedClip'};
epoch_window = [-1 10];
EEG_Stim = pop_epoch(EEG_Stim, epoch_events, epoch_window, 'newname', 'Epoched_StimLocked', 'epochinfo', 'yes');
EEG_Stim = eeg_checkset(EEG_Stim);

fprintf('Skipping ERP baseline removal (TFA does its own dB baseline).\n');
fprintf('Running final artifact rejection on epochs...\n');
EEG_Stim = pop_autorej(EEG_Stim, 'nogui', 'on', 'threshold', 100, 'startprob', 5, 'maxrej', 5, 'eegplot', 'off');

%% === PART 1: TRIAL EQUALIZATION (SUBSAMPLING) ===
fprintf('Equalizing trial counts for Stimulus-Locked analysis...\n');
eq_condNames = {'Remembered','Recognized','Forgotten'};
eq_eventNames = {'startOfRememberedClipFirstWatch', ...
                 'startOfRecognisedClipFirstWatch', ...
                 'startOfNotRecognisedClip'};
epoch_types_all = cell(1, length(EEG_Stim.epoch));
for i = 1:length(EEG_Stim.epoch)
    if iscell(EEG_Stim.epoch(i).eventtype)
        epoch_types_all{i} = EEG_Stim.epoch(i).eventtype{1};
    else
        epoch_types_all{i} = EEG_Stim.epoch(i).eventtype;
    end
end
cond_epoch_indices = cell(1, length(eq_eventNames));
for c = 1:length(eq_eventNames)
    cond_epoch_indices{c} = find(strcmpi(epoch_types_all, eq_eventNames{c}));
end
trial_counts = cellfun(@length, cond_epoch_indices);
min_trials = min(trial_counts);
fprintf('  Trial counts before equalization:\n');
for c = 1:length(eq_condNames)
    fprintf('    %s: %d\n', eq_condNames{c}, trial_counts(c));
end
if min_trials == 0
    warning('One of the conditions has 0 trials after artifact rejection. Cannot equalize.');
    PART1_SKIP = true;
else
    PART1_SKIP = false;
    fprintf('  Lowest trial count is: %d. Subsampling other conditions to match.\n', min_trials);
    all_selected_indices = [];
    for c = 1:length(cond_epoch_indices)
        current_indices = cond_epoch_indices{c};
        current_count = trial_counts(c);
        rand_indices = current_indices(randperm(current_count));
        final_indices = rand_indices(1:min_trials);
        all_selected_indices = [all_selected_indices, final_indices];
    end
    all_selected_indices = sort(all_selected_indices);
    EEG_Stim = pop_select(EEG_Stim, 'trial', all_selected_indices);
    EEG_Stim.setname = [EEG_Stim.setname '_equalized'];
    EEG_Stim = eeg_checkset(EEG_Stim);
    fprintf('  New dataset has %d total epochs (%d per condition).\n', length(all_selected_indices), min_trials);
end

% ==========================================================
if ~PART1_SKIP

    epochTypes = cell(1, length(EEG_Stim.epoch));
    for i = 1:length(EEG_Stim.epoch)
        if iscell(EEG_Stim.epoch(i).eventtype)
            epochTypes{i} = EEG_Stim.epoch(i).eventtype{1};
        else
            epochTypes{i} = EEG_Stim.epoch(i).eventtype;
        end
    end
    condIdx_Stim = cell(1,3);
    for c = 1:3
        condIdx_Stim{c} = strcmpi(epochTypes, eq_eventNames{c});
    end

    results_tfa_stim = struct();

  
    for ch_idx = 1:length(tfa_channels)
        chanName = tfa_channels{ch_idx};
        chanIdx = find(strcmpi({EEG_Stim.chanlocs.labels}, chanName));
        if isempty(chanIdx)
            warning('Channel %s not found. Skipping TFA for this channel.', chanName);
            continue;
        end
        fprintf('\n--- Running TFA for channel: %s ---\n', chanName);

      
        ERSP_data = cell(1,3);
       
        TF_trials = cell(1,3);
        TF_times = []; TF_freqs = [];

        % --- 1) Precompute TF for each condition using newtimef to get alltfX
        for c = 1:3
            fprintf('  Precomputing TF (single-trial) for condition: %s\n', eq_condNames{c});
            if sum(condIdx_Stim{c}) == 0
                TF_trials{c} = [];
                continue;
            end

            % Extract data for this channel and these trials: dims [chan x time x trials] -> we take channel row
            
            % newtimef expects data as trials in a cell to return alltfX reliably:

            % Call newtimef to compute TF per trial and get alltfX
            % Use 'plotersp','off' to not auto-plot; 'plotitc','off' too.
            % Request output: [ersp,itc,powbase,times,freqs,erspboot,itcboot,alltfX] when input is cell
            % Note: alltfX returned as [nfreqs x ntimes x ntrials]
            fprintf('    calling newtimef (this may take a moment)...\n');
            % Extract data for this channel and these trials: [time x trials]
            data_in = squeeze(EEG_Stim.data(chanIdx, :, condIdx_Stim{c}));  % [time x trials] or [1 x time x trials]
            
            data_matrix = data_in; % newtimef accepts this shape for trial-level TF
            
            [ersp_tmp, itc_tmp, powbase_tmp, times, freqs, erspboot_tmp, itcboot_tmp, alltfX] = ...
                newtimef(data_matrix, EEG_Stim.pnts, ...
                [EEG_Stim.xmin EEG_Stim.xmax] * 1000, EEG_Stim.srate, ...
                tfa_cycles, ...
                'freqs', tfa_freqs, ...
                'nfreqs', tfa_nfreqs, ...
                'baseline', [-1000 0], ...
                'basenorm', 'off', ...
                'scale', 'log', ...
                'plotitc', 'off', ...
                'plotersp', 'off');
            % alltfX is complex TF: size [nfreqs x ntimes x ntrials]
            if isempty(alltfX)
                error('newtimef did not return alltfX for channel %s condition %s. Ensure EEGLAB/newtimef version supports alltfX return for cell input.', chanName, eq_condNames{c});
            end

     
            TF_trials{c} = alltfX; 
            TF_times = times;
            TF_freqs = freqs;

            % Compute ERSP for plotting (average across trials after baseline dB normalization)
            % Compute power per trial: |alltfX|^2 ; baseline window indices in ms -> find baseline indices
            baseline_ms = [-1000 0];
            baseline_idx = find(TF_times >= baseline_ms(1) & TF_times <= baseline_ms(2));
            if isempty(baseline_idx)
                error('Baseline indices empty; check TF times and baseline window.');
            end

            % Trial-wise baseline power: mean over baseline time points
            pow_trials = abs(alltfX).^2; % [freq x time x trials]
            base_mean = mean(pow_trials(:, baseline_idx, :), 2); % [freq x 1 x trials]
            % normalize: (power / baseline_mean) then convert to dB
            base_mean = base_mean + eps;
            ersp_trials_db = 10 * log10(bsxfun(@rdivide, pow_trials, base_mean)); % freq x time x trials
            % average across trials
            ersp_avg = mean(ersp_trials_db, 3);
            ERSP_data{c} = ersp_avg;
        end

     
        figure('Name', sprintf('STIM-LOCKED TFA at %s (Equalized)', chanName), 'Position', [100 100 1200 800]);
        clim_avg = [-3 3];
        for c = 1:3
            subplot(2,3,c);
            if isempty(ERSP_data{c}), title(sprintf('%s - no data', eq_condNames{c})); continue; end
            contourf(TF_times, TF_freqs, ERSP_data{c}, 50, 'LineStyle', 'none');
            caxis(clim_avg);
            title(sprintf('%s at %s', eq_condNames{c}, chanName));
            xlabel('Time (ms)'); ylabel('Frequency (Hz)');
            xline(0,'k--');
            set(gca,'YDir','normal');
        end

   
        subplot(2,3,4);
        if ~isempty(ERSP_data{1}) && ~isempty(ERSP_data{3})
            diff_Rem_For = ERSP_data{1} - ERSP_data{3};
            contourf(TF_times, TF_freqs, diff_Rem_For, 50, 'LineStyle', 'none');
            caxis(clim_avg);
            title(sprintf('Rem - For at %s', chanName));
            xlabel('Time (ms)'); ylabel('Frequency (Hz)');
            xline(0,'k--');
            set(gca,'YDir','normal');
        else
            title('Rem - For (no data)');
        end

        subplot(2,3,5);
        if ~isempty(ERSP_data{2}) && ~isempty(ERSP_data{3})
            diff_Rec_For = ERSP_data{2} - ERSP_data{3};
            contourf(TF_times, TF_freqs, diff_Rec_For, 50, 'LineStyle', 'none');
            caxis(clim_avg);
            title(sprintf('Rec - For at %s', chanName));
            xlabel('Time (ms)'); ylabel('Frequency (Hz)');
            xline(0,'k--');
            set(gca,'YDir','normal');
        else
            title('Rec - For (no data)');
        end

        subplot(2,3,6);
        cbar = colorbar;
        cbar.Label.String = 'Power (dB vs baseline)';
        axis off;

        % === PART 1D: Extract Component Amplitudes ===
        fprintf('  Extracting TFA amplitudes for channel %s...\n', chanName);

        if strcmpi(chanName, 'Pz') && ~isempty(TF_freqs) && ~isempty(TF_times)
            alpha_freq_idx = (TF_freqs >= 8 & TF_freqs <= 20);
            alpha_time_idx = (TF_times >= 500 & TF_times <= 1000);
            for c = 1:3
                if isempty(ERSP_data{c}), continue; end
                mean_power = mean(mean(ERSP_data{c}(alpha_freq_idx, alpha_time_idx)));
                results_tfa_stim.(eq_condNames{c}).Parietal_Alpha_SME = mean_power;
            end
        end

        if strcmpi(chanName, 'Fz') && ~isempty(TF_freqs) && ~isempty(TF_times)
            gamma_freq_idx = (TF_freqs >= 30 & TF_freqs <= 50);
            gamma_time_idx = (TF_times >= 300 & TF_times <= 600);
            for c = 1:3
                if isempty(ERSP_data{c}), continue; end
                mean_power = mean(mean(ERSP_data{c}(gamma_freq_idx, gamma_time_idx)));
                results_tfa_stim.(eq_condNames{c}).Frontal_Gamma_SME = mean_power;
            end
        end

        % Single-trial TFA plots (first trial per cond)
        fprintf('  Generating single-trial TFA plots for %s...\n', chanName);
        first_rem_idx = find(condIdx_Stim{1}, 1, 'first');
        first_rec_idx = find(condIdx_Stim{2}, 1, 'first');
        first_for_idx = find(condIdx_Stim{3}, 1, 'first');
        trial_indices = [first_rem_idx, first_rec_idx, first_for_idx];
        trial_titles = {'Remembered (First Trial)', 'Recognized (First Trial)', 'Forgotten (First Trial)'};

        figure('Name', sprintf('STIM-LOCKED Single Trial TFA at %s', chanName), 'Position', [150 150 1200 400]);
        clim_single = [-10 10];

        for t_idx = 1:3
            subplot(1,3,t_idx);
            if isempty(trial_indices(t_idx))
                title(sprintf('%s - No Trial Found', trial_titles{t_idx}));
                continue;
            end
            % Find the trial position relative to the equalized dataset
            % The trial_indices vector gives epoch indices; convert to cond relative index
            cond_mask = condIdx_Stim{t_idx};
            trial_pos_list = find(cond_mask);
            % locate which position corresponds to trial_indices(t_idx)
            trial_pos = find(trial_pos_list == trial_indices(t_idx));
            if isempty(trial_pos)
                title(sprintf('%s - No Trial Found', trial_titles{t_idx}));
                continue;
            end

            % Plot the precomputed trial TF (in dB) for that trial
            alltfX = TF_trials{t_idx}; % [freq x time x trials]
            if isempty(alltfX)
                title(sprintf('%s - no TF', trial_titles{t_idx}));
                continue;
            end

          
            pow_single = abs(alltfX(:,:,trial_pos)).^2;
            baseline_idx = find(TF_times >= -1000 & TF_times <= 0);
            base_mean = mean(abs(alltfX(:, baseline_idx, trial_pos)).^2, 2) + eps; % [freq x 1]
            ersp_single_db = 10 * log10(bsxfun(@rdivide, pow_single, base_mean));
            contourf(TF_times, TF_freqs, ersp_single_db, 50, 'LineStyle', 'none');
            caxis(clim_single);
            title(sprintf('%s at %s (Trial %d)', trial_titles{t_idx}, chanName, trial_indices(t_idx)));
            xlabel('Time (ms)'); ylabel('Frequency (Hz)');
            xline(0,'k--');
            set(gca,'YDir','normal');
        end

        ax = axes('Position', [0.92 0.1 0.02 0.8]);
        cbar = colorbar(ax);
        cbar.Label.String = 'Power (dB vs baseline)';
        axis off;

        % === PART 1E: STATISTICAL VISUALIZATION (WITHIN-SUBJECT) ===
        fprintf('  Running permutation-based TFA stats for %s (this may take a moment)...\n', chanName);

     
        comparisons = {
            'Rem_vs_For', TF_trials{1}, TF_trials{3}, 'Remembered', 'Forgotten';
            'Rec_vs_For', TF_trials{2}, TF_trials{3}, 'Recognized', 'Forgotten'
        };

        for comp = 1:size(comparisons,1)
            compName = comparisons{comp,1};
            TF_A = comparisons{comp,2}; % [freq x time x nA]
            TF_B = comparisons{comp,3}; % [freq x time x nB]
            labelA = comparisons{comp,4};
            labelB = comparisons{comp,5};

            if isempty(TF_A) || isempty(TF_B)
                fprintf('    Skipping %s (insufficient data).\n', compName);
                continue;
            end

            % Convert to power (not normalized yet): pow = |TF|^2
            powA = abs(TF_A).^2; % [f x t x nA]
            powB = abs(TF_B).^2; % [f x t x nB]
            [nfreqs, ntimes, nA] = size(powA);
            [nf2, nt2, nB] = size(powB);
            if nfreqs ~= nf2 || ntimes ~= nt2
                error('TF dimension mismatch between conditions for %s at channel %s', compName, chanName);
            end

            
            baseline_idx = find(TF_times >= -1000 & TF_times <= 0);
            if isempty(baseline_idx)
                error('Baseline time indices empty for channel %s', chanName);
            end

            baseA = mean(powA(:, baseline_idx, :), 2); % [f x 1 x nA]
            baseB = mean(powB(:, baseline_idx, :), 2); % [f x 1 x nB]

            % convert to dB per trial: 10*log10(pow / baseline)
            % ensure no division by zero
            baseA = baseA + eps;
            baseB = baseB + eps;

            erspA_trials = 10 * log10(bsxfun(@rdivide, powA, baseA)); % [f x t x nA]
            erspB_trials = 10 * log10(bsxfun(@rdivide, powB, baseB)); % [f x t x nB]


            erspA_mean = mean(erspA_trials, 3);
            erspB_mean = mean(erspB_trials, 3);
            ersp_diff_obs = erspA_mean - erspB_mean;

        
            combined_trials = cat(3, erspA_trials, erspB_trials); % [f x t x nTotal]
            nTotal = size(combined_trials, 3);
            idxA = 1:nA;
            idxB = (nA+1):(nA+nB);

           
            null_diffs = zeros(nfreqs, ntimes, stat_naccu, 'single');

            fprintf('    Running %d permutations for %s...\n', stat_naccu, compName);

         
            parfor p = 1:stat_naccu
                rp = randperm(nTotal);
                selA = rp(1:nA);
                selB = rp(nA+1:nA+nB);
                perm_meanA = mean(combined_trials(:,:,selA), 3);
                perm_meanB = mean(combined_trials(:,:,selB), 3);
                null_diffs(:,:,p) = perm_meanA - perm_meanB;
            end

           
            abs_null = abs(null_diffs);
            abs_obs = abs(ersp_diff_obs);
            % p-value per pixel = proportion of nulls with abs >= abs_obs
            pvals = squeeze(mean(abs_null >= repmat(abs_obs, [1 1 stat_naccu]), 3));

            sig_mask = pvals < stat_alpha;

          
            ersp_diff_masked = ersp_diff_obs;
            ersp_diff_masked(~sig_mask) = NaN;

        
            figure('Name', sprintf('Stats: %s at %s', compName, chanName), 'Position', [100 100 1000 800]);
            clim_vals = [-3 3];
            
           
            colormap(cmap);
            
            subplot(2,2,1);
            contourf(times, freqs, erspA_mean, 40, 'LineStyle', 'none');
            title(sprintf('%s (dB)', labelA));
            xlabel('Time (ms)'); ylabel('Frequency (Hz)');
            xline(0,'k--');
            caxis(clim_vals); colormap(gca,cmap); colorbar;
            set(gca,'YDir','normal');
            
            subplot(2,2,2);
            contourf(times, freqs, erspB_mean, 40, 'LineStyle', 'none');
            title(sprintf('%s (dB)', labelB));
            xlabel('Time (ms)'); ylabel('Frequency (Hz)');
            xline(0,'k--');
            caxis(clim_vals); colormap(gca,cmap); colorbar;
            set(gca,'YDir','normal');
            
            subplot(2,2,3);
            contourf(times, freqs, ersp_diff_obs, 40, 'LineStyle', 'none');
            title(sprintf('Difference (%s - %s)', labelA, labelB));
            xlabel('Time (ms)'); ylabel('Frequency (Hz)');
            xline(0,'k--');
            caxis(clim_vals); colormap(gca,cmap); colorbar;
            set(gca,'YDir','normal');
            
            subplot(2,2,4);
            contourf(times, freqs, ersp_diff_masked, 40, 'LineStyle', 'none');
            title(sprintf('Significant Differences (p < %.2f)', stat_alpha));
            xlabel('Time (ms)'); ylabel('Frequency (Hz)');
            xline(0,'k--');
            caxis(clim_vals); colormap(gca,cmap); 
            c = colorbar; c.Label.String = 'dB (Masked)';
            set(gca,'YDir','normal');


        end 

      
        results_tfa_stim.(chanName).ERSP_avg = ERSP_data;
        results_tfa_stim.(chanName).TF_times = TF_times;
        results_tfa_stim.(chanName).TF_freqs = TF_freqs;

        fprintf('  Saving intermediate results for %s...\n', chanName);
        save(sprintf('%s_%s_TFA_stimlocked_equalized_results_%s.mat', subject, task, chanName), 'results_tfa_stim');

    end 

    fprintf('  Saving final extracted TFA results...\n');
    disp(results_tfa_stim);
    save(sprintf('%s_%s_TFA_stimlocked_equalized_results.mat', subject, task), 'results_tfa_stim');

else
    fprintf('\nSKIPPING PART 1 (STIMULUS-LOCKED TFA) due to 0 trials in a condition.\n');
end
fprintf('\n=== PART 1: STIMULUS-LOCKED TFA COMPLETE ===\n');
clear EEG_Stim condIdx_Stim ERSP_data diff_Rem_For diff_Rec_For;
