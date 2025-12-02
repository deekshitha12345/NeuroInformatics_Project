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
% =========================================================================
%% === PART 1: STIMULUS-LOCKED ANALYSIS (Main Hypothesis) ===
% =========================================================================
fprintf('\n=== STARTING PART 1: STIMULUS-LOCKED ANALYSIS ===\n');
EEG_Stim = pop_loadset('filename', preprocessed_file, 'filepath', preprocessed_path);

fprintf('Epoching data for Stimulus-Locked analysis...\n');
epoch_events = {'startOfRememberedClipFirstWatch', ...
                'startOfRecognisedClipFirstWatch', ...
                'startOfNotRecognisedClip'};
epoch_window = [-1 3]; 
EEG_Stim = pop_epoch(EEG_Stim, epoch_events, epoch_window, 'newname', 'Epoched_StimLocked', 'epochinfo', 'yes');
EEG_Stim = eeg_checkset(EEG_Stim);

fprintf('Applying baseline correction (Baseline: -1000ms to 0ms)\n');
baseline_window = [-1000 0]; 
EEG_Stim = pop_rmbase(EEG_Stim, baseline_window);
EEG_Stim = eeg_checkset(EEG_Stim);

fprintf('Running final artifact rejection on epochs...\n');
EEG_Stim = pop_autorej(EEG_Stim, 'nogui', 'on', 'threshold', 100, 'startprob', 5, 'maxrej', 5, 'eegplot', 'off');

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
  
    all_selected_indices = sort(all_selected_indices); % Sort them to keep order
    EEG_Stim = pop_select(EEG_Stim, 'trial', all_selected_indices);
    EEG_Stim.setname = [EEG_Stim.setname '_equalized'];
    EEG_Stim = eeg_checkset(EEG_Stim);
    fprintf('  New dataset has %d total epochs (%d per condition).\n', length(all_selected_indices), min_trials);
end
% ==========================================================
    %% === PART 1: STEP A (Basic ERP Plot) ===
    fprintf('Part 1, Step A: Plotting basic ERPs at Fz and Pz...\n');
    condNames = {'Remembered','Recognized','Forgotten'};
    eventNames = {'startOfRememberedClipFirstWatch', ...
                  'startOfRecognisedClipFirstWatch', ...
                  'startOfNotRecognisedClip'};
                  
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
        condIdx_Stim{c} = strcmpi(epochTypes, eventNames{c}); 
        fprintf('  %s trials: %d\n', condNames{c}, sum(condIdx_Stim{c}));
    end
   
    plot_channels = {'Fz', 'Pz'};
    plot_chan_idx = []; 
    for ch = 1:length(plot_channels)
        chanName = plot_channels{ch};
        chanIdx = find(strcmpi({EEG_Stim.chanlocs.labels}, chanName));
        if isempty(chanIdx)
            warning('Channel %s not found, falling back.', chanName);
            if ch == 1, chanIdx = 10; else, chanIdx = 32; end % fallback
        end
        plot_chan_idx(ch) = chanIdx; 
        ERP = zeros(3, EEG_Stim.pnts);
        for c = 1:3
            if sum(condIdx_Stim{c}) > 0
                ERP(c,:) = mean(EEG_Stim.data(chanIdx,:,condIdx_Stim{c}), 3);
            end
        end
        t = EEG_Stim.times;
        figure('Name', sprintf('STIMULUS-LOCKED: Basic ERPs at %s', chanName));
        plot(t, ERP(1,:), 'b', 'LineWidth', 2); hold on;
        plot(t, ERP(2,:), 'g', 'LineWidth', 2);
        plot(t, ERP(3,:), 'r', 'LineWidth', 2);
        yline(0,'k--');
        xline(0,'k--');
        xlabel('Time (ms)'); ylabel('Voltage (μV)');
        title(sprintf('Stimulus-Locked ERPs at %s (Equalized)', EEG_Stim.chanlocs(chanIdx).labels));
        legend('Remembered','Recognized','Forgotten');
        grid on;
    end
    
    %% === PART 1: STEP B.1 (Bootstrap CIs at Pz) ===
    fprintf('Part 1, Step B.1: Bootstrapping CIs at Pz...\n');
    chanIdx_Pz = plot_chan_idx(2); 
    chanLabel_Pz = EEG_Stim.chanlocs(chanIdx_Pz).labels;
    nBoot = 1000;
    ntime = EEG_Stim.pnts;
    ERP_Pz = zeros(3, ntime); 
    ci_lower_Pz = zeros(3, ntime);
    ci_upper_Pz = zeros(3, ntime);
    for c = 1:3
        nTrials = sum(condIdx_Stim{c});
        if nTrials == 0, continue; end
        if nTrials > 1
            trials = squeeze(EEG_Stim.data(chanIdx_Pz,:,condIdx_Stim{c}))'; % [nTrials, nTime]
        else
            trials = squeeze(EEG_Stim.data(chanIdx_Pz,:,condIdx_Stim{c}));
            trials = trials(:)'; % Force to [1, nTime]
        end
        ERP_Pz(c,:) = mean(trials, 1); % Store the mean
        bootERPs = zeros(nBoot, ntime);
        for b = 1:nBoot
            sampleIdx = randsample(nTrials, nTrials, true);
            bootERPs(b,:) = mean(trials(sampleIdx,:), 1);
        end
        ci_lower_Pz(c,:) = prctile(bootERPs, 2.5);
        ci_upper_Pz(c,:) = prctile(bootERPs, 97.5);
        fprintf('  %s: CI computed for Pz\n', condNames{c});
    end
    figure('Name', sprintf('STIMULUS-LOCKED: CIs at %s', chanLabel_Pz)); hold on;
    colors = {'b','g','r'};
    t = EEG_Stim.times;
    for c = 1:3
        t = reshape(t, 1, []);
        ERPc = reshape(ERP_Pz(c,:), 1, []);
        ciL = reshape(ci_lower_Pz(c,:), 1, []);
        ciU = reshape(ci_upper_Pz(c,:), 1, []);
        fill([t fliplr(t)], [ciL fliplr(ciU)], colors{c}, 'FaceAlpha', 0.15, 'EdgeColor', 'none');
        plot(t, ERPc, colors{c}, 'LineWidth', 2);
    end
    yline(0,'k--');
    xline(0,'k--');
    xlabel('Time (ms)'); ylabel('Voltage (\muV)');
    title(sprintf('Stimulus-Locked ERPs with CIs at %s (Equalized)', chanLabel_Pz));
    legend('Remembered CI','Recognized CI','Forgotten CI','Remembered','Recognized','Forgotten', 'Location', 'best');
    grid on;
    
    %% === PART 1: STEP B.2 (Bootstrap CIs at Fz) ===
    fprintf('Part 1, Step B.2: Bootstrapping CIs at Fz...\n');
    chanIdx_Fz = plot_chan_idx(1); % Use Fz index from Step A
    chanLabel_Fz = EEG_Stim.chanlocs(chanIdx_Fz).labels;
    nBoot = 1000;
    ntime = EEG_Stim.pnts;
    ERP_Fz = zeros(3, ntime); 
    ci_lower_Fz = zeros(3, ntime);
    ci_upper_Fz = zeros(3, ntime);
    for c = 1:3
        nTrials = sum(condIdx_Stim{c});
        if nTrials == 0, continue; end
        if nTrials > 1
            trials = squeeze(EEG_Stim.data(chanIdx_Fz,:,condIdx_Stim{c}))'; % [nTrials, nTime]
        else
            trials = squeeze(EEG_Stim.data(chanIdx_Fz,:,condIdx_Stim{c}));
            trials = trials(:)'; % Force to [1, nTime]
        end
        ERP_Fz(c,:) = mean(trials, 1); % Store the mean
        bootERPs = zeros(nBoot, ntime);
        for b = 1:nBoot
            sampleIdx = randsample(nTrials, nTrials, true);
            bootERPs(b,:) = mean(trials(sampleIdx,:), 1);
        end
        ci_lower_Fz(c,:) = prctile(bootERPs, 2.5);
        ci_upper_Fz(c,:) = prctile(bootERPs, 97.5);
        fprintf('  %s: CI computed for Fz\n', condNames{c});
    end
    figure('Name', sprintf('STIMULUS-LOCKED: CIs at %s', chanLabel_Fz)); hold on;
    colors = {'b','g','r'};
    t = EEG_Stim.times;
    for c = 1:3
        t = reshape(t, 1, []);
        ERPc = reshape(ERP_Fz(c,:), 1, []);
        ciL = reshape(ci_lower_Fz(c,:), 1, []);
        ciU = reshape(ci_upper_Fz(c,:), 1, []);
        fill([t fliplr(t)], [ciL fliplr(ciU)], colors{c}, 'FaceAlpha', 0.15, 'EdgeColor', 'none');
        plot(t, ERPc, colors{c}, 'LineWidth', 2);
    end
    yline(0,'k--');
    xline(0,'k--');
    xlabel('Time (ms)'); ylabel('Voltage (\muV)');
    title(sprintf('Stimulus-Locked ERPs with CIs at %s (Equalized)', chanLabel_Fz));
    legend('Remembered CI','Recognized CI','Forgotten CI','Remembered','Recognized','Forgotten', 'Location', 'best');
    grid on;
    
    %% === PART 1: STEP C.1 (Difference Waves at Pz) ===
    fprintf('Part 1, Step C.1: Calculating Difference Waves at Pz...\n');
    chanLabel = chanLabel_Pz;
    nBoot = 2000; alpha = 0.05; times = EEG_Stim.times; ntime = length(times);
    % Prepare trial matrices for Pz
    nTrialsA = sum(condIdx_Stim{1});
    nTrialsB = sum(condIdx_Stim{3});
    nTrialsC = sum(condIdx_Stim{2});
    if nTrialsA > 1
        trialsA = squeeze(EEG_Stim.data(chanIdx_Pz, :, condIdx_Stim{1}))';
    elseif nTrialsA == 1
        trialsA = squeeze(EEG_Stim.data(chanIdx_Pz, :, condIdx_Stim{1})); trialsA = trialsA(:)';
    else, trialsA = []; end
    if nTrialsB > 1
        trialsB = squeeze(EEG_Stim.data(chanIdx_Pz, :, condIdx_Stim{3}))';
    elseif nTrialsB == 1
        trialsB = squeeze(EEG_Stim.data(chanIdx_Pz, :, condIdx_Stim{3})); trialsB = trialsB(:)';
    else, trialsB = []; end
    if nTrialsC > 1
        trialsC = squeeze(EEG_Stim.data(chanIdx_Pz, :, condIdx_Stim{2}))';
    elseif nTrialsC == 1
        trialsC = squeeze(EEG_Stim.data(chanIdx_Pz, :, condIdx_Stim{2})); trialsC = trialsC(:)';
    else, trialsC = []; end
    
    nA = size(trialsA,1); nB = size(trialsB,1); nC = size(trialsC,1);
    fprintf('  Trial counts (Pz): Rem=%d, Rec=%d, NotRec=%d\n', nA, nC, nB);
    pairs = { {'Remembered','NotRecognised', trialsA, trialsB}, ...
              {'Recognised','NotRecognised', trialsC, trialsB}, ...
              {'Remembered','Recognised', trialsA, trialsC} };
    pairLabels = {'Rem - NotRec','Rec - NotRec','Rem - Rec'};
    colors = {[0 0.4470 0.7410],[0 0.6 0.2],[0.85 0.33 0.1]};
    diff_mean_all = nan(numel(pairs), ntime);
    diff_ciL_all  = nan(numel(pairs), ntime);
    diff_ciU_all  = nan(numel(pairs), ntime);
    fprintf('  Bootstrapping Pz difference waves...\n');
    for p = 1:numel(pairs)
        dataA = pairs{p}{3}; dataB = pairs{p}{4};
        if isempty(dataA) || isempty(dataB), continue; end
        nA = size(dataA,1); nB = size(dataB,1);
        bootdiff = nan(nBoot, ntime);
        for b = 1:nBoot
            sa = randsample(nA, nA, true); sb = randsample(nB, nB, true);
            ma = mean(dataA(sa,:), 1); mb = mean(dataB(sb,:), 1);
            bootdiff(b,:) = ma - mb;
        end
        diff_mean_all(p,:) = mean(bootdiff, 1);
        diff_ciL_all(p,:)  = prctile(bootdiff, 100*(alpha/2), 1);
        diff_ciU_all(p,:)  = prctile(bootdiff, 100*(1-alpha/2), 1);
    end
    figure('Name','STIMULUS-LOCKED: Difference waves (Pz)','Position',[200 200 900 900]);
    for p = 1:numel(pairs)
        subplot(numel(pairs),1,p); hold on;
        t = reshape(times,1,[]);
        dmean = reshape(diff_mean_all(p,:),1,[]);
        dL = reshape(diff_ciL_all(p,:),1,[]);
        dU = reshape(diff_ciU_all(p,:),1,[]);
        if all(isnan(dmean)), continue; end
        fill([t fliplr(t)], [dL fliplr(dU)], colors{p}, 'FaceAlpha', 0.18, 'EdgeColor','none');
        plot(t, dmean, 'Color', colors{p}, 'LineWidth', 1.8);
        yline(0,'k--');
        sig_mask = (dL > 0) | (dU < 0);
        if any(sig_mask)
            dmask = double(sig_mask); dmask = [0 dmask 0]; edges = diff(dmask);
            starts = find(edges == 1); stops  = find(edges == -1)-1;
            for k=1:length(starts)
                x1 = t(starts(k)); x2 = t(stops(k)); yl = ylim;
                patch_x = [x1 x2 x2 x1];
                patch_y = [yl(1) yl(1) yl(1)+0.15*(yl(2)-yl(1)) yl(1)+0.15*(yl(2)-yl(1))];
                patch(patch_x, patch_y, colors{p}, 'FaceAlpha', 0.25, 'EdgeColor','none');
            end
        end
        xlabel('Time (ms)'); ylabel('Voltage (uV)');
        title(sprintf('%s at %s (Equalized)', pairLabels{p}, chanLabel_Pz));
        xlim([min(times) max(times)]); grid on;
    end
    legend('95% CI','Difference Mean','Location','best');
    
    % Quantify Pz mean amplitude
    fn400_win = [300 500]; lpe_win = [500 700];
    fn_idx = find(times >= fn400_win(1) & times <= fn400_win(2));
    lpe_idx = find(times >= lpe_win(1) & times <= lpe_win(2));
    fprintf('\n  Pz Difference mean amplitudes (uV):\n');
    for p = 1:numel(pairs)
        dmean = diff_mean_all(p,:);
        if all(isnan(dmean)), continue; end
        fn_val = mean(dmean(fn_idx)); lpe_val = mean(dmean(lpe_idx));
        fprintf('  %s (Pz): FN400 mean = %.3f uV, LPE mean = %.3f uV\n', pairLabels{p}, fn_val, lpe_val);
        
        % Calculate mean CI in the window
        fn_ciL = mean(diff_ciL_all(p, fn_idx));
        fn_ciU = mean(diff_ciU_all(p, fn_idx));
        lpe_ciL = mean(diff_ciL_all(p, lpe_idx));
        lpe_ciU = mean(diff_ciU_all(p, lpe_idx));
        
        % Check if CI crosses zero (sign of non-significance)
        fn_sig = (fn_ciL > 0 && fn_ciU > 0) || (fn_ciL < 0 && fn_ciU < 0);
        lpe_sig = (lpe_ciL > 0 && lpe_ciU > 0) || (lpe_ciL < 0 && lpe_ciU < 0);
        
        if fn_sig
            fprintf('    > Significance in FN400 window: YES (Mean CI: [%.2f %.2f])\n', fn_ciL, fn_ciU);
        else
            fprintf('    > Significance in FN400 window: NO (Mean CI: [%.2f %.2f])\n', fn_ciL, fn_ciU);
        end
        if lpe_sig
            fprintf('    > Significance in LPE window: YES (Mean CI: [%.2f %.2f])\n', lpe_ciL, lpe_ciU);
        else
            fprintf('    > Significance in LPE window: NO (Mean CI: [%.2f %.2f])\n', lpe_ciL, lpe_ciU);
        end

    end
    
    %% === PART 1: STEP C.2 (Difference Waves at Fz) ===
    fprintf('Part 1, Step C.2: Calculating Difference Waves at Fz...\n');
    chanLabel = chanLabel_Fz;
    nBoot = 2000; alpha = 0.05; times = EEG_Stim.times; ntime = length(times);
    % Prepare trial matrices for Fz
    nTrialsA = sum(condIdx_Stim{1});
    nTrialsB = sum(condIdx_Stim{3});
    nTrialsC = sum(condIdx_Stim{2});
    if nTrialsA > 1
        trialsA = squeeze(EEG_Stim.data(chanIdx_Fz, :, condIdx_Stim{1}))';
    elseif nTrialsA == 1
        trialsA = squeeze(EEG_Stim.data(chanIdx_Fz, :, condIdx_Stim{1})); trialsA = trialsA(:)';
    else, trialsA = []; end
    if nTrialsB > 1
        trialsB = squeeze(EEG_Stim.data(chanIdx_Fz, :, condIdx_Stim{3}))';
    elseif nTrialsB == 1
        trialsB = squeeze(EEG_Stim.data(chanIdx_Fz, :, condIdx_Stim{3})); trialsB = trialsB(:)';
    else, trialsB = []; end
    if nTrialsC > 1
        trialsC = squeeze(EEG_Stim.data(chanIdx_Fz, :, condIdx_Stim{2}))';
    elseif nTrialsC == 1
        trialsC = squeeze(EEG_Stim.data(chanIdx_Fz, :, condIdx_Stim{2})); trialsC = trialsC(:)';
    else, trialsC = []; end
    
    nA = size(trialsA,1); nB = size(trialsB,1); nC = size(trialsC,1);
    fprintf('  Trial counts (Fz): Rem=%d, Rec=%d, NotRec=%d\n', nA, nC, nB);
    pairs = { {'Remembered','NotRecognised', trialsA, trialsB}, ...
              {'Recognised','NotRecognised', trialsC, trialsB}, ...
              {'Remembered','Recognised', trialsA, trialsC} };
    pairLabels = {'Rem - NotRec','Rec - NotRec','Rem - Rec'};
    colors = {[0 0.4470 0.7410],[0 0.6 0.2],[0.85 0.33 0.1]};
    diff_mean_all_Fz = nan(numel(pairs), ntime);
    diff_ciL_all_Fz  = nan(numel(pairs), ntime);
    diff_ciU_all_Fz  = nan(numel(pairs), ntime);
    fprintf('  Bootstrapping Fz difference waves...\n');
    for p = 1:numel(pairs)
        dataA = pairs{p}{3}; dataB = pairs{p}{4};
        if isempty(dataA) || isempty(dataB), continue; end
        nA = size(dataA,1); nB = size(dataB,1);
        bootdiff = nan(nBoot, ntime);
        for b = 1:nBoot
            sa = randsample(nA, nA, true); sb = randsample(nB, nB, true);
            ma = mean(dataA(sa,:), 1); mb = mean(dataB(sb,:), 1);
            bootdiff(b,:) = ma - mb;
        end
        diff_mean_all_Fz(p,:) = mean(bootdiff, 1);
        diff_ciL_all_Fz(p,:)  = prctile(bootdiff, 100*(alpha/2), 1);
        diff_ciU_all_Fz(p,:)  = prctile(bootdiff, 100*(1-alpha/2), 1);
    end
    % Plot Fz difference waves
    figure('Name','STIMULUS-LOCKED: Difference waves (Fz)','Position',[200 200 900 900]);
    for p = 1:numel(pairs)
        subplot(numel(pairs),1,p); hold on;
        t = reshape(times,1,[]);
        dmean = reshape(diff_mean_all_Fz(p,:),1,[]);
        dL = reshape(diff_ciL_all_Fz(p,:),1,[]);
        dU = reshape(diff_ciU_all_Fz(p,:),1,[]);
        if all(isnan(dmean)), continue; end
        fill([t fliplr(t)], [dL fliplr(dU)], colors{p}, 'FaceAlpha', 0.18, 'EdgeColor','none');
        plot(t, dmean, 'Color', colors{p}, 'LineWidth', 1.8);
        yline(0,'k--');
        sig_mask = (dL > 0) | (dU < 0);
        if any(sig_mask)
            dmask = double(sig_mask); dmask = [0 dmask 0]; edges = diff(dmask);
            starts = find(edges == 1); stops  = find(edges == -1)-1;
            for k=1:length(starts)
                x1 = t(starts(k)); x2 = t(stops(k)); yl = ylim;
                patch_x = [x1 x2 x2 x1];
                patch_y = [yl(1) yl(1) yl(1)+0.15*(yl(2)-yl(1)) yl(1)+0.15*(yl(2)-yl(1))];
                patch(patch_x, patch_y, colors{p}, 'FaceAlpha', 0.25, 'EdgeColor','none');
            end
        end
        xlabel('Time (ms)'); ylabel('Voltage (uV)');
        title(sprintf('%s at %s (Equalized)', pairLabels{p}, chanLabel_Fz));
        xlim([min(times) max(times)]); grid on;
    end
    legend('95% CI','Difference Mean','Location','best');
    
    % Quantify Fz mean amplitude
    fprintf('\n  Fz Difference mean amplitudes (uV):\n');
    for p = 1:numel(pairs)
        dmean = diff_mean_all_Fz(p,:);
        if all(isnan(dmean)), continue; end
        fn_val = mean(dmean(fn_idx)); lpe_val = mean(dmean(lpe_idx));
        fprintf('  %s (Fz): FN400 mean = %.3f uV, LPE mean = %.3f uV\n', pairLabels{p}, fn_val, lpe_val);
        
        % Calculate mean CI in the window
        fn_ciL = mean(diff_ciL_all_Fz(p, fn_idx));
        fn_ciU = mean(diff_ciU_all_Fz(p, fn_idx));
        lpe_ciL = mean(diff_ciL_all_Fz(p, lpe_idx));
        lpe_ciU = mean(diff_ciU_all_Fz(p, lpe_idx));
        
        % Check if CI crosses zero (sign of non-significance)
        fn_sig = (fn_ciL > 0 && fn_ciU > 0) || (fn_ciL < 0 && fn_ciU < 0);
        lpe_sig = (lpe_ciL > 0 && lpe_ciU > 0) || (lpe_ciL < 0 && lpe_ciU < 0);
        
        if fn_sig
            fprintf('    > Significance in FN400 window: YES (Mean CI: [%.2f %.2f])\n', fn_ciL, fn_ciU);
        else
            fprintf('    > Significance in FN400 window: NO (Mean CI: [%.2f %.2f])\n', fn_ciL, fn_ciU);
        end
        if lpe_sig
            fprintf('    > Significance in LPE window: YES (Mean CI: [%.2f %.2f])\n', lpe_ciL, lpe_ciU);
        else
            fprintf('    > Significance in LPE window: NO (Mean CI: [%.2f %.2f])\n', lpe_ciL, lpe_ciU);
        end

    end
    
    %% === PART 1: STEP D (Extract Component Amplitudes) ===
    fprintf('Part 1, Step D: Extracting Component Amplitudes for Group Analysis (Equalized)...\n');
    times = EEG_Stim.times;
    fn400_win = [300 500]; lpp_win = [500 800]; % Use LPP window as per your code
    fn_idx = find(times >= fn400_win(1) & times <= fn400_win(2));
    lpp_idx = find(times >= lpp_win(1) & times <= lpp_win(2));
    fn400_chans = {'Fz','FCz','Cz'};
    lpp_chans   = {'Pz','CPz','CP1','CP2'};
    fn400_idx = [];
    for i=1:length(fn400_chans)
        c = find(strcmpi({EEG_Stim.chanlocs.labels}, fn400_chans{i}));
        if ~isempty(c), fn400_idx(end+1) = c; end
    end
    lpp_idx_ch = [];
    for i=1:length(lpp_chans)
        c = find(strcmpi({EEG_Stim.chanlocs.labels}, lpp_chans{i}));
        if ~isempty(c), lpp_idx_ch(end+1) = c; end
    end
    fprintf('  FN400 electrodes found: %s\n', strjoin({EEG_Stim.chanlocs(fn400_idx).labels}, ', '));
    fprintf('  LPP electrodes found:   %s\n', strjoin({EEG_Stim.chanlocs(lpp_idx_ch).labels}, ', '));
    results_stim = struct();
    for c = 1:3
        epIdx = condIdx_Stim{c};
        if sum(epIdx) == 0, continue; end
        fn_erp = squeeze(mean(EEG_Stim.data(fn400_idx, :, epIdx), 3));
        lpp_erp = squeeze(mean(EEG_Stim.data(lpp_idx_ch, :, epIdx), 3));
        
        fn400_val = mean(mean(fn_erp(:, fn_idx), 2));
        lpp_val   = mean(mean(lpp_erp(:, lpp_idx), 2));
        
        results_stim.(condNames{c}).FN400 = fn400_val;
        results_stim.(condNames{c}).LPP   = lpp_val;
        
        fprintf('  %s: FN400 = %.3f uV, LPP = %.3f uV\n', ...
            condNames{c}, fn400_val, lpp_val);
    end
    % Save results
    save(sprintf('%s_%s_ERP_stimlocked_equalized_results.mat', subject, task), 'results_stim');
    
fprintf('\n=== PART 1: STIMULUS-LOCKED ANALYSIS COMPLETE ===\n');

clear EEG_Stim condIdx_Stim ERP ERP_Pz ERP_Fz ci_lower_Pz ci_upper_Pz ci_lower_Fz ci_upper_Fz trialsA trialsB trialsC;
% =========================================================================
%% === PART 2: RESPONSE-LOCKED ANALYSIS (Secondary Hypothesis) ===
% =========================================================================
fprintf('\n=== STARTING PART 2: RESPONSE-LOCKED ANALYSIS ===\n');
%% --- PART 2: LOAD & PREPARE DATA ---
EEG_Resp = pop_loadset('filename', preprocessed_file, 'filepath', preprocessed_path);
events_table = readtable(events_file, 'FileType', 'text', 'Delimiter', '\t');
% 1. INJECT "MOMENT OF RECOGNITION" EVENTS
fprintf('Injecting response-locked events...\n');
stim_col_name = 'stim_file';
rt_map = containers.Map();
all_rts = [];
second_watch_indices = find(strcmp(events_table.trial_type, 'startOfSecondWatch'));
for i = 1:length(second_watch_indices)
    idx = second_watch_indices(i);
    stim_id = events_table.(stim_col_name){idx};
    click_found = false;
    current_rt = NaN;
    for j = (idx+1):height(events_table)
        type = events_table.trial_type{j};
        if contains(type, 'startOf'), break; end
        if strcmp(type, 'recognitionClick') || strcmp(type, 'firstRecognitionClick')
            current_rt = events_table.onset(j) - events_table.onset(idx);
            click_found = true;
            break; 
        end
    end
    if click_found
        rt_map(stim_id) = current_rt;
        all_rts = [all_rts, current_rt];
    end
end
avg_rt = median(all_rts);
fprintf('  Median Reaction Time: %.3f s\n', avg_rt);
new_event_list = []; 
original_event_count = length(EEG_Resp.event); 

for i = 1:original_event_count 
    
    type = EEG_Resp.event(i).type;
    
    if strcmp(type, 'startOfRememberedClipFirstWatch') || ...
       strcmp(type, 'startOfRecognisedClipFirstWatch') || ...
       strcmp(type, 'startOfNotRecognisedClip')
   
       
        if ~isfield(EEG_Resp.event(i), 'stim_file')
            warning('Event structure is missing "stim_file" field. Run preprocessing again.');
            continue;
        end
        
        stim_id = EEG_Resp.event(i).stim_file; 
        original_latency = EEG_Resp.event(i).latency;
        
        % Determine the Time Offset (RT)
        offset_sec = 0;
        if isKey(rt_map, stim_id)
            offset_sec = rt_map(stim_id);
        else
            offset_sec = avg_rt; % Use median for Forgotten/missed
        end
        
       
        new_event_data = EEG_Resp.event(i); 
        
  
        new_event_data.type = ['LOCKED_' type]; 
        new_event_data.latency = original_latency + (offset_sec * EEG_Resp.srate);
        
     
        if isfield(new_event_data, 'code') % Check if 'code' field exists
            new_event_data.code = 'LOCKED'; % Or 999 if you prefer a number
        end
        
     
        new_event_data.duration = 0;

        if isfield(new_event_data, 'epoch')
            new_event_data = rmfield(new_event_data, 'epoch');
        end
       
        
        new_event_list = [new_event_list, new_event_data];
    end
end

if ~isempty(new_event_list)
    EEG_Resp.event = [EEG_Resp.event, new_event_list];
    EEG_Resp = eeg_checkset(EEG_Resp);
    fprintf('  Added %d new response-locked events.\n', length(new_event_list));
else
    fprintf('  No new response-locked events were added.\n');
end

% 2. EPOCHING (Response-Locked)
fprintf('Epoching data for Response-Locked analysis...\n');
epoch_events_locked = {'LOCKED_startOfRememberedClipFirstWatch', ...
                       'LOCKED_startOfRecognisedClipFirstWatch', ...
                       'LOCKED_startOfNotRecognisedClip'};
epoch_window = [-2 1]; 
EEG_Resp = pop_epoch(EEG_Resp, epoch_events_locked, epoch_window, 'newname', 'Epoched_RespLocked', 'epochinfo', 'yes');
EEG_Resp = eeg_checkset(EEG_Resp);
% 3. BASELINE CORRECTION (Response-Locked)
fprintf('Applying baseline correction (Baseline: -2000ms to -1500ms)\n');
baseline_window = [-2000 -1500]; 
EEG_Resp = pop_rmbase(EEG_Resp, baseline_window);
EEG_Resp = eeg_checkset(EEG_Resp);
% 4. FINAL ARTIFACT REJECTION
fprintf('Running final artifact rejection on epochs...\n');
EEG_Resp = pop_autorej(EEG_Resp, 'nogui', 'on', 'threshold', 100, 'startprob', 5, 'maxrej', 5, 'eegplot', 'off');
%% === PART 2: TRIAL EQUALIZATION (SUBSAMPLING) ===
fprintf('Equalizing trial counts for Response-Locked analysis...\n');
eq_condNames = {'Remembered','Recognized','Forgotten'};
eq_eventNames = {'LOCKED_startOfRememberedClipFirstWatch', ...
                 'LOCKED_startOfRecognisedClipFirstWatch', ...
                 'LOCKED_startOfNotRecognisedClip'};
epoch_types_all = cell(1, length(EEG_Resp.epoch));
for i = 1:length(EEG_Resp.epoch)
    if iscell(EEG_Resp.epoch(i).eventtype)
        epoch_types_all{i} = EEG_Resp.epoch(i).eventtype{1};
    else
        epoch_types_all{i} = EEG_Resp.epoch(i).eventtype;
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
    PART2_SKIP = true;
else
    PART2_SKIP = false;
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
    EEG_Resp = pop_select(EEG_Resp, 'trial', all_selected_indices);
    EEG_Resp.setname = [EEG_Resp.setname '_equalized'];
    EEG_Resp = eeg_checkset(EEG_Resp);
    fprintf('  New dataset has %d total epochs (%d per condition).\n', length(all_selected_indices), min_trials);
end
% ==========================================================
if ~PART2_SKIP
    %% === PART 2: STEP A (Basic ERP Plot at Pz) ===
    fprintf('Part 2, Step A: Plotting basic ERPs at Pz...\n');
    condNames = {'Remembered','Recognized','Forgotten'};
    eventNames_Locked = {'LOCKED_startOfRememberedClipFirstWatch', ...
                         'LOCKED_startOfRecognisedClipFirstWatch', ...
                         'LOCKED_startOfNotRecognisedClip'};
                         
    epochTypes = cell(1, length(EEG_Resp.epoch));
    for i = 1:length(EEG_Resp.epoch)
        if iscell(EEG_Resp.epoch(i).eventtype)
            epochTypes{i} = EEG_Resp.epoch(i).eventtype{1};
        else
            epochTypes{i} = EEG_Resp.epoch(i).eventtype;
        end
    end
    
    condIdx_Resp = cell(1,3);
    for c = 1:3
        condIdx_Resp{c} = strcmpi(epochTypes, eventNames_Locked{c}); 
        fprintf('  %s trials: %d\n', condNames{c}, sum(condIdx_Resp{c}));
    end
    chanName = 'Pz';
    chanIdx_Pz = find(strcmpi({EEG_Resp.chanlocs.labels}, chanName));
    if isempty(chanIdx_Pz), chanIdx_Pz = 32; end % fallback
    chanLabel_Pz = EEG_Resp.chanlocs(chanIdx_Pz).labels;
    ERP_Pz = zeros(3, EEG_Resp.pnts);
    for c = 1:3
        if sum(condIdx_Resp{c}) > 0
            ERP_Pz(c,:) = mean(EEG_Resp.data(chanIdx_Pz,:,condIdx_Resp{c}), 3);
        end
    end
    t = EEG_Resp.times;
    figure('Name', sprintf('RESPONSE-LOCKED: Basic ERPs at %s', chanLabel_Pz));
    plot(t, ERP_Pz(1,:), 'b', 'LineWidth', 2); hold on;
    plot(t, ERP_Pz(2,:), 'g', 'LineWidth', 2);
    plot(t, ERP_Pz(3,:), 'r', 'LineWidth', 2);
    yline(0,'k--');
    xline(0,'k-', 'LineWidth', 1.5, 'Label', 'Click'); % Mark the click
    xlabel('Time relative to Click (ms)'); ylabel('Voltage (μV)');
    title(sprintf('Response-Locked ERPs at %s (Equalized)', chanLabel_Pz));
    legend('Remembered','Recognized','Forgotten (Imputed)');
    grid on;
    %% === PART 2: STEP B (Bootstrap CIs at Pz) ===
    fprintf('Part 2, Step B: Bootstrapping CIs at Pz...\n');
    nBoot = 1000;
    ntime = EEG_Resp.pnts;
    ci_lower = zeros(3, ntime);
    ci_upper = zeros(3, ntime);
    for c = 1:3
        nTrials = sum(condIdx_Resp{c});
        if nTrials == 0, continue; end
        if nTrials > 1
            trials = squeeze(EEG_Resp.data(chanIdx_Pz,:,condIdx_Resp{c}))'; 
        else
            trials = squeeze(EEG_Resp.data(chanIdx_Pz,:,condIdx_Resp{c}));
            trials = trials(:)'; 
        end
        bootERPs = zeros(nBoot, ntime);
        for b = 1:nBoot
            sampleIdx = randsample(nTrials, nTrials, true);
            bootERPs(b,:) = mean(trials(sampleIdx,:), 1);
        end
        ci_lower(c,:) = prctile(bootERPs, 2.5);
        ci_upper(c,:) = prctile(bootERPs, 97.5);
        fprintf('  %s: CI computed\n', condNames{c});
    end
    figure('Name', sprintf('RESPONSE-LOCKED: CIs at %s', chanLabel_Pz)); hold on;
    colors = {'b','g','r'};
    t = EEG_Resp.times;
    for c = 1:3
        t = reshape(t, 1, []);
        ERPc = reshape(ERP_Pz(c,:), 1, []);
        ciL = reshape(ci_lower(c,:), 1, []);
        ciU = reshape(ci_upper(c,:), 1, []);
        fill([t fliplr(t)], [ciL fliplr(ciU)], colors{c}, 'FaceAlpha', 0.15, 'EdgeColor', 'none');
        plot(t, ERPc, colors{c}, 'LineWidth', 2);
    end
    yline(0,'k--');
    xline(0,'k-', 'LineWidth', 1.5, 'Label', 'Click');
    xlabel('Time relative to Click (ms)');
    ylabel('Voltage (\muV)');
    title(sprintf('Response-Locked ERPs with CIs at %s (Equalized)', chanLabel_Pz));
    legend('Remembered CI','Recognized CI','Forgotten CI', ...
           'Remembered','Recognized','Forgotten (Imputed)', 'Location', 'best');
    grid on;
    %% === PART 2: STEP C (Difference Waves at Pz) ===
    fprintf('Part 2, Step C: Calculating Difference Waves at Pz...\n');
    chanLabel = chanLabel_Pz;
    nBoot = 2000; alpha = 0.05; times = EEG_Resp.times; ntime = length(times);
    nTrialsA = sum(condIdx_Resp{1});
    nTrialsB = sum(condIdx_Resp{3});
    nTrialsC = sum(condIdx_Resp{2});
    if nTrialsA > 1
        trialsA = squeeze(EEG_Resp.data(chanIdx_Pz, :, condIdx_Resp{1}))';
    elseif nTrialsA == 1
        trialsA = squeeze(EEG_Resp.data(chanIdx_Pz, :, condIdx_Resp{1})); trialsA = trialsA(:)';
    else, trialsA = []; end
    if nTrialsB > 1
        trialsB = squeeze(EEG_Resp.data(chanIdx_Pz, :, condIdx_Resp{3}))';
    elseif nTrialsB == 1
        trialsB = squeeze(EEG_Resp.data(chanIdx_Pz, :, condIdx_Resp{3})); trialsB = trialsB(:)';
    else, trialsB = []; end
    if nTrialsC > 1
        trialsC = squeeze(EEG_Resp.data(chanIdx_Pz, :, condIdx_Resp{2}))';
    elseif nTrialsC == 1
        trialsC = squeeze(EEG_Resp.data(chanIdx_Pz, :, condIdx_Resp{2})); trialsC = trialsC(:)';
    else, trialsC = []; end
    nA = size(trialsA,1); nB = size(trialsB,1); nC = size(trialsC,1);
    fprintf('  Trial counts: Rem=%d, Rec=%d, NotRec=%d\n', nA, nC, nB);
    pairs = { {'Remembered','NotRecognised', trialsA, trialsB}, ...
              {'Recognised','NotRecognised', trialsC, trialsB}, ...
              {'Remembered','Recognised', trialsA, trialsC} };
    pairLabels = {'Rem - NotRec','Rec - NotRec','Rem - Rec'};
    colors = {[0 0.4470 0.7410],[0 0.6 0.2],[0.85 0.33 0.1]};
    diff_mean_all = nan(numel(pairs), ntime);
    diff_ciL_all  = nan(numel(pairs), ntime);
    diff_ciU_all  = nan(numel(pairs), ntime);
    fprintf('  Bootstrapping difference waves...\n');
    for p = 1:numel(pairs)
        dataA = pairs{p}{3}; dataB = pairs{p}{4};
        if isempty(dataA) || isempty(dataB), continue; end
        nA = size(dataA,1); nB = size(dataB,1);
        bootdiff = nan(nBoot, ntime);
        for b = 1:nBoot
            sa = randsample(nA, nA, true); sb = randsample(nB, nB, true);
            ma = mean(dataA(sa,:), 1); mb = mean(dataB(sb,:), 1);
            bootdiff(b,:) = ma - mb;
        end
        diff_mean_all(p,:) = mean(bootdiff, 1);
        diff_ciL_all(p,:)  = prctile(bootdiff, 100*(alpha/2), 1);
        diff_ciU_all(p,:)  = prctile(bootdiff, 100*(1-alpha/2), 1);
        fprintf('  Pair %s done.\n', pairLabels{p});
    end
    figure('Name','RESPONSE-LOCKED: Difference waves (Pz)','Position',[200 200 900 900]);
    for p = 1:numel(pairs)
        subplot(numel(pairs),1,p); hold on;
        t = reshape(times,1,[]);
        dmean = reshape(diff_mean_all(p,:),1,[]);
        dL = reshape(diff_ciL_all(p,:),1,[]);
        dU = reshape(diff_ciU_all(p,:),1,[]);
        if all(isnan(dmean)), continue; end
        fill([t fliplr(t)], [dL fliplr(dU)], colors{p}, 'FaceAlpha', 0.18, 'EdgeColor','none');
        plot(t, dmean, 'Color', colors{p}, 'LineWidth', 1.8);
        yline(0,'k--');
        xline(0,'k-', 'LineWidth', 1.5, 'Label', 'Click');
        sig_mask = (dL > 0) | (dU < 0);
        if any(sig_mask)
            dmask = double(sig_mask); dmask = [0 dmask 0]; edges = diff(dmask);
            starts = find(edges == 1); stops  = find(edges == -1)-1;
            for k=1:length(starts)
                x1 = t(starts(k)); x2 = t(stops(k)); yl = ylim;
                patch_x = [x1 x2 x2 x1];
                patch_y = [yl(1) yl(1) yl(1)+0.15*(yl(2)-yl(1)) yl(1)+0.15*(yl(2)-yl(1))];
                patch(patch_x, patch_y, colors{p}, 'FaceAlpha', 0.25, 'EdgeColor','none');
            end
        end
        xlabel('Time relative to Click (ms)'); ylabel('Voltage (uV)');
        title(sprintf('%s at %s (Equalized)', pairLabels{p}, chanLabel));
        xlim([min(times) max(times)]);
        grid on;
    end
    legend('95% CI','Difference Mean','Location','best');
    % Quantify mean amplitude
    pre_click_win = [-500 0];
    post_click_win = [0 500];
    pre_idx = find(times >= pre_click_win(1) & times <= pre_click_win(2));
    post_idx = find(times >= post_click_win(1) & times <= post_click_win(2));
    fprintf('\n  Difference mean amplitudes in response-locked windows (uV) (Equalized):\n');
    for p = 1:numel(pairs)
        dmean = diff_mean_all(p,:);
        if all(isnan(dmean)), continue; end
        pre_val = mean(dmean(pre_idx));
        post_val = mean(dmean(post_idx));
        fprintf('  %s: Pre-Click mean = %.3f uV, Post-Click mean = %.3f uV\n', pairLabels{p}, pre_val, post_val);
        
        % *** NEW QUANTITATIVE STAT TEST ***
        pre_ciL = mean(diff_ciL_all(p, pre_idx));
        pre_ciU = mean(diff_ciU_all(p, pre_idx));
        post_ciL = mean(diff_ciL_all(p, post_idx));
        post_ciU = mean(diff_ciU_all(p, post_idx));
        
        pre_sig = (pre_ciL > 0 && pre_ciU > 0) || (pre_ciL < 0 && pre_ciU < 0);
        post_sig = (post_ciL > 0 && post_ciU > 0) || (post_ciL < 0 && post_ciU < 0);

        if pre_sig
            fprintf('    > Significance in Pre-Click window: YES (Mean CI: [%.2f %.2f])\n', pre_ciL, pre_ciU);
        else
            fprintf('    > Significance in Pre-Click window: NO (Mean CI: [%.2f %.2f])\n', pre_ciL, pre_ciU);
        end
        if post_sig
            fprintf('    > Significance in Post-Click window: YES (Mean CI: [%.2f %.2f])\n', post_ciL, post_ciU);
        else
            fprintf('    > Significance in Post-Click window: NO (Mean CI: [%.2f %.2f])\n', post_ciL, post_ciU);
        end
        % *** END NEW TEST ***
    end
    %% === PART 2: STEP D (Extract Component Amplitudes) ===
    fprintf('Part 2, Step D: Extracting Component Amplitudes for Group Analysis (Equalized)...\n');
    times = EEG_Resp.times;
    pre_click_win = [-500 0]; post_click_win = [0 500];
    pre_idx = find(times >= pre_click_win(1) & times <= pre_click_win(2));
    post_idx = find(times >= post_click_win(1) & times <= post_click_win(2));
    lpp_chans   = {'Pz','CPz','CP1','CP2'};
    lpp_idx_ch = [];
    for i=1:length(lpp_chans)
        c = find(strcmpi({EEG_Resp.chanlocs.labels}, lpp_chans{i}));
        if ~isempty(c), lpp_idx_ch(end+1) = c; end
    end
    fprintf('  LPP electrodes found:   %s\n', strjoin({EEG_Resp.chanlocs(lpp_idx_ch).labels}, ', '));
    results_resp = struct();
    for c = 1:3
        epIdx = condIdx_Resp{c};
        if sum(epIdx) == 0, continue; end
        lpp_erp = squeeze(mean(EEG_Resp.data(lpp_idx_ch, :, epIdx), 3));
        
        pre_val   = mean(mean(lpp_erp(:, pre_idx), 2));
        post_val  = mean(mean(lpp_erp(:, post_idx), 2));
        
        results_resp.(condNames{c}).PreClick = pre_val;
        results_resp.(condNames{c}).PostClick = post_val;
        
        fprintf('  %s: Pre-Click = %.3f uV, Post-Click = %.3f uV\n', ...
            condNames{c}, pre_val, post_val);
    end
  
    save(sprintf('%s_%s_ERP_resplocked_equalized_results.mat', subject, task), 'results_resp');
else
    fprintf('\nSKIPPING PART 2 (RESPONSE-LOCKED) due to 0 trials in a condition.\n');
end % End of PART2_SKIP check
