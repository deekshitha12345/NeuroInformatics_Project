
clear; close all; clc;
eeglab; drawnow; % ensure EEGLAB available


task = 'MovieMemory';
preproc_basename = 'preprocessed_continuous.set'; % appended to subject prefix
do_save_subject_plots = true;        % save subject plots (not displayed)
nBoot_subject_CI = 1000;             % subject-level bootstrap for CIs
nBoot_group_CI = 2000;               % bootstrap across subjects for group CI
fn400_win = [300 500];               % ms
lpp_win  = [500 800];                % ms


out_root = fullfile(pwd, 'Group_ERP_Results');
subjects_out = fullfile(out_root, 'subjects');
subject_plots_root = fullfile(out_root, 'subject_plots');
group_plots = fullfile(out_root, 'group_plots');
if ~exist(out_root,'dir'), mkdir(out_root); end
if ~exist(subjects_out,'dir'), mkdir(subjects_out); end
if ~exist(subject_plots_root,'dir'), mkdir(subject_plots_root); end
if ~exist(group_plots,'dir'), mkdir(group_plots); end


dirlist = dir('.');
sub_folders = {};
for i = 1:length(dirlist)
    if dirlist(i).isdir && ~ismember(dirlist(i).name, {'.','..'})
        if ~isempty(regexp(dirlist(i).name,'^sub-\d{3}$','once'))
            sub_folders{end+1} = dirlist(i).name; 
        end
    end
end
fprintf('Found %d subject folders.\n', numel(sub_folders));
if isempty(sub_folders)
    error('No sub-xxx folders found in current directory.');
end


event_to_cond = containers.Map( ...
    {'startOfRememberedClipFirstWatch', 'startOfRecognisedClipFirstWatch', 'startOfNotRecognisedClip'}, ...
    {'Remembered', 'Recognized', 'Forgotten'} ...
);


conds = {'Remembered','Recognized','Forgotten'};
chan_names = {'Fz','Pz'}; % channels of interest


ERP_subject = struct();
for c = 1:numel(conds)
    for ch = 1:numel(chan_names)
        ERP_subject.(conds{c}).(chan_names{ch}) = []; % will be subjects x time
    end
end
Group_FN400 = struct(); Group_LPP = struct();
for c = 1:numel(conds)
    Group_FN400.(conds{c}) = [];
    Group_LPP.(conds{c})  = [];
end

group_times = [];
processed_subjects = {};


for si = 1:numel(sub_folders)
    subj = sub_folders{si};
    fprintf('\n=== PROCESSING %s (%d of %d) ===\n', subj, si, numel(sub_folders));
    try
        % Call single-subject processor
        subj_res = erp_single_subject(subj, task, preproc_basename, nBoot_subject_CI, subject_plots_root, do_save_subject_plots, fn400_win, lpp_win);
    catch ME
        warning('Subject %s processing FAILED: %s\nSkipping this subject.', subj, ME.message);
        continue;
    end
    if ~isfield(subj_res, 'success') || ~subj_res.success
        warning('Subject %s returned no results. Skipping.', subj);
        continue;
    end

  
    safe_name = matlab.lang.makeValidName(subj);
    subj_matfile = fullfile(subjects_out, sprintf('%s_%s_results.mat', subj, task));
    save(subj_matfile, '-struct', 'subj_res');
    fprintf('Saved subject results: %s\n', subj_matfile);

  
    if isempty(group_times)
        group_times = subj_res.times;
    else
        if ~isequal(subj_res.times, group_times)
            warning('Time vector mismatch for %s. Proceeding but results may be misaligned.', subj);
        end
    end

    % Append ERPs for each condition/channel
    for c = 1:numel(conds)
        cond = conds{c};
        for ch = 1:numel(chan_names)
            chn = chan_names{ch};
            if isfield(subj_res.ERPs, cond) && isfield(subj_res.ERPs.(cond), chn)
                vec = subj_res.ERPs.(cond).(chn);
                vec = reshape(vec, 1, []); % row
                ERP_subject.(cond).(chn) = [ERP_subject.(cond).(chn); vec]; %#ok<SAGROW>
            else
                % missing -> row of NaNs with length group_times (or subj times)
                ntime = length(group_times);
                ERP_subject.(cond).(chn) = [ERP_subject.(cond).(chn); nan(1, ntime)]; %#ok<SAGROW>
            end
        end
        % components
        if isfield(subj_res,'component_measures') && isfield(subj_res.component_measures, cond)
            Group_FN400.(cond) = [Group_FN400.(cond); subj_res.component_measures.(cond).FN400]; %#ok<SAGROW>
            Group_LPP.(cond)  = [Group_LPP.(cond);  subj_res.component_measures.(cond).LPP]; %#ok<SAGROW>
        else
            Group_FN400.(cond) = [Group_FN400.(cond); NaN]; %#ok<SAGROW>
            Group_LPP.(cond)  = [Group_LPP.(cond); NaN]; %#ok<SAGROW>
        end
    end

    processed_subjects{end+1} = subj; %#ok<SAGROW>
end

nSubjects = numel(processed_subjects);
fprintf('\nSingle-subject processing complete. Successful subjects: %d\n', nSubjects);
if nSubjects == 0
    error('No subjects processed successfully. Aborting group analysis.');
end

%% ---------------- Group statistics: mean + bootstrapped CI across subjects ----------------
rng('default'); rng('shuffle');
group_stats = struct();
for c = 1:numel(conds)
    cond = conds{c};
    for ch = 1:numel(chan_names)
        chn = chan_names{ch};
        data_mat = ERP_subject.(cond).(chn); % rows: subjects, cols: time
        % remove rows that are all NaN
        valid_rows = ~all(isnan(data_mat),2);
        data_mat = data_mat(valid_rows, :);
        nsub = size(data_mat,1);
        if nsub == 0
            group_stats.(cond).(chn).mean = nan(1,length(group_times));
            group_stats.(cond).(chn).ci_lo = nan(1,length(group_times));
            group_stats.(cond).(chn).ci_hi = nan(1,length(group_times));
            continue;
        end
        group_mean = nanmean(data_mat,1);
        boot_means = nan(nBoot_group_CI, size(data_mat,2));
        for b = 1:nBoot_group_CI
            idx = randsample(nsub, nsub, true);
            boot_means(b,:) = nanmean(data_mat(idx,:),1);
        end
        ci_lo = prctile(boot_means, 2.5, 1);
        ci_hi = prctile(boot_means, 97.5, 1);
        group_stats.(cond).(chn).mean = group_mean;
        group_stats.(cond).(chn).ci_lo = ci_lo;
        group_stats.(cond).(chn).ci_hi = ci_hi;
    end
end

%% ---------------- Group difference waves ----------------
diff_pairs = { {'Remembered','Forgotten'}, {'Recognized','Forgotten'}, {'Remembered','Recognized'} };
group_diff = struct();
for p = 1:numel(diff_pairs)
    a = diff_pairs{p}{1}; b = diff_pairs{p}{2};
    pairname = sprintf('%s_vs_%s', a, b);
    for ch = 1:numel(chan_names)
        chn = chan_names{ch};
        A = ERP_subject.(a).(chn);
        B = ERP_subject.(b).(chn);
        valid = ~(all(isnan(A),2) & all(isnan(B),2));
        A = A(valid,:); B = B(valid,:);
        nsub = size(A,1);
        if nsub == 0
            group_diff.(pairname).(chn).mean = nan(1,length(group_times));
            group_diff.(pairname).(chn).ci_lo = nan(1,length(group_times));
            group_diff.(pairname).(chn).ci_hi = nan(1,length(group_times));
            continue;
        end
        subj_diff = A - B;
        gmean = nanmean(subj_diff,1);
        boot_d = nan(nBoot_group_CI, size(subj_diff,2));
        for bb = 1:nBoot_group_CI
            idx = randsample(nsub, nsub, true);
            boot_d(bb,:) = nanmean(subj_diff(idx,:),1);
        end
        group_diff.(pairname).(chn).mean = gmean;
        group_diff.(pairname).(chn).ci_lo = prctile(boot_d, 2.5, 1);
        group_diff.(pairname).(chn).ci_hi = prctile(boot_d, 97.5, 1);
    end
end


GroupResults = struct();
GroupResults.group_stats = group_stats;
GroupResults.group_diff = group_diff;
GroupResults.Group_FN400 = Group_FN400;
GroupResults.Group_LPP  = Group_LPP;
GroupResults.times = group_times;
GroupResults.processed_subjects = processed_subjects;
save(fullfile(out_root, 'Group_ERP_results.mat'), 'GroupResults', '-v7.3');
fprintf('Saved Group_ERP_results.mat\n');


fprintf('Creating combined group figure...\n');
h = figure('Visible','off','Position',[100 100 1400 1800]);

% Panel 1: Grand-average Pz
subplot(6,1,1); hold on;
for c = 1:numel(conds)
    cond = conds{c};
    m = group_stats.(cond).Pz.mean;
    lo = group_stats.(cond).Pz.ci_lo;
    hi = group_stats.(cond).Pz.ci_hi;
    fill([group_times fliplr(group_times)],[lo fliplr(hi)], [0.9 0.9 0.9], 'EdgeColor','none', 'FaceAlpha',0.4);
    plot(group_times, m, 'LineWidth',1.8);
end
legend(conds,'Location','best'); title('Grand-average ERPs at Pz'); xlabel('Time (ms)'); ylabel('\muV'); xline(0,'k--'); grid on;

% Panel 2: Grand-average Fz
subplot(6,1,2); hold on;
for c = 1:numel(conds)
    cond = conds{c};
    m = group_stats.(cond).Fz.mean;
    lo = group_stats.(cond).Fz.ci_lo;
    hi = group_stats.(cond).Fz.ci_hi;
    fill([group_times fliplr(group_times)],[lo fliplr(hi)], [0.92 0.92 0.92], 'EdgeColor','none', 'FaceAlpha',0.35);
    plot(group_times, m, 'LineWidth',1.8);
end
legend(conds,'Location','best'); title('Grand-average ERPs at Fz'); xlabel('Time (ms)'); ylabel('\muV'); xline(0,'k--'); grid on;

% Panel 3: Difference waves Pz
subplot(6,1,3); hold on;
pairnames = fieldnames(group_diff);
colors = {[0 0.4470 0.7410],[0 0.6 0.2],[0.85 0.33 0.1]};
for p = 1:numel(pairnames)
    mn = group_diff.(pairnames{p}).Pz.mean;
    lo = group_diff.(pairnames{p}).Pz.ci_lo; hi = group_diff.(pairnames{p}).Pz.ci_hi;
    fill([group_times fliplr(group_times)],[lo fliplr(hi)], colors{p}, 'FaceAlpha',0.15, 'EdgeColor','none');
    plot(group_times, mn, 'Color', colors{p}, 'LineWidth',1.6);
end
legend(pairnames,'Location','best'); title('Group Difference Waves (Pz)'); xlabel('Time (ms)'); ylabel('\Delta \muV'); xline(0,'k--'); grid on;

% Panel 4: Difference waves Fz
subplot(6,1,4); hold on;
for p = 1:numel(pairnames)
    mn = group_diff.(pairnames{p}).Fz.mean;
    lo = group_diff.(pairnames{p}).Fz.ci_lo; hi = group_diff.(pairnames{p}).Fz.ci_hi;
    fill([group_times fliplr(group_times)],[lo fliplr(hi)], colors{p}, 'FaceAlpha',0.15, 'EdgeColor','none');
    plot(group_times, mn, 'Color', colors{p}, 'LineWidth',1.6);
end
legend(pairnames,'Location','best'); title('Group Difference Waves (Fz)'); xlabel('Time (ms)'); ylabel('\Delta \muV'); xline(0,'k--'); grid on;

% Panel 5: FN400 bar
subplot(6,1,5); hold on;
fn_means = [nanmean(Group_FN400.Remembered), nanmean(Group_FN400.Recognized), nanmean(Group_FN400.Forgotten)];
fn_sems  = [nanstd(Group_FN400.Remembered)./sqrt(sum(~isnan(Group_FN400.Remembered))), ...
            nanstd(Group_FN400.Recognized)./sqrt(sum(~isnan(Group_FN400.Recognized))), ...
            nanstd(Group_FN400.Forgotten)./sqrt(sum(~isnan(Group_FN400.Forgotten)))];
bar(1:3, fn_means);
errorbar(1:3, fn_means, fn_sems, '.k', 'LineWidth',1.2);
set(gca,'XTick',1:3,'XTickLabel',conds);
title('Group FN400 (mean \pm SEM)'); ylabel('\muV'); grid on;

% Panel 6: LPP bar
subplot(6,1,6); hold on;
lp_means = [nanmean(Group_LPP.Remembered), nanmean(Group_LPP.Recognized), nanmean(Group_LPP.Forgotten)];
lp_sems  = [nanstd(Group_LPP.Remembered)./sqrt(sum(~isnan(Group_LPP.Remembered))), ...
            nanstd(Group_LPP.Recognized)./sqrt(sum(~isnan(Group_LPP.Recognized))), ...
            nanstd(Group_LPP.Forgotten)./sqrt(sum(~isnan(Group_LPP.Forgotten)))];
bar(1:3, lp_means);
errorbar(1:3, lp_means, lp_sems, '.k', 'LineWidth',1.2);
set(gca,'XTick',1:3,'XTickLabel',conds);
title('Group LPP (mean \pm SEM)'); ylabel('\muV'); grid on;

sgtitle(sprintf('Group ERP Summary (n=%d)', nSubjects),'FontWeight','bold');

% Save combined figure
outfile = fullfile(group_plots, sprintf('Group_ERP_Summary_n%d.png', nSubjects));
saveas(h, outfile);
close(h);
fprintf('Saved combined group figure to %s\n', outfile);

fprintf('\nALL DONE. Group outputs saved to: %s\n', out_root);

function subj_res = erp_single_subject(subj_label, task, preproc_basename, nBootCI, subj_plots_root, save_plots, fn400_win_in, lpp_win_in)
    subj_res = struct();
    subj_res.success = false;
    subj_res.subject = subj_label;

   
    preproc_filename = sprintf('%s_task-%s_%s', subj_label, task, preproc_basename); % e.g. sub-001_task-MovieMemory_preprocessed_continuous.set
    preproc_dir = fullfile(subj_label, 'eeg');
    preproc_full = fullfile(preproc_dir, preproc_filename);
    if exist(preproc_full,'file') ~= 2
        % Try common alternate name
        altname = sprintf('%s_task-%s_preprocessed_continuous.set', subj_label, task);
        preproc_full_alt = fullfile(preproc_dir, altname);
        if exist(preproc_full_alt,'file') == 2
            preproc_filename = altname;
            preproc_full = preproc_full_alt;
        else
            error('Preprocessed .set not found for %s. Checked: %s and %s', subj_label, preproc_full, preproc_full_alt);
        end
    end


    events_filename = sprintf('%s_task-%s_events.tsv', subj_label, task);
    events_dir = fullfile(subj_label, 'eeg');
    events_file = fullfile(events_dir, events_filename);
    if exist(events_file,'file') ~= 2
        error('Events file not found for %s at %s', subj_label, events_file);
    end

   
    EEG = pop_loadset('filename', preproc_filename, 'filepath', preproc_dir);
    EEG = eeg_checkset(EEG);

   
    events_table = readtable(events_file, 'FileType','text','Delimiter','\t');

   
    epoch_events = {'startOfRememberedClipFirstWatch', 'startOfRecognisedClipFirstWatch', 'startOfNotRecognisedClip'};
    epoch_window = [-1 3];
    EEG_Stim = pop_epoch(EEG, epoch_events, epoch_window, 'newname','Epoched_StimLocked','epochinfo','yes');
    EEG_Stim = eeg_checkset(EEG_Stim);

    
    EEG_Stim = pop_rmbase(EEG_Stim, [-1000 0]);
    EEG_Stim = eeg_checkset(EEG_Stim);

    % Artifact rejection 
    EEG_Stim = pop_autorej(EEG_Stim, 'nogui','on','threshold',100,'startprob',5,'maxrej',5,'eegplot','off');
    EEG_Stim = eeg_checkset(EEG_Stim);

    % --- Trial equalization (subsample to min trials across conditions) ---
    epochTypes = cell(1, length(EEG_Stim.epoch));
    for ii = 1:length(EEG_Stim.epoch)
        if iscell(EEG_Stim.epoch(ii).eventtype)
            epochTypes{ii} = EEG_Stim.epoch(ii).eventtype{1};
        else
            epochTypes{ii} = EEG_Stim.epoch(ii).eventtype;
        end
    end

    
    canonical_map = containers.Map( ...
        {'startOfRememberedClipFirstWatch', 'startOfRecognisedClipFirstWatch', 'startOfNotRecognisedClip'}, ...
        {'Remembered', 'Recognized', 'Forgotten'} ...
    );

    condEventNames = epoch_events;
    condIdx = cell(1,3);
    for cc = 1:3
        condIdx{cc} = find(strcmpi(epochTypes, condEventNames{cc}));
    end
    trial_counts = cellfun(@length, condIdx);
    if any(trial_counts == 0)
        warning('%s: One or more conditions have 0 trials after artifact rejection. Skipping subject.', subj_label);
        return;
    end
    mintr = min(trial_counts);
    allsel = [];
    for cc = 1:3
        cur = condIdx{cc};
        rp = cur(randperm(length(cur)));
        sel = rp(1:mintr);
        allsel = [allsel sel];
    end
    allsel = sort(allsel);
    EEG_Stim = pop_select(EEG_Stim, 'trial', allsel);
    EEG_Stim = eeg_checkset(EEG_Stim);

 
    epochTypes = cell(1, length(EEG_Stim.epoch));
    for ii = 1:length(EEG_Stim.epoch)
        if iscell(EEG_Stim.epoch(ii).eventtype)
            epochTypes{ii} = EEG_Stim.epoch(ii).eventtype{1};
        else
            epochTypes{ii} = EEG_Stim.epoch(ii).eventtype;
        end
    end

   
    condMasks = cell(1,3);
    canonical_events = keys(canonical_map);
    for cc = 1:3
        evt = condEventNames{cc}; % e.g. 'startOfRememberedClipFirstWatch'
        condMasks{cc} = strcmpi(epochTypes, evt);
    end

  
    plot_channels = {'Fz','Pz'};
    chan_idx_map = struct();
    for ch = 1:numel(plot_channels)
        lab = plot_channels{ch};
        idx = find(strcmpi({EEG_Stim.chanlocs.labels}, lab), 1);
        if isempty(idx)
            % fallback: choose typical indices (these are approximate; change if needed)
            if strcmpi(lab,'Fz'), idx = 10; else idx = 32; end
            warning('%s: Channel %s not found; using fallback idx=%d', subj_label, lab, idx);
        end
        chan_idx_map.(lab) = idx;
    end

    times = EEG_Stim.times; % ms
  
    ERPs = struct();
    cond_names_canonical = {'Remembered','Recognized','Forgotten'};
    for cc = 1:3
        cond_name = cond_names_canonical{cc};
        mask = condMasks{cc};
        for ch = 1:numel(plot_channels)
            chn = plot_channels{ch};
            idx = chan_idx_map.(chn);
            if sum(mask) > 0
                ERPs.(cond_name).(chn) = squeeze(mean(EEG_Stim.data(idx, :, mask), 3));
            else
                ERPs.(cond_name).(chn) = nan(1, EEG_Stim.pnts);
            end
        end
    end

    % Subject-level bootstrap CIs for each condition & channel
    subj_CI = struct();
    for ch = 1:numel(plot_channels)
        chn = plot_channels{ch};
        idx = chan_idx_map.(chn);
        subj_CI.(chn).mean = zeros(3, length(times));
        subj_CI.(chn).ci_lo = zeros(3, length(times));
        subj_CI.(chn).ci_hi = zeros(3, length(times));
        for cc = 1:3
            cond_name = cond_names_canonical{cc};
            mask = condMasks{cc};
            nTrials = sum(mask);
            if nTrials == 0
                subj_CI.(chn).mean(cc,:) = nan(1,length(times));
                subj_CI.(chn).ci_lo(cc,:) = nan(1,length(times));
                subj_CI.(chn).ci_hi(cc,:) = nan(1,length(times));
                continue;
            end
            if nTrials > 1
                trials = squeeze(EEG_Stim.data(idx, :, mask))'; % nTrials x ntime
            else
                tmp = squeeze(EEG_Stim.data(idx, :, mask));
                trials = tmp(:)'; % 1 x ntime
            end
            subj_CI.(chn).mean(cc,:) = mean(trials,1);
            bootERPs = nan(nBootCI, length(times));
            for b = 1:nBootCI
                sidx = randsample(nTrials, nTrials, true);
                bootERPs(b,:) = mean(trials(sidx,:),1);
            end
            subj_CI.(chn).ci_lo(cc,:) = prctile(bootERPs, 2.5, 1);
            subj_CI.(chn).ci_hi(cc,:) = prctile(bootERPs, 97.5, 1);
        end
    end

 
    pairs = { {'Remembered','Forgotten'}, {'Recognized','Forgotten'}, {'Remembered','Recognized'} };
    pairLabels_safe = cell(1,numel(pairs));
    diff_waves = struct();
    for p = 1:numel(pairs)
        a = pairs{p}{1}; b = pairs{p}{2};
        safe_label = matlab.lang.makeValidName(sprintf('%s_vs_%s', a, b));
        pairLabels_safe{p} = safe_label;
        for ch = 1:numel(plot_channels)
            chn = plot_channels{ch};
            diff_waves.(safe_label).(chn) = ERPs.(a).(chn) - ERPs.(b).(chn);
        end
    end

    % Component extraction (FN400 and LPP)
    component_measures = struct();
    % find channel groups
    fn400_chans = {'Fz','FCz','Cz'};
    lpp_chans   = {'Pz','CPz','CP1','CP2'};
    fn_inds = [];
    for k = 1:numel(fn400_chans)
        t = find(strcmpi({EEG_Stim.chanlocs.labels}, fn400_chans{k}),1);
        if ~isempty(t), fn_inds(end+1) = t; end
    end
    lpp_inds = [];
    for k = 1:numel(lpp_chans)
        t = find(strcmpi({EEG_Stim.chanlocs.labels}, lpp_chans{k}),1);
        if ~isempty(t), lpp_inds(end+1) = t; end
    end
    fn_idx = find(times >= fn400_win_in(1) & times <= fn400_win_in(2));
    lpp_idx = find(times >= lpp_win_in(1) & times <= lpp_win_in(2));
    for cc = 1:3
        cond_name = cond_names_canonical{cc};
        if ~isempty(fn_inds)
            fn_erp = squeeze(mean(EEG_Stim.data(fn_inds, :, condMasks{cc}), 3));
            fn400_val = mean(mean(fn_erp(:, fn_idx), 2));
        else
            fn400_val = NaN;
        end
        if ~isempty(lpp_inds)
            lpp_erp = squeeze(mean(EEG_Stim.data(lpp_inds, :, condMasks{cc}), 3));
            lpp_val = mean(mean(lpp_erp(:, lpp_idx), 2));
        else
            lpp_val = NaN;
        end
        component_measures.(cond_name).FN400 = fn400_val;
        component_measures.(cond_name).LPP   = lpp_val;
    end

    % Save subject-level plots (not displayed)
    if save_plots
        subj_plots_dir = fullfile(subj_plots_root, subj_label);
        if ~exist(subj_plots_dir,'dir'), mkdir(subj_plots_dir); end

        % ERPs at channels
        for ch = 1:numel(plot_channels)
            chn = plot_channels{ch};
            hfig = figure('Visible','off','Position',[100 100 900 600]);
            hold on;
            cols = {[0 0.4470 0.7410], [0 0.6 0.2], [0.85 0.33 0.1]};
            for cc = 1:3
                plot(times, subj_CI.(chn).mean(cc,:), 'Color', cols{cc}, 'LineWidth', 1.6);
                fill([times fliplr(times)], [subj_CI.(chn).ci_lo(cc,:) fliplr(subj_CI.(chn).ci_hi(cc,:))], cols{cc}, 'FaceAlpha', 0.15, 'EdgeColor','none');
            end
            xline(0,'k--'); yline(0,'k--');
            title(sprintf('%s: ERPs at %s (equalized)', subj_label, chn));
            xlabel('Time (ms)'); ylabel('\muV'); legend(cond_names_canonical,'Location','best');
            grid on;
            fname = fullfile(subj_plots_dir, sprintf('%s_ERP_%s.png', subj_label, chn));
            saveas(hfig, fname);
            close(hfig);
        end

        % Difference waves figure
        for ch = 1:numel(plot_channels)
            chn = plot_channels{ch};
            hfig = figure('Visible','off','Position',[100 100 900 900]);
            for p = 1:numel(pairLabels_safe)
                subplot(numel(pairLabels_safe),1,p); hold on;
                plot(times, diff_waves.(pairLabels_safe{p}).(chn), 'LineWidth', 1.6);
                xline(0,'k--'); yline(0,'k--');
                title(sprintf('%s: %s at %s', subj_label, strrep(pairLabels_safe{p},'_vs_',' vs '), chn));
                xlabel('Time (ms)'); ylabel('\Delta \muV'); grid on;
            end
            fname = fullfile(subj_plots_dir, sprintf('%s_diffwaves_%s.png', subj_label, chn));
            saveas(hfig, fname);
            close(hfig);
        end
    end

    % Return results struct
    subj_res.success = true;
    subj_res.times = times;
    subj_res.ERPs = ERPs;
    subj_res.diffs = diff_waves;
    subj_res.component_measures = component_measures;
    subj_res.equalized_trial_count = mintr;
    subj_res.chan_idx_map = chan_idx_map;

end 
