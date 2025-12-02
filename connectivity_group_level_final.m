clear; clc; close all;
eeglab; drawnow;
fprintf('\n=== GROUP wPLI PIPELINE (Epoched & Corrected) ===\n');

%% ---------------------------- PARAMETERS ----------------------------
bids_root = '.'; 
task = 'MovieMemory';
preproc_suffix = 'preprocessed_continuous.set'; 

bands.theta = [4 8];
band_name = 'theta';
band = bands.(band_name);

analysis_window_ms = [0 1500]; 
epoch_window_sec = [-1 2.5]; 

cond_names = {'Remembered','Recognised','NotRecognised'};
cond_events = {'startOfRememberedClipFirstWatch', ...
               'startOfRecognisedClipFirstWatch', ...
               'startOfNotRecognisedClip'};

pfc_channels_canonical = {'Fp1','Fp2','AF7','AF3','AF4','AF8','AFz','F1','F3','F5','F7','Fz','F2','F4','F6'};
parietal_channels_canonical = {'CP1','CP3','CP5','CPz','CP2','CP4','CP6','P3','P5','P7','Pz','P4','P6','P8','PO7','POz','PO4','PO8'};

nPerm_group = 2000;
cluster_p_threshold = 0.05;
two_tailed = true;

out_root = fullfile(pwd, 'Group_wPLI_Results');
sub_out  = fullfile(out_root, 'subjects');
plot_out = fullfile(out_root, 'group_plots');
if ~exist(out_root,'dir'), mkdir(out_root); end
if ~exist(sub_out,'dir'), mkdir(sub_out); end
if ~exist(plot_out,'dir'), mkdir(plot_out); end

epsval = 1e-12; 

%% ---------------------------- DISCOVER SUBJECTS ---------------------------
d = dir(fullfile(bids_root, 'sub-*'));
d = d([d.isdir]); 
subject_list = {d.name};

if isempty(subject_list)
    error('No sub-xxx folders found in current directory.');
end

fprintf('Found %d subject folders. Starting processing...\n', numel(subject_list));

%% ---------------------------- INITIALIZE GROUP STRUCTS ------------------
Group = struct();
Group.subjects = {};
Group.times = [];
Group.wpli = struct();
for c = 1:numel(cond_names)
    Group.wpli.(cond_names{c}) = {};
end

%% ---------------------------- SUBJECT LOOP ------------------------------
for si = 1:numel(subject_list)
    subj = subject_list{si}; 
    
    filename = sprintf('%s_task-%s_%s', subj, task, preproc_suffix);
    filepath = fullfile(bids_root, subj, 'eeg');
    full_file_path = fullfile(filepath, filename);
    
    fprintf('\n--- Processing %s (%d/%d) ---\n', subj, si, numel(subject_list));
    
    if ~exist(full_file_path, 'file')
        warning('File not found: %s. Skipping.', full_file_path);
        continue;
    end
    
    EEG = pop_loadset('filename', filename, 'filepath', filepath);
    EEG = eeg_checkset(EEG);
    Fs = EEG.srate;
    
    fprintf('  Epoching data [%.1f to %.1f sec]...\n', epoch_window_sec(1), epoch_window_sec(2));
    EEG = pop_epoch(EEG, cond_events, epoch_window_sec, 'newname', 'Epoched', 'epochinfo', 'yes');
    EEG = eeg_checkset(EEG);
    
    fprintf('  Artifact rejection...\n');
    EEG = pop_autorej(EEG, 'nogui', 'on', 'threshold', 100, 'startprob', 5, 'maxrej', 5, 'eegplot', 'off');
    
    epochTypes = cell(1, length(EEG.epoch));
    for e = 1:length(EEG.epoch)
        if iscell(EEG.epoch(e).eventtype)
            epochTypes{e} = EEG.epoch(e).eventtype{1}; 
        else
            epochTypes{e} = EEG.epoch(e).eventtype;
        end
    end
    
    cond_idx = cell(1, numel(cond_events));
    for c = 1:numel(cond_events)
        cond_idx{c} = find(strcmp(epochTypes, cond_events{c}));
    end
    
    tcounts = cellfun(@numel, cond_idx);
    fprintf('  Trial counts: Rem=%d, Rec=%d, NotRec=%d\n', tcounts(1), tcounts(2), tcounts(3));
    
    if any(tcounts == 0)
        warning('%s: One condition has 0 trials. Skipping.', subj);
        continue;
    end
    
    min_trials = min(tcounts);
    for c = 1:numel(cond_idx)
        cond_idx{c} = cond_idx{c}(randperm(numel(cond_idx{c}), min_trials));
    end
    fprintf('  Equalized to %d trials per condition.\n', min_trials);
    
    % 5. PREPARE CHANNELS
    subj_chan_labels = {EEG.chanlocs.labels};
    pfc_ch = intersect(pfc_channels_canonical, subj_chan_labels);
    par_ch = intersect(parietal_channels_canonical, subj_chan_labels);
    
    if isempty(pfc_ch) || isempty(par_ch)
        warning('  Not enough matching channels. Skipping.');
        continue;
    end
    
    pfc_idx = find(ismember(subj_chan_labels, pfc_ch));
    par_idx = find(ismember(subj_chan_labels, par_ch));
    all_idx = [pfc_idx, par_idx];
    nPFC = numel(pfc_idx);
    nPAR = numel(par_idx);
    
    % 6. PREPARE TIME WINDOW
    t_idx_analysis = find(EEG.times >= analysis_window_ms(1) & EEG.times <= analysis_window_ms(2));
    times_analysis = EEG.times(t_idx_analysis);
    nTime = numel(times_analysis);
    
    if isempty(Group.times)
        Group.times = times_analysis;
    end
    
    [b,a] = butter(4, band./(Fs/2), 'bandpass');
    
    % 7. COMPUTE wPLI
    subj_wpli = struct();
    
    for cc = 1:numel(cond_idx)
        cname = cond_names{cc};
        trials = cond_idx{cc};
        
        data_full = double(EEG.data(all_idx, :, trials)); 
        [nCh, nTimeFull, nTrial] = size(data_full);
        
        analytic_full = zeros(nCh, nTimeFull, nTrial);
        
        for tr = 1:nTrial
            for ch = 1:nCh
                x = squeeze(data_full(ch, :, tr));
                if any(isnan(x))
                    x = fillmissing(x, 'linear');
                end
                xf = filtfilt(b,a,x);
                analytic_full(ch, :, tr) = hilbert(xf);
            end
        end
        
        phase_roi = angle(analytic_full(:, t_idx_analysis, :)); 
        
        [Pgrid, Qgrid] = ndgrid(1:nPFC, 1:nPAR);
        pfc_map = Pgrid(:); 
        par_map = nPFC + Qgrid(:); 
        
        wpli_time = zeros(nTime, 1);
        
        for t = 1:nTime
            ph_t = squeeze(phase_roi(:, t, :)); 
            
            ph_pfc = ph_t(pfc_map, :); 
            ph_par = ph_t(par_map, :); 
            
            cdiff = exp(1i * (ph_pfc - ph_par));
            imx = imag(cdiff); 
            
            num = abs(sum(sign(imx) .* abs(imx), 2)); 
            den = sum(abs(imx), 2);                  
            
            wpli_val = num ./ (den + epsval);
            if t == 1
                wpli_pairs = zeros(numel(pfc_map), nTime);   
            end
            
            wpli_pairs(:, t) = wpli_val;   
        end
        
        subj_wpli.(cname) = wpli_pairs;  
        subj_wpli.pfc_idx = pfc_idx;
        subj_wpli.par_idx = par_idx;
        subj_wpli.pfc_ch  = pfc_ch;
        subj_wpli.par_ch  = par_ch;
        subj_wpli.pair_pfc = pfc_map;
        subj_wpli.pair_par = par_map;
    end
    
    save(fullfile(sub_out, sprintf('%s_wpli.mat', subj)), 'subj_wpli', 'times_analysis');
    
    for cc = 1:numel(cond_names)
        Group.wpli.(cond_names{cc}){end+1} = subj_wpli.(cond_names{cc});
    end
    Group.subjects{end+1} = subj;
end

nSub = numel(Group.subjects);
if nSub == 0, error('No subjects processed.'); end