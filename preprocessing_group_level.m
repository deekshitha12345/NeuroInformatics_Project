
clear; clc; close all;
eeglab;  % initialize EEGLAB

task = 'MovieMemory';
suffix = 'eeg';
datatype = 'eeg';

do_plots = false;  


all_items = dir('.');
sub_folders = {};

for i = 1:length(all_items)
    if all_items(i).isdir && startsWith(all_items(i).name, 'sub-')
        % check if matches sub-001 structure
        if ~isempty(regexp(all_items(i).name, 'sub-\d{3}', 'once'))
            sub_folders{end+1} = all_items(i).name;
        end
    end
end

fprintf("Found %d subjects:\n", length(sub_folders));
disp(sub_folders');

if isempty(sub_folders)
    error('No sub-xxx folders found in current directory.');
end


event_id = containers.Map();
event_id('startOfNotRecognisedClip') = 1;
event_id('startOfRecognisedClipFirstWatch') = 2;
event_id('startOfRememberedClipFirstWatch') = 3;
event_id('startOfSecondWatch') = 128;
event_id('endOfClip') = 129;
event_id('recognitionClick') = 160;
event_id('trialStart') = 192;
event_id('trialEnd') = 193;
event_id('firstRecognitionClick') = 257;


group_removed_channels = struct();


for s = 1:length(sub_folders)

    subject = sub_folders{s};
    fprintf("\n====================================\n");
    fprintf("      PROCESSING SUBJECT: %s\n", subject);
    fprintf("====================================\n");
    
    bids_path = fullfile(subject, datatype, ...
        sprintf('%s_task-%s_%s.edf', subject, task, suffix));

    events_file = fullfile(subject, datatype, ...
        sprintf('%s_task-%s_events.tsv', subject, task));

   
    if ~exist(bids_path, 'file')
        warning('EDF file missing for %s → skipping subject.', subject);
        continue;
    end

    if ~exist(events_file, 'file')
        warning('events.tsv missing for %s → skipping subject.', subject);
        continue;
    end

 
    fprintf("Loading EEG from: %s\n", bids_path);
    EEG = pop_biosig(bids_path, 'channels', 1:64);
    EEG.setname = sprintf('%s_raw', subject);
    EEG = eeg_checkset(EEG);

    events_table = readtable(events_file, 'FileType','text', 'Delimiter','\t');

   
    EEG.event = [];
    stim_col = 'stim_file';
    has_stim_col = ismember(stim_col, events_table.Properties.VariableNames);

    for i = 1:height(events_table)
        EEG.event(i).latency = events_table.onset(i)*EEG.srate + 1;
        EEG.event(i).type = events_table.trial_type{i};

        if has_stim_col
            EEG.event(i).stim_file = events_table.(stim_col){i};
        else
            EEG.event(i).stim_file = 'N/A';
        end

        if ismember('duration', events_table.Properties.VariableNames)
            EEG.event(i).duration = events_table.duration(i)*EEG.srate;
        end

        if isKey(event_id, events_table.trial_type{i})
            EEG.event(i).code = event_id(events_table.trial_type{i});
        else
            EEG.event(i).code = 0;
        end
    end

    EEG = eeg_checkset(EEG);


    EEG = pop_resample(EEG, 512);
    EEG = eeg_checkset(EEG);


    EEG = pop_eegfiltnew(EEG, 0.1, [], [], false, [], 0);
    EEG = eeg_checkset(EEG);


    original_channels = {EEG.chanlocs.labels};

    EEG = pop_clean_rawdata(EEG, ...
        'FlatlineCriterion', 5, ...
        'ChannelCriterion', 0.8, ...
        'LineNoiseCriterion', 4, ...
        'Highpass', 'off', ...
        'BurstCriterion', 'off', ...
        'WindowCriterion','off');

    remaining = {EEG.chanlocs.labels};
    removed = setdiff(original_channels, remaining);

    safe_name = matlab.lang.makeValidName(subject);
    group_removed_channels.(safe_name) = removed;


  
    EEG = pop_reref(EEG, []);
    EEG = eeg_checkset(EEG);


    EEG = pop_eegfiltnew(EEG, [], 40, [], false, [], 0);
    EEG = eeg_checkset(EEG);

 
    save_dir = fullfile(subject, datatype);   % sub-xxx/eeg
    if ~exist(save_dir, 'dir')
        mkdir(save_dir);
    end
    
    save_filename = sprintf('%s_task-%s_preprocessed_continuous.set', subject, task);
    
    pop_saveset(EEG, ...
        'filename', save_filename, ...
        'filepath', save_dir);
    
    fprintf("Saved: %s\n", fullfile(save_dir, save_filename));

end 


save('group_removed_channels.mat', 'group_removed_channels');
fprintf('\nSaved group_removed_channels.mat\n');

fprintf("\n=== GROUP-LEVEL PREPROCESSING COMPLETE ===\n");
