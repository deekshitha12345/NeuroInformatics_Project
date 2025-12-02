
eeglab;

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


participant = 1; % valid numbers: 1-27
bids_root = '.'; % Replace with actual path
subject = sprintf('sub-%03d', participant); 
task = 'MovieMemory';
suffix = 'eeg';
datatype = 'eeg';


bids_path = fullfile(bids_root, subject, datatype, ...
    sprintf('%s_task-%s_%s.edf', subject, task, suffix));

fprintf('Loading data from: %s\n', bids_path);

events_file = fullfile(bids_root, subject, datatype, ...
    sprintf('%s_task-%s_events.tsv', subject, task));

if exist(events_file, 'file')
    fprintf('Loading events from: %s\n', events_file);
 
    events_table = readtable(events_file, 'FileType', 'text', 'Delimiter', '\t');
    
   
    EEG.event = [];
    
    for i = 1:height(events_table)
        EEG.event(i).latency = events_table.onset(i) * EEG.srate + 1; 
        EEG.event(i).type = events_table.trial_type{i};
        if ismember('duration', events_table.Properties.VariableNames)
            EEG.event(i).duration = events_table.duration(i) * EEG.srate; 
        end
        
      
        if isKey(event_id, events_table.trial_type{i})
            EEG.event(i).code = event_id(events_table.trial_type{i});
        else
            EEG.event(i).code = 0; % Unknown event
        end
    end
end


try
    EEG = pop_biosig(bids_path, 'channels', 1:64); % Load first 64 channels (EEG channels)
    EEG.setname = sprintf('sub-%03d_MovieMemory_raw', participant);
    EEG = eeg_checkset(EEG);
    
    fprintf('Successfully loaded EEG data:\n');
    fprintf('  Subject: %s\n', subject);
    fprintf('  Sampling rate: %d Hz\n', EEG.srate);
    fprintf('  Number of channels: %d\n', EEG.nbchan);
    fprintf('  Duration: %.2f seconds\n', EEG.pnts/EEG.srate);
    fprintf('  Number of events: %d\n', length(EEG.event));
    
catch ME
    error('Error loading EEG data: %s', ME.message);
end


pop_eegplot(EEG, 1, 1, 1)



EEG = pop_resample(EEG, 512);
EEG.setname = 'Downsampled_512Hz';
EEG = eeg_checkset(EEG);


EEG = pop_eegfiltnew(EEG, 0.1, [], [], false, [], 0);
EEG.setname = 'High_Pass_Filtered';
EEG = eeg_checkset(EEG);

originalEEG = EEG;
EEG = pop_clean_rawdata(EEG, 'FlatlineCriterion', 5, 'ChannelCriterion', 0.8, ...
                       'LineNoiseCriterion', 4, 'Highpass', 'off', ...
                       'BurstCriterion', 'off', 'WindowCriterion', 'off');


pop_eegplot(EEG, 1, 1, 1);


removed_channels = setdiff({originalEEG.chanlocs.labels}, {EEG.chanlocs.labels});
fprintf('Removed channels: %s\n', strjoin(removed_channels, ', '));
%% Average Referencing
EEG = pop_reref(EEG, []);
EEG.setname = 'Average_Referenced';
EEG = eeg_checkset(EEG);
%% ICA
% EEG = pop_runica(EEG, 'extended', 1, 'interupt', 'on');

% Plot ICA components for manual inspection
% pop_selectcomps(EEG, 1:20);

% Use ICLabel for automatic component classification
% EEG = iclabel(EEG);
% EEG = pop_icflag(EEG, [NaN NaN; 0.9 1; 0.9 1; NaN NaN; NaN NaN; NaN NaN; NaN NaN]);

% Remove flagged components
% EEG = pop_subcomp(EEG, [], 0);
% EEG.setname = 'ICA_Cleaned';
% EEG = eeg_checkset(EEG);

%%  Low Pass Filtering
EEG = pop_eegfiltnew(EEG, [], 40, [], false, [], 0);
EEG.setname = 'Band_Pass_Filtered';
EEG = eeg_checkset(EEG);


events_file = 'C:\Users\ritvi\OneDrive\Desktop\nr_pr\sub-001\eeg\sub-001_task-MovieMemory_events.tsv'; 
events_table = readtable(events_file, 'FileType', 'text', 'Delimiter', '\t');


for i = 1:height(events_table)
    EEG.event(i).latency = events_table.onset(i) * EEG.srate + 1;
    EEG.event(i).type = events_table.trial_type{i};
    EEG.event(i).duration = events_table.duration(i);
end


pop_eegplot(EEG, 1, 1, 1);


epoch_events = {'startOfRememberedClipFirstWatch', ...
                'startOfRecognisedClipFirstWatch', ...
                'startOfNotRecognisedClip'};

EEG = pop_epoch(EEG, epoch_events, [-1 3], 'newname', 'Epoched_Data', ...
               'epochinfo', 'yes');
EEG = eeg_checkset(EEG);

%% Baseline Correction
EEG = pop_rmbase(EEG, [-200 0]);
EEG.setname = 'Baseline_Corrected';
EEG = eeg_checkset(EEG);

%% Artifact Rejection
EEG = pop_autorej(EEG, 'nogui', 'on', 'threshold', 100, 'startprob', 5, ...
                  'maxrej', 5, 'eegplot', 'off');


pop_eegplot(EEG, 1, 1, 1);

EEG.setname = 'Final_Clean_Data';
EEG = eeg_checkset(EEG);
%% Final Summary
fprintf('\n=== PREPROCESSING SUMMARY ===\n');
fprintf('Original sampling rate: 2048 Hz\n');
fprintf('Final sampling rate: %d Hz\n', EEG.srate);
fprintf('Original channels: 64\n');
fprintf('Channels after cleaning: %d\n', EEG.nbchan);
fprintf('Removed channels: %s\n', strjoin(removed_channels, ', '));
fprintf('Total epochs: %d\n', EEG.trials);
fprintf('Epoch length: %.1f seconds\n', (EEG.pnts-1)/EEG.srate);


remembered_trials = sum(strcmp({EEG.epoch.eventtype}, 'startOfRememberedClipFirstWatch'));
recognised_trials = sum(strcmp({EEG.epoch.eventtype}, 'startOfRecognisedClipFirstWatch'));
not_recognised_trials = sum(strcmp({EEG.epoch.eventtype}, 'startOfNotRecognisedClip'));

fprintf('Remembered clips: %d trials\n', remembered_trials);
fprintf('Recognised clips: %d trials\n', recognised_trials);
fprintf('Not recognised clips: %d trials\n', not_recognised_trials);