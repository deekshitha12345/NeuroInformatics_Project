
clear; close all; clc;
eeglab;

participants = [1:27]; 

bids_root = '.'; 
task = 'MovieMemory';
results_folder = 'Group_Results_TFA';


tfa_channels = {'Fz', 'Pz'};
tfa_freqs = [4 50];
tfa_nfreqs = 40;
tfa_cycles = [3 0.5]; 
baseline_ms = [-1000 0];


voxel_alpha = 0.05;      % Threshold for individual pixels (t-test)
cluster_alpha = 0.05;    % Threshold for the cluster mass
n_permutations = 1000;   % Number of permutations for cluster correction


if ~exist(results_folder, 'dir')
    mkdir(results_folder);
end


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
% === PART 1: LOOP SUBJECTS & AGGREGATE DATA ===
% =========================================================================
fprintf('\n=== STARTING GROUP DATA AGGREGATION ===\n');


% Structure: GroupData.ChannelName.ConditionName = [Freq x Time x Subject]
GroupData = struct();
common_times = [];
common_freqs = [];
valid_subjects = []; 

for p_idx = 1:length(participants)
    participant = participants(p_idx);
    subject = sprintf('sub-%03d', participant);
    fprintf('\nProcessing %s (%d/%d)...\n', subject, p_idx, length(participants));
    
  
    preprocessed_file = fullfile(bids_root, subject, 'eeg', sprintf('%s_task-%s_preprocessed_continuous.set', subject, task));
    events_file = fullfile(bids_root, subject, 'eeg', sprintf('%s_task-%s_events.tsv', subject, task));
    
    if ~exist(preprocessed_file, 'file')
        warning('File not found for %s. Skipping.', subject);
        continue;
    end
    
    try
        
        EEG_Stim = pop_loadset('filename', preprocessed_file);
        
        
        epoch_events = {'startOfRememberedClipFirstWatch', 'startOfRecognisedClipFirstWatch', 'startOfNotRecognisedClip'};
        EEG_Stim = pop_epoch(EEG_Stim, epoch_events, [-1 10], 'newname', 'Epoched', 'epochinfo', 'yes');
        EEG_Stim = pop_autorej(EEG_Stim, 'nogui', 'on', 'threshold', 100, 'startprob', 5, 'maxrej', 5, 'eegplot', 'off');
        
        
        eq_eventNames = {'startOfRememberedClipFirstWatch', 'startOfRecognisedClipFirstWatch', 'startOfNotRecognisedClip'};
        cond_epoch_indices = cell(1, 3);
        
  
        if iscell(EEG_Stim.epoch(1).eventtype)
             epochTypes = [EEG_Stim.epoch.eventtype]; 
             % Flatten if multiple events per epoch, taking the locking event usually at t=0
             % Simplified for script stability:
             epochTypes = cell(1, length(EEG_Stim.epoch));
             for i=1:length(EEG_Stim.epoch)
                 epochTypes{i} = EEG_Stim.epoch(i).eventtype{1}; % Take first event
             end
        else
            epochTypes = {EEG_Stim.epoch.eventtype};
        end
        
        for c = 1:3
            cond_epoch_indices{c} = find(strcmpi(epochTypes, eq_eventNames{c}));
        end
        trial_counts = cellfun(@length, cond_epoch_indices);
        min_trials = min(trial_counts);
        
        if min_trials == 0
            warning('%s has 0 trials in one condition. Excluding from analysis.', subject);
            continue;
        end
        
      
        all_selected_indices = [];
        for c = 1:3
            rand_indices = cond_epoch_indices{c}(randperm(trial_counts(c)));
            all_selected_indices = [all_selected_indices, rand_indices(1:min_trials)];
        end
        EEG_Stim = pop_select(EEG_Stim, 'trial', sort(all_selected_indices));
        
      
        epochTypes = cell(1, length(EEG_Stim.epoch));
        for i=1:length(EEG_Stim.epoch)
             if iscell(EEG_Stim.epoch(i).eventtype), epochTypes{i} = EEG_Stim.epoch(i).eventtype{1};
             else, epochTypes{i} = EEG_Stim.epoch(i).eventtype; end
        end
        condIdx_Stim = cell(1,3);
        for c=1:3, condIdx_Stim{c} = strcmpi(epochTypes, eq_eventNames{c}); end
        
      
        for ch = 1:length(tfa_channels)
            chanName = tfa_channels{ch};
            chanIdx = find(strcmpi({EEG_Stim.chanlocs.labels}, chanName));
            
            if isempty(chanIdx), continue; end
            
            
            data_in = EEG_Stim.data(chanIdx, :, :);
            [~, ~, ~, times, freqs, ~, ~, alltfX] = newtimef(data_in, EEG_Stim.pnts, ...
                [EEG_Stim.xmin EEG_Stim.xmax]*1000, EEG_Stim.srate, tfa_cycles, ...
                'freqs', tfa_freqs, 'nfreqs', tfa_nfreqs, 'baseline', NaN, ... 
                'scale', 'log', 'plotitc', 'off', 'plotersp', 'off'); 
               
            
            if isempty(common_times)
                common_times = times;
                common_freqs = freqs;
            end
            
         
            % alltfX is [freq x time x total_trials]
            base_idx = find(times >= baseline_ms(1) & times <= baseline_ms(2));
            
            for c = 1:3
                % Isolate trials for this condition
                curr_trials = find(condIdx_Stim{c});
                
                % Extract complex data
                tf_complex = alltfX(:, :, curr_trials); 
                
                % Compute Power: |z|^2
                tf_pow = abs(tf_complex).^2; 
                
                % Compute Baseline (Mean power across trials and baseline time)
                % Method: Average power over baseline window for EACH trial, then average trials? 
                % Or Standard ERSP: Mean across trials first, then baseline.
                % Standard EEGLAB ERSP: Mean Power across trials -> Baseline Normalize
                
                mean_pow_cond = mean(tf_pow, 3); % [freq x time]
                mean_base = mean(mean_pow_cond(:, base_idx), 2); % [freq x 1]
                
                ersp_db = 10 * log10(bsxfun(@rdivide, mean_pow_cond, mean_base));
                
              
                condName = {'Rem','Rec','For'};
                fieldName = condName{c};
                
             
                if ~isfield(GroupData, chanName) || ~isfield(GroupData.(chanName), fieldName)
                    GroupData.(chanName).(fieldName) = [];
                end
                
           
                GroupData.(chanName).(fieldName)(:, :, end+1) = ersp_db;
            end
        end
        
        valid_subjects = [valid_subjects, participant];
        
    catch ME
        warning('Error processing %s: %s', subject, ME.message);
    end
end

save(fullfile(results_folder, 'GroupData_Raw.mat'), 'GroupData', 'valid_subjects', 'common_times', 'common_freqs');
fprintf('Data aggregation complete. Found %d valid subjects.\n', length(valid_subjects));


% =========================================================================
% === PART 2: GROUP STATISTICS (FLEXIBLE: FDR / CLUSTER / UNCORRECTED) ===
% =========================================================================

correction_type = 'FDR';  
p_threshold     = 0.05;  

n_permutations  = 1000;   
cluster_alpha   = 0.05;   

comparisons = {
    'Rem', 'For';
    'Rec', 'For'
};

fprintf('\n=== RUNNING STATISTICS USING METHOD: %s ===\n', correction_type);

for ch = 1:length(tfa_channels)
    chanName = tfa_channels{ch};
    if ~isfield(GroupData, chanName), continue; end
    
    for comp = 1:size(comparisons, 1)
        condA_Name = comparisons{comp, 1};
        condB_Name = comparisons{comp, 2};
        compLabel = sprintf('%s_vs_%s', condA_Name, condB_Name);4
        
        fprintf('Calculating %s: %s vs %s...\n', chanName, condA_Name, condB_Name);
        
        DataA = GroupData.(chanName).(condA_Name);
        DataB = GroupData.(chanName).(condB_Name);
        
      
        nSub = size(DataA, 3);
        if size(DataB, 3) ~= nSub
            warning('Subject count mismatch for %s. Skipping.', compLabel);
            continue;
        end
        
    
        GA_A = mean(DataA, 3);
        GA_B = mean(DataB, 3);
        GA_Diff = GA_A - GA_B;
        
       
        Diff_Subs = DataA - DataB;
        Mean_Diff = mean(Diff_Subs, 3);
        Std_Diff  = std(Diff_Subs, 0, 3);
        
      
        T_obs = (Mean_Diff ./ (Std_Diff / sqrt(nSub)));
        
      
        df = nSub - 1;
        P_obs = 2 * (1 - tcdf(abs(T_obs), df));
        
        
        final_mask = zeros(size(P_obs));
        stat_title = '';
        
        switch correction_type
            case 'uncorrected'
               
                final_mask = P_obs < p_threshold;
                stat_title = sprintf('Uncorrected (p < %.2f)', p_threshold);
                
            case 'FDR'
             
                p_vals = P_obs(:);
                [p_sorted, sort_ids] = sort(p_vals);
                m = length(p_vals); % Total pixels
                q = p_threshold;    % FDR level
                
               
                k_idx = (1:m)';
                fdr_line = (k_idx / m) * q;
                
           
                pass_idx = find(p_sorted <= fdr_line, 1, 'last');
                
                if isempty(pass_idx)
                    critical_p = 0;
                    fprintf('   No pixels survived FDR correction.\n');
                else
                    critical_p = p_sorted(pass_idx);
                    fprintf('   FDR Critical P-value: %.5f\n', critical_p);
                end
                
                final_mask = P_obs <= critical_p;
                stat_title = sprintf('FDR Corrected (q < %.2f)', q);
                
            case 'cluster'
               
                crit_t = tinv(1 - p_threshold/2, df); 
                sig_pixels = abs(T_obs) > crit_t;
                clusters = bwconncomp(sig_pixels);
                
                if clusters.NumObjects == 0
                    fprintf('   No initial clusters found at p < %.2f.\n', p_threshold);
                else
                  
                    cluster_stats = zeros(1, clusters.NumObjects);
                    for k = 1:clusters.NumObjects
                        cluster_stats(k) = sum(abs(T_obs(clusters.PixelIdxList{k}))); 
                    end
                    
                
                    null_max_clusters = zeros(1, n_permutations);
                    parfor p = 1:n_permutations
                        sign_flipper = sign(rand(1, 1, nSub) - 0.5); 
                        perm_diff = bsxfun(@times, Diff_Subs, sign_flipper);
                        m_perm = mean(perm_diff, 3);
                        s_perm = std(perm_diff, 0, 3);
                        t_perm = (m_perm ./ (s_perm / sqrt(nSub)));
                        
                        sig_perm = abs(t_perm) > crit_t;
                        c_perm = bwconncomp(sig_perm);
                        if c_perm.NumObjects > 0
                            c_masses = cellfun(@(idx) sum(abs(t_perm(idx))), c_perm.PixelIdxList);
                            null_max_clusters(p) = max(c_masses);
                        end
                    end
                    
                 
                    cluster_thresh_val = prctile(null_max_clusters, (1 - cluster_alpha)*100);
                    for k = 1:clusters.NumObjects
                        if cluster_stats(k) > cluster_thresh_val
                            final_mask(clusters.PixelIdxList{k}) = 1;
                        end
                    end
                end
                stat_title = sprintf('Cluster Corrected (p < %.2f)', cluster_alpha);
        end
        
      
        fig = figure('Name', sprintf('Stats (%s): %s %s', correction_type, chanName, compLabel), 'Position', [100 100 1200 800]);
        clim_val = [-2 2]; % Standardize color limits for comparisons
        
      
        subplot(2,3,1);
        contourf(common_times, common_freqs, GA_A, 40, 'LineStyle', 'none');
        title(sprintf('%s (n=%d)', condA_Name, nSub));
        ylabel('Hz'); xlabel('ms'); xline(0,'k--');
        colormap(cmap); caxis(clim_val); colorbar; set(gca,'YDir','normal');

        subplot(2,3,2);
        contourf(common_times, common_freqs, GA_B, 40, 'LineStyle', 'none');
        title(sprintf('%s', condB_Name));
        ylabel('Hz'); xlabel('ms'); xline(0,'k--');
        colormap(cmap); caxis(clim_val); colorbar; set(gca,'YDir','normal');
        
      
        subplot(2,3,4);
        contourf(common_times, common_freqs, GA_Diff, 40, 'LineStyle', 'none');
        title('Raw Difference');
        ylabel('Hz'); xlabel('ms'); xline(0,'k--');
        colormap(cmap); caxis([-1.5 1.5]); colorbar; set(gca,'YDir','normal');

    
        subplot(2,3,5);
        contourf(common_times, common_freqs, T_obs, 40, 'LineStyle', 'none');
        title('T-Statistics (Uncorrected)');
        ylabel('Hz'); xlabel('ms'); xline(0,'k--');
        colormap(cmap); caxis([-4 4]); colorbar; set(gca,'YDir','normal');

     
        subplot(2,3,6);
        if sum(final_mask(:)) == 0
            % If empty, show plain text
            imagesc(common_times, common_freqs, zeros(size(GA_Diff)));
            text(mean(common_times), mean(common_freqs), 'No Significant Effects', ...
                'HorizontalAlignment', 'center', 'Color', 'w', 'FontWeight', 'bold');
            title(stat_title);
            colormap(cmap); caxis([-1 1]); 
            set(gca,'YDir','normal');
        else
           
            masked_diff = GA_Diff;
            masked_diff(final_mask == 0) = 0;
            contourf(common_times, common_freqs, masked_diff, 40, 'LineStyle', 'none');
            hold on;
            contour(common_times, common_freqs, final_mask, 1, 'k', 'LineWidth', 1.5);
            title(stat_title);
            ylabel('Hz'); xlabel('ms'); xline(0,'k--');
            colormap(cmap); caxis([-1.5 1.5]); colorbar; set(gca,'YDir','normal');
        end
        
   
        fname = fullfile(results_folder, sprintf('GroupTFA_%s_%s_%s', correction_type, chanName, compLabel));
        saveas(fig, [fname '.png']);
        close(fig);
    end
end
fprintf('Done.\n');