

clear; clc; close all;

results_file = fullfile('Group_ERP_Results', 'Group_ERP_results.mat');
if ~exist(results_file, 'file')
    error('Cannot find Group_ERP_results.mat. Run erp_group_analysis.m first.');
end

load(results_file);   
fprintf('Loaded GroupResults with %d subjects.\n', numel(GroupResults.processed_subjects));

conds    = {'Remembered','Recognized','Forgotten'};
pairs    = {'Remembered_vs_Forgotten','Recognized_vs_Forgotten','Remembered_vs_Recognized'};
channels = {'Fz','Pz'};
times    = GroupResults.times;


cond_colors = [
    0.10 0.45 0.85;   % Remembered (blue)
    0.90 0.45 0.10;   % Recognized (orange)
    0.20 0.60 0.30    % Forgotten (green)
];


out = fullfile('Group_ERP_Results', 'report_exports_corrected');
if ~exist(out,'dir'), mkdir(out); end

%% ========================================================================
%  PART 1 — GRAND-AVERAGE ERP PLOTS (COLORED CI SHADING, NO WINDOW SHADING)
% ========================================================================

fprintf('\nExporting grand-average ERP plots...\n');

for ch = 1:numel(channels)
    chn = channels{ch};

    figure('Visible','off','Position',[200 200 1200 700]); hold on;
    plot_handles = [];

    for c = 1:numel(conds)
        cond = conds{c};
        m  = GroupResults.group_stats.(cond).(chn).mean;
        lo = GroupResults.group_stats.(cond).(chn).ci_lo;
        hi = GroupResults.group_stats.(cond).(chn).ci_hi;

  
        fill([times fliplr(times)], [lo fliplr(hi)], ...
            cond_colors(c,:), 'FaceAlpha', 0.25, 'EdgeColor','none');


        ph = plot(times, m, 'LineWidth', 2, 'Color', cond_colors(c,:));
        plot_handles = [plot_handles ph];
    end

    xline(0,'k--');
    xlabel('Time (ms)');
    ylabel('\muV');
    title(sprintf('Grand-average ERP at %s', chn));
    legend(plot_handles, conds, 'Location','best');
    grid on;

    saveas(gcf, fullfile(out, sprintf('GrandAverage_%s_corrected.png', chn)));
    close(gcf);
end


%% ========================================================================
%  PART 2 — DIFFERENCE WAVES WITH COLORED CIs
% ========================================================================

fprintf('Exporting difference-wave plots...\n');

diff_colors = [
    0.10 0.45 0.85;
    0.20 0.60 0.30;
    0.85 0.33 0.10
];

for ch = 1:numel(channels)
    chn = channels{ch};

    figure('Visible','off','Position',[200 200 1100 700]);
    hold on;

    plot_handles = [];

    for p = 1:numel(pairs)
        pair = pairs{p};

        m  = GroupResults.group_diff.(pair).(chn).mean;
        lo = GroupResults.group_diff.(pair).(chn).ci_lo;
        hi = GroupResults.group_diff.(pair).(chn).ci_hi;

      
        fill([times fliplr(times)], [lo fliplr(hi)], diff_colors(p,:), ...
            'FaceAlpha',0.25, 'EdgeColor','none');

     
        ph = plot(times, m, 'LineWidth', 2, 'Color', diff_colors(p,:));
        plot_handles = [plot_handles ph];
    end

    xline(0,'k--');
    xlabel('Time (ms)');
    ylabel('\Delta \muV');
    title(sprintf('Difference Waves at %s', chn));
    legend(plot_handles, strrep(pairs,'_','\_'), 'Location','best');
    grid on;

    saveas(gcf, fullfile(out, sprintf('DiffWaves_%s_corrected.png', chn)));
    close(gcf);
end


%% ========================================================================
%  PART 3 — RECONSTRUCT SUBJECT-LEVEL ERPs
% ========================================================================

fprintf('\nReconstructing subject-level ERPs...\n');

ERP_subject = struct();
for c = 1:numel(conds)
    for ch = 1:numel(channels)
        ERP_subject.(conds{c}).(channels{ch}) = [];
    end
end

subject_dir = fullfile('Group_ERP_Results','subjects');

for s = 1:numel(GroupResults.processed_subjects)
    subj = GroupResults.processed_subjects{s};
    subj_file = fullfile(subject_dir, sprintf('%s_MovieMemory_results.mat', subj));
    S = load(subj_file);

    for c = 1:numel(conds)
        cond = conds{c};
        ERP_subject.(cond).Fz = [ERP_subject.(cond).Fz; reshape(S.ERPs.(cond).Fz,1,[])];
        ERP_subject.(cond).Pz = [ERP_subject.(cond).Pz; reshape(S.ERPs.(cond).Pz,1,[])];
    end
end

fprintf('Subject-level ERPs reconstructed.\n');


%% ========================================================================
%  PART 4 — RECOMPUTE FN400 & LPP WITH CORRECT WINDOWS
% ========================================================================

fn400_win = [300 500];
lpp_win   = [600 900];

fprintf('\nRecomputing FN400 and LPP using corrected windows...\n');

nSub = numel(GroupResults.processed_subjects);

FN400_vals = struct('Remembered',[],'Recognized',[],'Forgotten',[]);
LPP_vals   = struct('Remembered',[],'Recognized',[],'Forgotten',[]);

for s = 1:nSub
    for c = 1:numel(conds)
        cond = conds{c};

        wFz = ERP_subject.(cond).Fz(s,:);
        wPz = ERP_subject.(cond).Pz(s,:);

        FN400_vals.(cond)(s,1) = mean(wFz(times>=fn400_win(1) & times<=fn400_win(2)), 'omitnan');
        LPP_vals.(cond)(s,1)   = mean(wPz(times>=lpp_win(1)   & times<=lpp_win(2)), 'omitnan');
    end
end


%% ========================================================================
%  PART 5 — EXPORT UPDATED TABLES
% ========================================================================

fprintf('Exporting updated tables...\n');

Subject = GroupResults.processed_subjects(:);

comp_table = table(Subject, ...
    FN400_vals.Remembered, FN400_vals.Recognized, FN400_vals.Forgotten, ...
    LPP_vals.Remembered,   LPP_vals.Recognized,   LPP_vals.Forgotten, ...
    'VariableNames', {'Subject','FN400_Rem','FN400_Rec','FN400_For', ...
                                'LPP_Rem','LPP_Rec','LPP_For'});


writetable(comp_table, fullfile(out, 'Component_values_corrected.csv'));

fprintf('\nAll corrected ERP exports saved in: %s\n', out);
