clear; clc; close all;

data_folder = 'Group_wPLI_Results/subjects';
files = dir(fullfile(data_folder,'sub-*wpli.mat'));

conds = {'Remembered','Recognised','NotRecognised'};
nCond = 3;

%% ----------- Identify complete subjects (270×769) -----------
valid_idx = [];
all_sizes = [];

for s = 1:length(files)
    S = load(fullfile(files(s).folder, files(s).name));
    sz = size(S.subj_wpli.Remembered);
    all_sizes = [all_sizes; sz];
    if sz(1)==270 && sz(2)>0
        valid_idx = [valid_idx s];
    end
end

fprintf('Total subjects: %d\n', length(files));
fprintf('Valid subjects with 270 pairs: %d\n', length(valid_idx));

if isempty(valid_idx)
    error('No subjects have complete PFC×PAR channel coverage.');
end

%% ----------- Load first valid subject for metadata ----------
S0 = load(fullfile(files(valid_idx(1)).folder, files(valid_idx(1)).name));
t = S0.times_analysis;
pair_pfc = S0.subj_wpli.pair_pfc;
pair_par = S0.subj_wpli.pair_par;
pfc_ch = S0.subj_wpli.pfc_ch;
par_ch = S0.subj_wpli.par_ch;

nPairs = 270;
nTime = numel(t);
nSub = length(valid_idx);

%% ----------- Preallocate group array  -----------
FP = zeros(nSub, nCond, nPairs, nTime);

%% ----------- Load clean subjects -----------
for i = 1:nSub
    idx = valid_idx(i);
    S = load(fullfile(files(idx).folder, files(idx).name));
    for c = 1:nCond
        FP(i,c,:,:) = S.subj_wpli.(conds{c});
    end
end

%% ----------- ROI-Averaged Timecourses -----------
ROI = squeeze(mean(FP,3));
ROImean = squeeze(mean(ROI,1));

figure; hold on;
plot(t, ROImean(1,:), 'b','LineWidth',2);
plot(t, ROImean(2,:), 'g','LineWidth',2);
plot(t, ROImean(3,:), 'r','LineWidth',2);
xlabel('Time (ms)'); ylabel('Mean FP wPLI');
legend(conds);
title('ROI-Averaged Frontal–Posterior wPLI (Clean Subjects Only)');

%% ----------- Pairwise Difference Matrix (R - NR) -----------
D_pairs = squeeze(mean(FP(:,1,:,:)-FP(:,3,:,:),1));
win = t>=300 & t<=800;
Dmat = mean(D_pairs(:,win),2);

Dmap = reshape(Dmat, length(pfc_ch), length(par_ch));

figure; imagesc(Dmap);
colorbar;
xticks(1:length(par_ch)); xticklabels(par_ch); xtickangle(45);
yticks(1:length(pfc_ch)); yticklabels(pfc_ch);
title('PFC→PAR Connectivity Increase (Remembered - NotRecognised)');
xlabel('Posterior Electrodes'); ylabel('Frontal Electrodes');

%% ----------- Full Pair×Time Permutation Test -----------
nPerm = 2000;
alpha = 0.05;

Dsub = squeeze(FP(:,1,:,:)-FP(:,3,:,:));
realT = squeeze(mean(Dsub,1));
null_max = zeros(nPerm,1);

for p = 1:nPerm
    flip = (rand(nSub,1)>0.5)*2-1;
    Dp = Dsub .* reshape(flip,[nSub 1 1]);
    Tp = squeeze(mean(Dp,1));
    null_max(p) = max(abs(Tp(:)));
end

thr = prctile(null_max, 95);
sig = abs(realT) > thr;

figure;
imagesc(t, 1:nPairs, sig);
colormap(gray);
title('Significant PFC→PAR Connectivity (Remembered - NotRecognised)');
xlabel('Time (ms)'); ylabel('Pair Index');