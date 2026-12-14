%% PHAI plasma 1H NMR: spectral pre-processing and alignment (MATLAB)
%
% Run once per NMR batch (batch 1 = R2, batch 2 = R3). Produces the aligned spectral matrix used by
% quantify_metabolites.py and by the repository scripts:
%     xal_<RUN>.mat  (Xal: spectra x points, aligned)     ppm_<RUN>.mat  (ppm: chemical-shift axis)
%
% Requirements
%   MATLAB R2023a or later.
%   Imperial College London NMR toolbox functions (not included here; available from the authors of the
%   toolbox): spec_preproc_v5 (Bruker import, phasing, baseline correction, TSP referencing),
%   doAlignment (recursive segment-wise peak alignment, RSPA) and plotSpectraCS (plotting).
%
% Inputs (in the working folder)
%   Bruker experiment folders + spec_preproc_v5 options file (settings listed below)
%   Sample sheet (one row per spectrum, same order as the Bruker import):
%       columns batch_pos, runorder, Sample, Group, GroupNo   (GroupNo 0 = pooled QC)
%
% spec_preproc_v5 settings used: Bruker input; phase correction = y; baseline correction = y;
%   reference to TSP = y; reference to glucose = n; standardise ppm scale = y; normalise = n;
%   no bucketing; range 10 to -1 ppm; MATLAB output = y.
%   (Glucose re-referencing to 5.233 ppm and PQN normalisation are done later, in quantify_metabolites.py.)

clear; close all;

RUN          = 'R3';                    % 'R2' (batch 1) or 'R3' (batch 2)
PREPROC_FILE = 'PHAI_new.mat';          % output name set in the spec_preproc_v5 options file
SAMPLE_SHEET = 'Sample_sheet_1.xlsx';   % sample sheet for this run

%% 1. Import, phase, baseline-correct and reference to TSP
spec_preproc_v5                          % reads the options file; writes PREPROC_FILE
load(PREPROC_FILE)                       % -> struct "data"
X   = data.Spectra.Sp;
ppm = data.Spectra.ppm;

% spec_preproc_v5 returns decreasing ppm; doAlignment needs increasing ppm
X   = fliplr(X);
ppm = fliplr(ppm);

T = readtable(SAMPLE_SHEET);
T.Properties.VariableNames(1:5) = {'batch_pos','runorder','Sample','Group','GroupNo'};
X = X(1:height(T), :);                   % keep only the spectra listed in the sample sheet
if size(X,1) ~= height(T)
    error('Number of spectra (%d) and sample-sheet rows (%d) do not match.', size(X,1), height(T));
end
fprintf('%s: %d spectra x %d points\n', RUN, size(X,1), size(X,2));

figure; plot(ppm, X); set(gca,'XDir','reverse'); xlabel('\delta ^1H (ppm)'); ylabel('Intensity');
title(sprintf('%s raw spectra', RUN)); saveas(gcf, sprintf('%s_raw_spectra.png', RUN));

%% 2. Align spectra within each group (RSPA, doAlignment)
Xal = zeros(size(X));
for g = unique(T.GroupNo)'
    idx = (T.GroupNo == g);
    fprintf('GroupNo %d: %d spectra\n', g, sum(idx));
    Xal(idx,:) = doAlignment(X(idx,:), ppm, [], 0);
end
disp('Alignment completed.');

figure; plot(ppm, Xal.'); set(gca,'XDir','reverse'); xlim([-1 10]);
xlabel('\delta ^1H (ppm)'); ylabel('Intensity'); title(sprintf('%s aligned spectra', RUN));
saveas(gcf, sprintf('%s_aligned_spectra.png', RUN));

%% 3. Export aligned spectra for quantification
% The TSP, water and noise regions are removed only for display (section 4);
% quantify_metabolites.py excludes them itself when it computes PQN factors.
save(sprintf('xal_%s.mat', RUN), 'Xal');
save(sprintf('ppm_%s.mat', RUN), 'ppm');
writetable([T, array2table(Xal)], sprintf('%s_aligned_spectra_with_metadata.csv', RUN));   % optional (e.g. SIMCA)

%% 4. Remove uninformative regions (for display and median spectra)
cut = (ppm >= -1 & ppm < 0.62) | (ppm >= 4.74 & ppm < 5.20) | (ppm >= 8.75);   % TSP, water, noise
Xcut = Xal(:, ~cut);
ppmcut = ppm(~cut);

%% 5. Median spectrum of each group (pooled QCs excluded)
grp    = T.GroupNo;
groups = setdiff(unique(grp)', 0);                    % 0 = pooled QC
Xmedian = zeros(numel(groups), size(Xcut, 2));
for i = 1:numel(groups)
    Xmedian(i,:) = median(Xcut(grp == groups(i), :), 1);
end

figure; hold on; offset = 1.2;
for i = 1:numel(groups)
    plot(ppmcut, Xmedian(i,:) ./ max(abs(Xmedian(i,:))) + (i-1)*offset, 'LineWidth', 0.75);
end
set(gca,'XDir','reverse'); xlim([0.5 9]); box on;
yticks((0:numel(groups)-1)*offset); yticklabels(string(groups));
xlabel('\delta ^1H (ppm)'); ylabel('Normalised intensity + offset');
title(sprintf('%s median spectra by group', RUN));
saveas(gcf, sprintf('%s_median_spectra_by_group.png', RUN));
save(sprintf('%s_median_spectra.mat', RUN), 'Xmedian', 'ppmcut', 'groups');
