% save_all_figures.m - regenerate the key SPM figures and save them to figures/spm/.
% Covers: System Identification (EM inversion), DCM diagnostics, PEB Bayesian model
% comparison, and PEB parameter review. See FIGURES_EXPLAINED.md for what each shows.
clear; clc; addpath('/path/to/spm'); spm('defaults','FMRI'); spm_jobman('initcfg');
figdir='/path/to/datasets/spdcm/figures/spm'; if ~exist(figdir,'dir'); mkdir(figdir); end
sub='10159';

savefig_=@(win,name) print(spm_figure('GetWin',win), fullfile(figdir,name), '-dpng','-r150');

% ---- 1. System Identification (re-invert one subject to regenerate EM plot) ----
try
  S=load(sprintf('subjects/sub-%s/DCM_sub-%s.mat',sub,sub),'DCM');
  spm_dcm_fmri_csd(S.DCM);                       % plots EM iterations to 'SI' window
  F=spm_figure('FindWin','SI'); if isempty(F); F=gcf; end
  print(F, fullfile(figdir,'1_system_identification.png'),'-dpng','-r150');
  fprintf('saved 1_system_identification.png\n');
catch e; fprintf('SI figure failed: %s\n',e.message); end

% ---- 2. DCM diagnostics (variance explained, CSD fit, connections) ----
try
  S=load(sprintf('subjects/sub-%s/DCM_sub-%s.mat',sub,sub),'DCM');
  spm_dcm_fmri_check(S.DCM);
  savefig_('Graphics','2_dcm_diagnostics.png'); fprintf('saved 2_dcm_diagnostics.png\n');
catch e; fprintf('DCM check failed: %s\n',e.message); end

% ---- 3. PEB Bayesian model comparison (BMC) ----
try
  P=load('PEB_transdx.mat','PEB');
  spm_dcm_peb_bmc(P.PEB);
  savefig_('Graphics','3_peb_bmc.png'); fprintf('saved 3_peb_bmc.png\n');
catch e; fprintf('BMC failed: %s\n',e.message); end

% ---- 4. PEB parameter review (group effects) ----
try
  P=load('PEB_transdx.mat','BMA','GCM');
  spm_dcm_peb_review(P.BMA, P.GCM);
  savefig_('Graphics','4_peb_review.png'); fprintf('saved 4_peb_review.png\n');
catch e; fprintf('PEB review failed: %s\n',e.message); end

fprintf('\nAll figures in %s\n', figdir);
