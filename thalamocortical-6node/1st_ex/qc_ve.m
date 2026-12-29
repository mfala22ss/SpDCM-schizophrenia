% qc_ve.m  (1st ex) - the ORIGINAL first-result QC: pontine node VE.
% Loads each subject's pontine VOI and prints 1st-eigenvariate variance explained (VE).
% This reproduces the first (misleading) "VE ~0.62 = usable" read.
% WARNING: high VE = coherent signal, NOT proof of neural signal. The pontine coherence
% was later shown to be cardiac/CSF pulsation (see README.md). Kept for reproducibility.
clear; clc;
outroot='/path/to/datasets/1st ex/subjects';
d=dir(fullfile(outroot,'sub-*'));
fprintf('\n%-10s %6s %6s\n','sub','vox','VE');
VE=[];
for i=1:numel(d)
  f=fullfile(outroot,d(i).name,'glm','VOI_node1_pontine_cholinergic_1.mat');
  if ~exist(f,'file'); continue; end
  S=load(f,'xY'); ve=S.xY.s(1)/sum(S.xY.s);
  VE(end+1)=ve; %#ok<SAGROW>
  fprintf('%-10s %6d %6.2f\n', erase(d(i).name,'sub-'), size(S.xY.y,2), ve);
end
fprintf('\nMEAN pontine VE = %.2f  (n=%d)\n', mean(VE), numel(VE));
fprintf('Read: >0.5 looks "usable" - but VE only measures COHERENCE, not neural origin.\n');
