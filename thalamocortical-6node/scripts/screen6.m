% screen6.m - LF quality screen of the 6 candidate thalamocortical nodes,
% BEFORE building any DCM. Green-light a node only if LF ~ cortical (>=~0.65).
% Nodes: MD-thal, AV-thal, DLPFC, ACC, STG(auditory), Visual.
% Coords flagged [V]=verify vs atlas. Reuses existing masks where built.
clear all; clc; spm('defaults','FMRI'); %#ok<CLALL>
deriv ='/path/to/datasets/derivatives/fmriprep';
nodes ='/path/to/datasets/spdcm/nodes';
TR=2.0; LFcut=0.10; NSUB=20;

d=dir(fullfile(deriv,'sub-*')); d=d([d.isdir]); alls=erase({d.name},'sub-'); keep={};
for i=1:numel(alls)
  bz=fullfile(deriv,['sub-' alls{i}],'func',['sub-' alls{i} '_task-rest_bold_space-MNI152NLin2009cAsym_preproc.nii.gz']);
  if exist(bz,'file'); keep{end+1}=alls{i}; end %#ok<SAGROW>
end
subs=keep(unique(round(linspace(1,numel(keep),min(NSUB,numel(keep))))));
fprintf('sampling %d of %d\n',numel(subs),numel(keep));

b1=fullfile(deriv,['sub-' subs{1}],'func',['sub-' subs{1} '_task-rest_bold_space-MNI152NLin2009cAsym_preproc.nii.gz']);
tmp=tempname; g=char(gunzip(b1,tmp)); V0=spm_vol([g ',1']); dim=V0.dim; mat=V0.mat;
[x,y,z]=ndgrid(1:dim(1),1:dim(2),1:dim(3)); mm=mat*[x(:) y(:) z(:) ones(numel(x),1)]'; mm=mm(1:3,:)';

% sphere helper via loop (no subfunction)
mk=@(C,r) reshape(any(cell2mat(arrayfun(@(j) sqrt(sum((mm-C(j,:)).^2,2))<=r, 1:size(C,1),'uni',0)),2),dim);

MD  = spm_read_vols(spm_vol(fullfile(nodes,'node1_MD_thalamus.nii')))>0.5;   % [±5,-18,8] existing
AV  = mk([8 -6 8; -8 -6 8], 3);                                              % [V] anterior-ventral thalamus
DL  = spm_read_vols(spm_vol(fullfile(nodes,'node4_DLPFC.nii')))>0.5;         % existing
AC  = spm_read_vols(spm_vol(fullfile(nodes,'node2_ACC.nii')))>0.5;           % existing
STG = mk([50 -20 6; -50 -20 6], 6);                                          % [V] superior-temporal/auditory
VIS = spm_read_vols(spm_vol(fullfile(nodes,'node3_visual.nii')))>0.5;        % existing

idxv={find(MD),find(AV),find(DL),find(AC),find(STG),find(VIS)};
nm={'MDthal','AVthal','DLPFC','ACC','STG','Visual'}; nR=numel(nm);
LF=nan(numel(subs),nR); VOX=cellfun(@numel,idxv);
fprintf('[vox] '); for r=1:nR; fprintf('%s=%d ',nm{r},VOX(r)); end; fprintf('\n');

for s=1:numel(subs)
  bz=fullfile(deriv,['sub-' subs{s}],'func',['sub-' subs{s} '_task-rest_bold_space-MNI152NLin2009cAsym_preproc.nii.gz']);
  if ~exist(bz,'file'); continue; end
  tt=tempname; bold=char(gunzip(bz,tt)); Vb=spm_vol(bold); T=numel(Vb);
  Y=reshape(spm_read_vols(Vb),[],T); nrow=size(Y,1);
  for r=1:nR
    idx=idxv{r}; idx=idx(idx>=1 & idx<=nrow); if numel(idx)<3; continue; end
    ts=Y(idx,:); good=all(isfinite(ts),2)&any(ts~=0,2); ts=ts(good,:);
    if size(ts,1)<3; continue; end
    m=mean(ts-mean(ts,2),1); m=m-mean(m);
    P=abs(fft(m)).^2; f=(0:T-1)/(T*TR); half=2:floor(T/2);
    LF(s,r)=sum(P(half(f(half)<LFcut)))/sum(P(half));
  end
  fprintf('%-7s',subs{s}); for r=1:nR; fprintf(' | %4.2f',LF(s,r)); end; fprintf('\n');
  rmdir(tt,'s');
end
fprintf('\n%-7s','NODE:');  for r=1:nR; fprintf(' | %6s',nm{r}); end
fprintf('\n%-7s','MEANlf'); for r=1:nR; fprintf(' | %5.2f ',mean(LF(:,r),'omitnan')); end
fprintf('\n\nGreen-light node if MEANlf >= ~0.65 (cortical-grade). Below => contaminated, do not use.\n');
