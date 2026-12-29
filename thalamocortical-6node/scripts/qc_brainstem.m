% qc_brainstem.m - does ANY brainstem arousal nucleus escape pulsation at 3T?
% Builds bilateral masks (Bianciardi atlas) for LC, LDTg, PTg, PnO, VTA_PBP + DLPFC
% reference, reads raw fMRIPrep BOLD, reports low-freq (<0.1 Hz) fraction per nucleus.
% If all brainstem nuclei are low (~0.45) like the pons -> problem is LOCATION (near
% basilar artery / 4th ventricle), not the specific nucleus.
clear; clc; spm('defaults','FMRI');
atlas ='/path/to/Downloads/BrainstemNavigatorv1.0/1.0/2a.BrainstemNucleiAtlas_MNI/labels_thresholded_binary_0.35';
deriv ='/path/to/datasets/derivatives/fmriprep';
nodedir='/path/to/datasets/spdcm/nodes'; tmp=tempdir; TR=2.0;
cand={'LC','LDTg_CGPn','PTg','PnO_PnC','VTA_PBP'};

bz=fullfile(deriv,'sub-10159','func','sub-10159_task-rest_bold_space-MNI152NLin2009cAsym_preproc.nii.gz');
ref3d=[char(gunzip(bz,tmp)) ',1'];

masks={}; names={};
for c=1:numel(cand)
  l=fullfile(atlas,[cand{c} '_l.nii.gz']); r=fullfile(atlas,[cand{c} '_r.nii.gz']);
  if ~exist(l,'file')||~exist(r,'file'); fprintf('skip %s\n',cand{c}); continue; end
  out=fullfile(tmp,[cand{c} '_b.nii']);
  spm_imcalc({ref3d; char(gunzip(l,tmp)); char(gunzip(r,tmp))}, out, ...
    '(i2+i3)>0', struct('dmtx',0,'mask',0,'interp',0,'dtype',2));
  masks{end+1}=spm_read_vols(spm_vol(out))>0.5; names{end+1}=cand{c}; %#ok<SAGROW>
end
dl=fullfile(nodedir,'node4_DLPFC.nii');
if exist(dl,'file'); masks{end+1}=spm_read_vols(spm_vol(dl))>0.5; names{end+1}='DLPFC'; end %#ok<SAGROW>
for i=1:numel(names); fprintf('%-12s %d vox\n',names{i},nnz(masks{i})); end

d=dir(fullfile(deriv,'sub-*')); d=d([d.isdir]); LF=[];
for a=1:numel(d)
  sub=erase(d(a).name,'sub-');
  b=fullfile(deriv,d(a).name,'func',['sub-' sub '_task-rest_bold_space-MNI152NLin2009cAsym_preproc.nii.gz']);
  if ~exist(b,'file'); continue; end
  bb=char(gunzip(b,tmp)); Y=spm_read_vols(spm_vol(bb)); T=size(Y,4); Y2=reshape(Y,[],T).'; delete(bb);
  row=zeros(1,numel(names));
  for i=1:numel(names); m=masks{i}; row(i)=lowfreq(Y2(:,m(:)),TR); end
  LF(end+1,:)=row; %#ok<SAGROW>
end
fprintf('\n%-12s %8s\n','nucleus','meanLF');
for i=1:numel(names); fprintf('%-12s %8.2f\n',names{i},mean(LF(:,i))); end
fprintf('\nLF high=neural, low=pulsation. All brainstem ~0.45 -> location problem, not nucleus.\n');

function v=lowfreq(Yv,TR)
  Yv=Yv-mean(Yv,1); [U,~,~]=svd(Yv,'econ'); u=U(:,1);
  N=numel(u); P=abs(fft(u)).^2; f=(0:N-1)/(N*TR); h=1:floor(N/2); P=P(h); f=f(h); v=sum(P(f<0.1))/sum(P);
end
