% screen_thal2.m - find a clean second ("hyper-arm") thalamic node to replace AV.
% AV [±8,-6,8] failed LF (0.60, near 3rd ventricle). Test lateral candidates.
% Green-light the cleanest that clears ~0.65. Coords [V]=verify vs atlas.
clear all; clc; spm('defaults','FMRI'); %#ok<CLALL>
deriv ='/path/to/datasets/derivatives/fmriprep';
TR=2.0; LFcut=0.10; NSUB=20;

d=dir(fullfile(deriv,'sub-*')); d=d([d.isdir]); alls=erase({d.name},'sub-'); keep={};
for i=1:numel(alls)
  bz=fullfile(deriv,['sub-' alls{i}],'func',['sub-' alls{i} '_task-rest_bold_space-MNI152NLin2009cAsym_preproc.nii.gz']);
  if exist(bz,'file'); keep{end+1}=alls{i}; end %#ok<SAGROW>
end
subs=keep(unique(round(linspace(1,numel(keep),min(NSUB,numel(keep))))));

b1=fullfile(deriv,['sub-' subs{1}],'func',['sub-' subs{1} '_task-rest_bold_space-MNI152NLin2009cAsym_preproc.nii.gz']);
tmp=tempname; g=char(gunzip(b1,tmp)); V0=spm_vol([g ',1']); dim=V0.dim; mat=V0.mat;
[x,y,z]=ndgrid(1:dim(1),1:dim(2),1:dim(3)); mm=mat*[x(:) y(:) z(:) ones(numel(x),1)]'; mm=mm(1:3,:)';
mk=@(C,r) reshape(any(cell2mat(arrayfun(@(j) sqrt(sum((mm-C(j,:)).^2,2))<=r, 1:size(C,1),'uni',0)),2),dim);

% candidate hyper-arm thalamic nodes (lateral -> away from ventricle)
cand={ 'VL   [14,-18,6]r3',  mk([14 -18 6;-14 -18 6],3); ...
       'VPL  [16,-20,4]r3',  mk([16 -20 4;-16 -20 4],3); ...
       'VA   [12,-8,6] r3',  mk([12 -8 6;-12 -8 6],3); ...
       'Pulv [16,-28,8]r4',  mk([16 -28 8;-16 -28 8],4) };
nm=cand(:,1)'; masks=cand(:,2)'; idxv=cellfun(@find,masks,'uni',0); nR=numel(nm);
LF=nan(numel(subs),nR);
fprintf('[vox] '); for r=1:nR; fprintf('%s=%d  ',nm{r},numel(idxv{r})); end; fprintf('\n');

for s=1:numel(subs)
  bz=fullfile(deriv,['sub-' subs{s}],'func',['sub-' subs{s} '_task-rest_bold_space-MNI152NLin2009cAsym_preproc.nii.gz']);
  if ~exist(bz,'file'); continue; end
  tt=tempname; bold=char(gunzip(bz,tt)); Vb=spm_vol(bold); T=numel(Vb);
  Y=reshape(spm_read_vols(Vb),[],T); nrow=size(Y,1);
  for r=1:nR
    idx=idxv{r}; idx=idx(idx>=1&idx<=nrow); if numel(idx)<3; continue; end
    ts=Y(idx,:); good=all(isfinite(ts),2)&any(ts~=0,2); ts=ts(good,:);
    if size(ts,1)<3; continue; end
    m=mean(ts-mean(ts,2),1); m=m-mean(m);
    P=abs(fft(m)).^2; f=(0:T-1)/(T*TR); half=2:floor(T/2);
    LF(s,r)=sum(P(half(f(half)<LFcut)))/sum(P(half));
  end
end
fprintf('\n%-7s','NODE:');  for r=1:nR; fprintf(' | %-16s',nm{r}); end
fprintf('\n%-7s','MEANlf'); for r=1:nR; fprintf(' | %-16.2f',mean(LF(:,r),'omitnan')); end
fprintf('\n\nPick cleanest >=0.65 as the hyper-arm thalamic node (pairs with MD for split-thalamus).\n');
