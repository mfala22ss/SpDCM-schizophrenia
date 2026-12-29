% test_pgo.m - VE vs LF across ROIs (fresh file, no local functions, numeric idx).
% ROIs: PONS(PTg+LDTg) PPN(PTg) LGN V1 DLPFC(clean ref) CSF(pulsation ref).
%   VE = s(1)^2/sum(s.^2)  coherence (old, size-confounded metric)
%   LF = power<0.1Hz/total  neural if HIGH, pulsation if LOW (valid metric)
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
fprintf('sampling %d of %d: %s\n',numel(subs),numel(keep),strjoin(subs,' '));

b1=fullfile(deriv,['sub-' subs{1}],'func',['sub-' subs{1} '_task-rest_bold_space-MNI152NLin2009cAsym_preproc.nii.gz']);
tmp=tempname; g=char(gunzip(b1,tmp)); ref=[g ',1']; V0=spm_vol(ref); dim=V0.dim; mat=V0.mat;
[x,y,z]=ndgrid(1:dim(1),1:dim(2),1:dim(3)); mm=mat*[x(:) y(:) z(:) ones(numel(x),1)]'; mm=mm(1:3,:)';

% sphere masks inline (no subfunction)
lgnC=[23 -24 -4;-23 -24 -4]; lgnR=3; Mlgn=false(dim);
for j=1:2; Mlgn(sqrt(sum((mm-lgnC(j,:)).^2,2))<=lgnR)=true; end
csfC=[14 -20 18;-14 -20 18]; csfR=4; Mcsf=false(dim);
for j=1:2; Mcsf(sqrt(sum((mm-csfC(j,:)).^2,2))<=csfR)=true; end

ppnf=fullfile(tmp,'ppn.nii');
spm_imcalc({ref, fullfile(nodes,'PTg_l.nii'), fullfile(nodes,'PTg_r.nii')}, ppnf, '(i2+i3)>0', struct('interp',0));
Mp  = spm_read_vols(spm_vol(fullfile(nodes,'node1_pontine_cholinergic.nii')))>0.5;
Mppn= spm_read_vols(spm_vol(ppnf))>0.5;
Mv1 = spm_read_vols(spm_vol(fullfile(nodes,'node3_visual.nii')))>0.5;
Md  = spm_read_vols(spm_vol(fullfile(nodes,'node4_DLPFC.nii')))>0.5;

idxv={find(Mp),find(Mppn),find(Mlgn),find(Mv1),find(Md),find(Mcsf)};
nm={'PONS','PPN','LGN','V1','DLPFC','CSF'}; nR=numel(nm);
VE=nan(numel(subs),nR); LF=nan(numel(subs),nR);
fprintf('[diag] dim=%s  PONS=%d PPN=%d LGN=%d V1=%d DLPFC=%d CSF=%d vox\n', ...
  mat2str(dim),numel(idxv{1}),numel(idxv{2}),numel(idxv{3}),numel(idxv{4}),numel(idxv{5}),numel(idxv{6}));

for s=1:numel(subs)
  bz=fullfile(deriv,['sub-' subs{s}],'func',['sub-' subs{s} '_task-rest_bold_space-MNI152NLin2009cAsym_preproc.nii.gz']);
  if ~exist(bz,'file'); continue; end
  tt=tempname; bold=char(gunzip(bz,tt)); Vb=spm_vol(bold); T=numel(Vb);
  Y=reshape(spm_read_vols(Vb),[],T); nrow=size(Y,1);
  for r=1:nR
    idx=idxv{r}; idx=idx(idx>=1 & idx<=nrow);
    if numel(idx)<3; continue; end
    ts=Y(idx,:);
    good=all(isfinite(ts),2) & any(ts~=0,2); ts=ts(good,:);
    if size(ts,1)<3; continue; end
    ts=ts-mean(ts,2);
    sv=svd(ts','econ'); VE(s,r)=sv(1)^2/sum(sv.^2);
    m=mean(ts,1); m=m-mean(m);
    P=abs(fft(m)).^2; f=(0:T-1)/(T*TR); half=2:floor(T/2);
    keepf=half(f(half)<LFcut);
    LF(s,r)=sum(P(keepf))/sum(P(half));
  end
  fprintf('%-7s',subs{s}); for r=1:nR; fprintf(' | %4.2f/%4.2f',VE(s,r),LF(s,r)); end; fprintf('\n');
  rmdir(tt,'s');
end
fprintf('\n%-7s','ROI:');   for r=1:nR; fprintf(' |  %5s ',nm{r}); end
fprintf('\n%-7s','MEANve'); for r=1:nR; fprintf(' | %6.2f ',mean(VE(:,r),'omitnan')); end
fprintf('\n%-7s','MEANlf'); for r=1:nR; fprintf(' | %6.2f ',mean(LF(:,r),'omitnan')); end
fprintf('\n\nREAD: VE high on CSF => VE cannot flag non-neural. LF is the test.\n');
fprintf('PGO usable only if PPN/LGN/V1 LF ~ DLPFC (not ~ CSF).\n');
