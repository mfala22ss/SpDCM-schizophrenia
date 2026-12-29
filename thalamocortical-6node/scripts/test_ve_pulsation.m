% test_ve_pulsation.m - VE vs LF across ROIs to test signal origin + PGO pathway.
% ROIs: PONS(PTg+LDTg) PPN(PTg upper) LGN V1 DLPFC(clean ref) CSF(pulsation ref).
%   VE = s(1)^2/sum(s.^2)  (within-ROI coherence; the OLD, size-confounded metric)
%   LF = power<0.1Hz / total  (neural if HIGH, pulsation if LOW; the VALID metric)
% Read: high VE on CSF => VE cannot flag non-neural. LF discriminates.
% PGO pathway PPN->LGN->V1 measurable only if each LF ~ DLPFC (not ~ CSF).
clear; clc; spm('defaults','FMRI');
deriv ='/path/to/datasets/derivatives/fmriprep';
nodes ='/path/to/datasets/spdcm/nodes';
TR=2.0; LFcut=0.10; NSUB=20;

% cohort spread (old CTRL -> new CTRL -> SZ), only subjects with rest BOLD
d=dir(fullfile(deriv,'sub-*')); d=d([d.isdir]); all=erase({d.name},'sub-'); keep={};
for i=1:numel(all)
  bz=fullfile(deriv,['sub-' all{i}],'func',['sub-' all{i} '_task-rest_bold_space-MNI152NLin2009cAsym_preproc.nii.gz']);
  if exist(bz,'file'); keep{end+1}=all{i}; end %#ok<SAGROW>
end
subs=keep(unique(round(linspace(1,numel(keep),min(NSUB,numel(keep))))));
fprintf('sampling %d of %d: %s\n',numel(subs),numel(keep),strjoin(subs,' '));

% reference grid from first subject; gunzip once for imcalc reslice
b1=fullfile(deriv,['sub-' subs{1}],'func',['sub-' subs{1} '_task-rest_bold_space-MNI152NLin2009cAsym_preproc.nii.gz']);
tmp=tempname; g=char(gunzip(b1,tmp)); ref=[g ',1']; V0=spm_vol(ref); dim=V0.dim; mat=V0.mat;
[x,y,z]=ndgrid(1:dim(1),1:dim(2),1:dim(3)); mm=mat*[x(:) y(:) z(:) ones(numel(x),1)]'; mm=mm(1:3,:)';
sph=@(C,r) buildsph(mm,dim,C,r);

% PPN (upper cholinergic = PTg, resliced to BOLD grid via imcalc)
ppnf=fullfile(tmp,'ppn.nii');
spm_imcalc({ref, fullfile(nodes,'PTg_l.nii'), fullfile(nodes,'PTg_r.nii')}, ppnf, '(i2+i3)>0', struct('interp',0));

Mp  = spm_read_vols(spm_vol(fullfile(nodes,'node1_pontine_cholinergic.nii')))>0.5;  % PONS
Mppn= spm_read_vols(spm_vol(ppnf))>0.5;                                              % PPN
Mlgn= sph([23 -24 -4;-23 -24 -4],3);                                                 % LGN  [VERIFY coord]
Mv1 = spm_read_vols(spm_vol(fullfile(nodes,'node3_visual.nii')))>0.5;               % V1
Md  = spm_read_vols(spm_vol(fullfile(nodes,'node4_DLPFC.nii')))>0.5;                % DLPFC
Mcsf= sph([14 -20 18;-14 -20 18],4);                                                 % CSF ventricle
maskv={find(Mp),find(Mppn),find(Mlgn),find(Mv1),find(Md),find(Mcsf)};   % numeric linear idx
nm={'PONS','PPN','LGN','V1','DLPFC','CSF'}; nR=numel(nm);
VE=nan(numel(subs),nR); LF=nan(numel(subs),nR);
fprintf('[diag] dim=%s  PONS=%d PPN=%d LGN=%d V1=%d DLPFC=%d CSF=%d voxels\n', ...
  mat2str(dim), nnz(Mp),nnz(Mppn),nnz(Mlgn),nnz(Mv1),nnz(Md),nnz(Mcsf));

for s=1:numel(subs)
  bz=fullfile(deriv,['sub-' subs{s}],'func',['sub-' subs{s} '_task-rest_bold_space-MNI152NLin2009cAsym_preproc.nii.gz']);
  if ~exist(bz,'file'); continue; end
  tt=tempname; bold=char(gunzip(bz,tt)); Vb=spm_vol(bold); T=numel(Vb);
  Y=reshape(spm_read_vols(Vb),[],T);
  for r=1:nR
   try
    idx=maskv{r}; idx=idx(idx<=size(Y,1));
    ts=Y(idx,:); ts=ts(all(isfinite(ts),2)&any(ts~=0,2),:);
    if size(ts,1)<3; continue; end
    ts=ts-mean(ts,2);
    sv=svd(ts','econ'); VE(s,r)=sv(1)^2/sum(sv.^2);
    m=mean(ts,1); m=m-mean(m);
    P=abs(fft(m)).^2; f=(0:T-1)/(T*TR); half=2:floor(T/2);
    LF(s,r)=sum(P(half(f(half)<LFcut)))/sum(P(half));
   catch ME; fprintf('  [skip %s r=%d: %s]\n',subs{s},r,ME.message); end
  end
  fprintf('%-7s',subs{s}); for r=1:nR; fprintf(' | %4.2f/%4.2f',VE(s,r),LF(s,r)); end; fprintf('\n');
  rmdir(tt,'s');
end
fprintf('\n%-7s','ROI:'); for r=1:nR; fprintf(' |  %5s ',nm{r}); end
fprintf('\n%-7s','MEANve'); for r=1:nR; fprintf(' | %6.2f ',nanmean(VE(:,r))); end
fprintf('\n%-7s','MEANlf'); for r=1:nR; fprintf(' | %6.2f ',nanmean(LF(:,r))); end
fprintf('\n\nREAD: VE high on CSF => VE cannot flag non-neural. LF is the test.\n');
fprintf('PGO route usable only if PPN/LGN/V1 LF ~ DLPFC (not ~ CSF).\n');

function M=buildsph(mm,dim,C,r)
  M=false(dim); for j=1:size(C,1); M(sqrt(sum((mm-C(j,:)).^2,2))<=r)=true; end
end
