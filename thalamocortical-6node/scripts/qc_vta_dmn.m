% qc_vta_dmn.m - test midbrain/pontine nuclei (VTA_PBP, PnO, PTg) + their functional
% connection to the DMN (PCC, mPFC, LIPL, RIPL). Raw signal, all control subjects.
% Reports: per-node low-freq quality (LF) + nucleus<->DMN correlation (group mean).
clear; clc; spm('defaults','FMRI');
atlas ='/path/to/Downloads/BrainstemNavigatorv1.0/1.0/2a.BrainstemNucleiAtlas_MNI/labels_thresholded_binary_0.35';
deriv ='/path/to/datasets/derivatives/fmriprep'; tmp=tempdir; TR=2.0;
nuc={'VTA_PBP','PnO_PnC','PTg'};
dnames={'PCC','mPFC','LIPL','RIPL'};
dc={[0 -52 26],[3 54 -2],[-46 -66 30],[48 -62 32]}; drad=8;

bz=fullfile(deriv,'sub-10159','func','sub-10159_task-rest_bold_space-MNI152NLin2009cAsym_preproc.nii.gz');
ref3d=[char(gunzip(bz,tmp)) ',1'];
V=spm_vol(ref3d); dim=V.dim; mat=V.mat;
[x,y,z]=ndgrid(1:dim(1),1:dim(2),1:dim(3)); mm=mat*[x(:) y(:) z(:) ones(numel(x),1)]'; mm=mm(1:3,:)';

masks={}; names={};
for c=1:numel(nuc)
  l=fullfile(atlas,[nuc{c} '_l.nii.gz']); r=fullfile(atlas,[nuc{c} '_r.nii.gz']);
  out=fullfile(tmp,[nuc{c} '_b.nii']);
  spm_imcalc({ref3d; char(gunzip(l,tmp)); char(gunzip(r,tmp))}, out, ...
    '(i2+i3)>0', struct('dmtx',0,'mask',0,'interp',0,'dtype',2));
  masks{end+1}=spm_read_vols(spm_vol(out))>0.5; names{end+1}=nuc{c}; %#ok<SAGROW>
end
for k=1:numel(dnames)
  msk=false(dim); msk(sqrt(sum((mm-dc{k}).^2,2))<=drad)=true;
  masks{end+1}=msk; names{end+1}=dnames{k}; %#ok<SAGROW>
end
nN=numel(names);
for i=1:nN; fprintf('%-10s %d vox\n',names{i},nnz(masks{i})); end

d=dir(fullfile(deriv,'sub-*')); d=d([d.isdir]);
LF=[]; FCsum=zeros(nN); nsub=0;
for a=1:numel(d)
  sub=erase(d(a).name,'sub-');
  b=fullfile(deriv,d(a).name,'func',['sub-' sub '_task-rest_bold_space-MNI152NLin2009cAsym_preproc.nii.gz']);
  if ~exist(b,'file'); continue; end
  bb=char(gunzip(b,tmp)); Y=spm_read_vols(spm_vol(bb)); T=size(Y,4); Y2=reshape(Y,[],T).'; delete(bb);
  E=zeros(T,nN); lrow=zeros(1,nN);
  for i=1:nN
    Yv=Y2(:,masks{i}(:)); Yv=Yv-mean(Yv,1);
    [U,~,~]=svd(Yv,'econ'); E(:,i)=U(:,1); lrow(i)=lowfreq(U(:,1),TR);
  end
  LF(end+1,:)=lrow; FCsum=FCsum+corrcoef(E); nsub=nsub+1; %#ok<SAGROW>
end
FC=FCsum/nsub;

fprintf('\n--- signal quality (low-freq fraction, n=%d) ---\n',nsub);
for i=1:nN; fprintf('%-10s %.2f\n',names{i},mean(LF(:,i))); end

fprintf('\n--- functional connectivity: nucleus <-> DMN (mean r) ---\n');
fprintf('%-10s','');
for k=4:nN; fprintf('%8s',names{k}); end; fprintf('\n');
for i=1:3
  fprintf('%-10s',names{i});
  for k=4:nN; fprintf('%8.2f',FC(i,k)); end; fprintf('\n');
end
fprintf('\n(|r|>~0.2 group-mean = a real coupling worth modelling with spDCM.)\n');

function v=lowfreq(u,TR)
  u=u-mean(u); N=numel(u); P=abs(fft(u)).^2; f=(0:N-1)/(N*TR); h=1:floor(N/2);
  P=P(h); f=f(h); v=sum(P(f<0.1))/sum(P);
end
