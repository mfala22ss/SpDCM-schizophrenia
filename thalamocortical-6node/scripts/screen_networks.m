% screen_networks.m - one screen for BOTH options. Raw signal, all control subjects.
% Nuclei (atlas, bilateral): VTA_PBP, SN, PnO_PnC.
% Targets (spheres): striatum (NAcc/caudate/putamen), salience (insula/dACC),
%                    DMN (PCC/mPFC/LIPL/RIPL), DLPFC.
% Reports: per-node low-freq quality (LF) + nucleus<->target correlation (group mean).
clear; clc; spm('defaults','FMRI');
atlas ='/path/to/Downloads/BrainstemNavigatorv1.0/1.0/2a.BrainstemNucleiAtlas_MNI/labels_thresholded_binary_0.35';
deriv ='/path/to/datasets/derivatives/fmriprep'; tmp=tempdir; TR=2.0;
nuc={'VTA_PBP','SN','PnO_PnC'};
% target spheres: name, centres (MNI, bilateral where 2 rows), radius (VERIFY coords)
tg=struct('name',{'NAcc','Caud','Put','Insula','dACC','PCC','mPFC','LIPL','RIPL','DLPFC'}, ...
 'c',{[-10 12 -8;10 12 -8],[-13 12 9;13 12 9],[-26 4 2;26 4 2],[-38 18 -2;38 18 -2], ...
      [0 20 30],[0 -52 26],[3 54 -2],[-46 -66 30],[48 -62 32],[-42 30 30;42 30 30]}, ...
 'r',{4,5,6,6,6,8,8,8,8,8});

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
for k=1:numel(tg)
  msk=false(dim);
  for j=1:size(tg(k).c,1); msk(sqrt(sum((mm-tg(k).c(j,:)).^2,2))<=tg(k).r)=true; end
  masks{end+1}=msk; names{end+1}=tg(k).name; %#ok<SAGROW>
end
nN=numel(names); nNuc=numel(nuc);
for i=1:nN; fprintf('%-8s %d vox\n',names{i},nnz(masks{i})); end

d=dir(fullfile(deriv,'sub-*')); d=d([d.isdir]);
LF=[]; FCsum=zeros(nN); ns=0;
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
  LF(end+1,:)=lrow; FCsum=FCsum+corrcoef(E); ns=ns+1; %#ok<SAGROW>
end
FC=FCsum/ns;

fprintf('\n--- signal quality LF (n=%d; neural if high) ---\n',ns);
for i=1:nN; fprintf('%-8s %.2f\n',names{i},mean(LF(:,i))); end

fprintf('\n--- FC: nucleus <-> target (mean r) ---\n%-8s','');
for k=nNuc+1:nN; fprintf('%7s',names{k}); end; fprintf('\n');
for i=1:nNuc
  fprintf('%-8s',names{i});
  for k=nNuc+1:nN; fprintf('%7.2f',FC(i,k)); end; fprintf('\n');
end
fprintf('\n|r|>0.3 = strong coupling (model it). Striatum/salience = Option A; DMN/DLPFC = Option B.\n');

function v=lowfreq(u,TR)
  u=u-mean(u); N=numel(u); P=abs(fft(u)).^2; f=(0:N-1)/(N*TR); h=1:floor(N/2);
  P=P(h); f=f(h); v=sum(P(f<0.1))/sum(P);
end
