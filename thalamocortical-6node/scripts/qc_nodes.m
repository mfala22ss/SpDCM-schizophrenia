% qc_nodes.m - CLEAN, self-contained node quality check (no GLM, no reused state).
% Reads each fMRIPrep BOLD directly, extracts all 4 node masks, and reports per node:
%   VE  = variance explained by the 1st eigenvariate (coherence; size-confounded)
%   LF  = fraction of power below 0.1 Hz (neural if high; pulsation if low)
% Uses RAW signal (aCompCor deflates low-freq, so raw is the trustworthy read).
% This is the definitive feasibility check.
clear; clc; spm('defaults','FMRI');
deriv  ='/path/to/datasets/derivatives/fmriprep';
nodedir='/path/to/datasets/spdcm/nodes';
tmp=tempdir; TR=2.0;
nodes={'node1_pontine_cholinergic','node2_MD_thalamus','node3_visual','node4_DLPFC'};
short={'pons','thalamus','visual','DLPFC'};

M=cell(1,4);
for k=1:4; M{k}=spm_read_vols(spm_vol(fullfile(nodedir,[nodes{k} '.nii'])))>0.5; end
fprintf('mask voxels: '); for k=1:4; fprintf('%s=%d ',short{k},nnz(M{k})); end; fprintf('\n\n');

d=dir(fullfile(deriv,'sub-*')); d=d([d.isdir]);
VE=[]; LF=[]; subs={};
for a=1:numel(d)
  sub=erase(d(a).name,'sub-');
  bz=fullfile(deriv,d(a).name,'func', ...
     ['sub-' sub '_task-rest_bold_space-MNI152NLin2009cAsym_preproc.nii.gz']);
  if ~exist(bz,'file'); continue; end
  b=char(gunzip(bz,tmp)); Y=spm_read_vols(spm_vol(b)); T=size(Y,4);
  Y2=reshape(Y,[],T).'; delete(b);
  vrow=zeros(1,4); lrow=zeros(1,4);
  for k=1:4; [vrow(k),lrow(k)]=qc(Y2(:,M{k}(:)),TR); end
  subs{end+1}=sub; VE(end+1,:)=vrow; LF(end+1,:)=lrow; %#ok<SAGROW>
end
n=numel(subs);
fprintf('%-10s %8s %8s\n','node','meanVE','meanLF');
for k=1:4; fprintf('%-10s %8.2f %8.2f\n',short{k},mean(VE(:,k)),mean(LF(:,k))); end
fprintf('\nn=%d subjects.  LF high = neural, low = pulsation.\n',n);
fprintf('pons LF vs DLPFC LF is the feasibility verdict for the brainstem node.\n');

function [ve,lf]=qc(Yv,TR)
  Yv=Yv-mean(Yv,1);
  [U,Sg,~]=svd(Yv,'econ'); s=diag(Sg).^2; ve=s(1)/sum(s); u=U(:,1);
  N=numel(u); P=abs(fft(u)).^2; f=(0:N-1)/(N*TR); h=1:floor(N/2);
  P=P(h); f=f(h); lf=sum(P(f<0.1))/sum(P);
end
