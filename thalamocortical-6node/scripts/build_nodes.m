% build_nodes.m - build the 4 thalamocortical DCM node masks (all clean tissue).
% Nodes: mediodorsal thalamus, ACC, visual/occipital, DLPFC. Bilateral spheres,
% resampled to the fMRIPrep BOLD grid. (Pontine node dropped - unusable at 3T.)
% Coordinates are MNI - VERIFY against an atlas. Requires SPM on path.
clear; clc; spm('defaults','FMRI');
outdir ='/path/to/datasets/spdcm/nodes';
REFBOLD='/path/to/datasets/derivatives/fmriprep/sub-10159/func/sub-10159_task-rest_bold_space-MNI152NLin2009cAsym_preproc.nii.gz';
if ~exist(outdir,'dir'); mkdir(outdir); end
assert(exist(REFBOLD,'file')==2,'REFBOLD not found');
ref=char(gunzip(REFBOLD,outdir)); V=spm_vol([ref ',1']); dim=V.dim; mat=V.mat;
[x,y,z]=ndgrid(1:dim(1),1:dim(2),1:dim(3));
mm=mat*[x(:) y(:) z(:) ones(numel(x),1)]'; mm=mm(1:3,:)';

S=struct('name',{'node1_MD_thalamus','node2_ACC','node3_visual','node4_DLPFC'}, ...
  'c',{[-5 -18 8;5 -18 8],[0 24 28],[-8 -84 4;8 -84 4],[-42 30 30;42 30 30]}, ...
  'r',{4,8,6,8});
for k=1:numel(S)
  msk=false(dim);
  for j=1:size(S(k).c,1); msk(sqrt(sum((mm-S(k).c(j,:)).^2,2))<=S(k).r)=true; end
  Vo=V; Vo.fname=fullfile(outdir,[S(k).name '.nii']); Vo.dt=[2 0]; Vo.pinfo=[1;0;0];
  spm_write_vol(Vo,double(reshape(msk,dim)));
  fprintf('%s: %d voxels\n',S(k).name,nnz(msk));
end
fprintf('thalamocortical nodes written to %s\n',outdir);
