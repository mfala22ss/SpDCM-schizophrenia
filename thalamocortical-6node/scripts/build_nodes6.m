% build_nodes6.m - 6 clean thalamocortical nodes (all LF>=0.67, screened).
% Dual-thalamus dual-arm:  cognitive = MD-thal->DLPFC,ACC ; sensory = Pulvinar->STG,Visual.
% Bilateral spheres (ACC midline) resampled to the fMRIPrep BOLD grid.
% Coords MNI - [V]=verify vs atlas before trusting. Requires SPM on path.
clear all; clc; spm('defaults','FMRI'); %#ok<CLALL>
outdir ='/path/to/datasets/spdcm/nodes6';
REFBOLD='/path/to/datasets/derivatives/fmriprep/sub-10159/func/sub-10159_task-rest_bold_space-MNI152NLin2009cAsym_preproc.nii.gz';
if ~exist(outdir,'dir'); mkdir(outdir); end
ref=char(gunzip(REFBOLD,outdir)); V=spm_vol([ref ',1']); dim=V.dim; mat=V.mat;
[x,y,z]=ndgrid(1:dim(1),1:dim(2),1:dim(3)); mm=mat*[x(:) y(:) z(:) ones(numel(x),1)]'; mm=mm(1:3,:)';

S=struct('name',{'node1_MDthal','node2_Pulvinar','node3_DLPFC','node4_ACC','node5_STG','node6_Visual'}, ...
  'c',{[-5 -18 8;5 -18 8], [-16 -28 8;16 -28 8], [-42 30 30;42 30 30], [0 24 28], [-50 -20 6;50 -20 6], [-8 -84 4;8 -84 4]}, ...
  'r',{4,4,8,8,6,6});                                             % [V] Pulvinar, STG coords
for k=1:numel(S)
  msk=false(dim);
  for j=1:size(S(k).c,1); msk(sqrt(sum((mm-S(k).c(j,:)).^2,2))<=S(k).r)=true; end
  Vo=V; Vo.fname=fullfile(outdir,[S(k).name '.nii']); Vo.dt=[2 0]; Vo.pinfo=[1;0;0];
  spm_write_vol(Vo,double(reshape(msk,dim)));
  fprintf('%-16s: %d voxels\n',S(k).name,nnz(msk));
end
fprintf('6 nodes written to %s\n',outdir);
