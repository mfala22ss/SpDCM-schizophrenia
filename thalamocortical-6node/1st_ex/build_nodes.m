% build_nodes.m  (1st ex - FIRST-RESULT brainstem pipeline, kept as-is)
% Node 1 = pontine-cholinergic (Bianciardi PTg + LDTg, bilateral, merged).
% Nodes 2-4 = MD-thalamus, visual, DLPFC (bilateral spheres).
% Resampled to the fMRIPrep BOLD grid. Requires SPM on path.
%
% NOTE: this is the node set that produced the first (misleading) VE ~0.62 result.
% The pontine node's coherence was later shown to be cardiac/CSF pulsation, not neural
% (see README.md in this folder). Kept here so that first result is reproducible.
clear; clc; spm('defaults','FMRI');

BASE   = '/path/to/datasets/1st ex';
atlas  = '/path/to/Downloads/BrainstemNavigatorv1.0/1.0/2a.BrainstemNucleiAtlas_MNI/labels_thresholded_binary_0.35';
outdir = fullfile(BASE,'nodes');
REFBOLD= '/path/to/datasets/derivatives/fmriprep/sub-10159/func/sub-10159_task-rest_bold_space-MNI152NLin2009cAsym_preproc.nii.gz';
if ~exist(outdir,'dir'); mkdir(outdir); end
assert(exist(REFBOLD,'file')==2,'REFBOLD not found');
ref = char(gunzip(REFBOLD, outdir)); ref3d = [ref ',1'];

% --- NODE 1: pontine cholinergic (PTg + LDTg, both sides, merged) ---
pmasks = {'PTg_l','PTg_r','LDTg_CGPn_l','LDTg_CGPn_r'};
inp = {ref3d};
for i=1:numel(pmasks)
  g = fullfile(atlas,[pmasks{i} '.nii.gz']);
  assert(exist(g,'file')==2,'missing atlas mask %s',g);
  inp{end+1} = char(gunzip(g, outdir)); %#ok<SAGROW>
end
spm_imcalc(inp, fullfile(outdir,'node1_pontine_cholinergic.nii'), ...
  '(i2+i3+i4+i5)>0', struct('dmtx',0,'mask',0,'interp',0,'dtype',2));

% --- NODES 2-4: bilateral spheres (MNI coords - VERIFY) ---
V=spm_vol(ref3d); dim=V.dim; mat=V.mat;
[x,y,z]=ndgrid(1:dim(1),1:dim(2),1:dim(3));
mm=mat*[x(:) y(:) z(:) ones(numel(x),1)]'; mm=mm(1:3,:)';
S = struct('name',{'node2_MD_thalamus','node3_visual','node4_DLPFC'}, ...
  'c',{[-5 -18 8;5 -18 8],[-8 -84 4;8 -84 4],[-42 30 30;42 30 30]}, ...
  'r',{4,6,8});
for k=1:numel(S)
  msk=false(dim);
  for j=1:size(S(k).c,1); msk(sqrt(sum((mm-S(k).c(j,:)).^2,2))<=S(k).r)=true; end
  Vo=V; Vo.fname=fullfile(outdir,[S(k).name '.nii']); Vo.dt=[2 0]; Vo.pinfo=[1;0;0];
  spm_write_vol(Vo,double(reshape(msk,dim)));
  fprintf('%s: %d voxels\n',S(k).name,nnz(msk));
end
n1=spm_read_vols(spm_vol(fullfile(outdir,'node1_pontine_cholinergic.nii')));
fprintf('node1_pontine_cholinergic: %d voxels\n',nnz(n1));
fprintf('nodes written to %s\n',outdir);
