function build_nodes(setname)
% build_nodes  Write spherical node masks for a node set onto the BOLD grid.
%   build_nodes('dmn')  or  build_nodes('thal6')
%
%   Replaces build_nodes / build_nodes6 / build_nodes_dmn. Coordinates come
%   from node_sets.m. The reference grid is auto-selected from the first
%   available subject (all fMRIPrep MNI outputs share one grid), so no
%   subject id is hardcoded.
if nargin < 1; error('usage: build_nodes(''dmn''), build_nodes(''thal6''), or build_nodes(cfg_struct)'); end
spm('defaults','FMRI');
if isstruct(setname); cfg = setname; else; cfg = node_sets(setname); end   % accept name or cfg
deriv = '/path/to/datasets/derivatives/fmriprep';

% pick any available rest BOLD as the grid reference
dd = dir(fullfile(deriv,'sub-*'));
ref = '';
for i = 1:numel(dd)
  c = fullfile(deriv, dd(i).name, 'func', ...
      [dd(i).name '_task-rest_bold_space-MNI152NLin2009cAsym_preproc.nii.gz']);
  if exist(c,'file'); ref = c; break; end
end
assert(~isempty(ref), 'no rest BOLD found under %s (download first)', deriv);

if ~exist(cfg.nodedir,'dir'); mkdir(cfg.nodedir); end
refnii = char(gunzip(ref, cfg.nodedir));
V = spm_vol([refnii ',1']); dim = V.dim; mat = V.mat;
[x,y,z] = ndgrid(1:dim(1), 1:dim(2), 1:dim(3));
mm = mat * [x(:) y(:) z(:) ones(numel(x),1)]'; mm = mm(1:3,:)';

for k = 1:size(cfg.nodes,1)
  nm = cfg.nodes{k,1}; coords = cfg.nodes{k,2}; r = cfg.nodes{k,3};
  msk = false(dim);
  for j = 1:size(coords,1)
    msk(sqrt(sum((mm - coords(j,:)).^2, 2)) <= r) = true;
  end
  Vo = V; Vo.fname = fullfile(cfg.nodedir,[nm '.nii']); Vo.dt = [2 0]; Vo.pinfo = [1;0;0];
  spm_write_vol(Vo, double(reshape(msk, dim)));
  fprintf('%-16s: %d voxels\n', nm, nnz(msk));
end
delete(refnii);   % grid reference no longer needed
fprintf('%s nodes -> %s\n', cfg.name, cfg.nodedir);
end
