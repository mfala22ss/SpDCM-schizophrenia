function make_brainnet(setname, opts)
% make_brainnet  Write BrainNet Viewer .node/.edge files and render the surface.
%
%   make_brainnet(node_sets_cholthal())
%   make_brainnet('hipins', struct('covariate','SCHZ'))
%   make_brainnet(cfg, struct('render',false))   % write files only, no figure
%
%   Produces, in paper/brainnet/:
%     <name>_<cov>.node   node coordinates for BrainNet Viewer
%     <name>_<cov>.edge   thresholded directed connection matrix
%   and (if render=true) renders them onto a brain-surface template with
%   BrainNet Viewer, saving <name>_<cov>_brainnet.png for the manuscript.
%
%   BrainNet Viewer: Xia, Wang & He (2013), PLoS ONE 8:e68910. Download at
%   http://www.nitrc.org/projects/bnv/ . Point opts.bnv at the unzipped folder.
%
%   -------------------------------------------------------------------------
%   FILE FORMATS (so you can build these by hand if ever needed)
%   -------------------------------------------------------------------------
%   .node : one row per node, 6 space-separated columns:
%             X  Y  Z  colour  size  label
%           X Y Z are MNI mm; colour is a number mapped to a colormap (here:
%           anatomical territory); size scales the sphere (here: |self-connection|);
%           label has NO spaces (BrainNet splits on whitespace).
%   .edge : an N x N matrix of connection strengths, whitespace-delimited. Row i
%           column j is the edge drawn between node i and node j. We write the
%           DIRECTED A-matrix (A(i,j) = from j to i), thresholded so only
%           connections above the posterior-probability cutoff are shown.
%
%   [ANALYSIS] DIRECTIONALITY CAVEAT. BrainNet Viewer draws edges from a matrix;
%   its display of DIRECTION (arrowheads) is limited and version-dependent. The
%   .edge file we write is the full asymmetric A-matrix, so the information is
%   present, but whether arrowheads render depends on your BrainNet options
%   (Option -> Edge -> Directed, in versions that support it). For an
%   unambiguous directed figure, annotate arrow direction in the caption or add
%   arrowheads in a vector editor. This matches the limitation in the source
%   method (Xia et al. render connections on a surface; direction is conveyed by
%   the underlying model, not the renderer).
%
%   -------------------------------------------------------------------------
%   LICENCE. For the brainstem (cholthal) set the coordinates are Bianciardi-
%   derived (non-commercial, no redistribution). The .node file therefore
%   contains protected coordinates and is written to paper/brainnet/, which is
%   gitignored. Do not commit or redistribute it.

if nargin < 1; error('usage: make_brainnet(node_sets_cholthal())'); end
if nargin < 2; opts = struct; end
if ~isfield(opts,'covariate'); opts.covariate = 'mean'; end   % 'mean' or 'SCHZ'
if ~isfield(opts,'thresh');    opts.thresh    = 0.95;  end     % Pp cutoff for edges
if ~isfield(opts,'render');    opts.render    = true;  end
if ~isfield(opts,'bnv');       opts.bnv = '/path/to/Downloads/BrainNetViewer_20191031'; end
if isstruct(setname); cfg = setname; else; cfg = node_sets(setname); end

OUT = '/path/to/datasets/spdcm/paper/brainnet';
if ~exist(OUT,'dir'); mkdir(OUT); end

% ---- labels and per-node MNI centroid --------------------------------------
n = size(cfg.nodes,1);
if isfield(cfg,'labels'); lab = cfg.labels(:)';
else; lab = regexprep(cfg.nodes(:,1)','^node\d+_',''); end
lab = regexprep(lab, '\s+', '_');            % BrainNet splits on whitespace
coord = zeros(n,3);
for k = 1:n
    c = cfg.nodes{k,2};                       % may be 1 or 2 (bilateral) rows
    coord(k,:) = mean(c,1);                   % centroid; bilateral -> midline
end
% territory -> colour index (for the .node colour column)
if isfield(cfg,'groups'); terr = cfg.groups(:)'; else; terr = repmat({'x'},1,n); end
[~,~,colidx] = unique(terr);

% ---- load the PEB result ---------------------------------------------------
pf = fullfile('/path/to/datasets/spdcm', ['PEB_' cfg.name '.mat']);
assert(exist(pf,'file')==2, 'run peb_group first (need %s)', pf);
S = load(pf,'BMA','Xn'); BMA = S.BMA;
Xn = BMA.Xnames; if isempty(Xn); Xn = S.Xn; end
Np = numel(BMA.Pnames); Nx = numel(BMA.Ep)/Np;
Ep = reshape(full(BMA.Ep),Np,Nx); Pp = reshape(full(BMA.Pp),Np,Nx);
xi = find(strcmpi(Xn, opts.covariate), 1);
assert(~isempty(xi), 'covariate "%s" not found (have: %s)', opts.covariate, strjoin(Xn,', '));

A  = reshape(Ep(:,xi), n, n);
Pm = reshape(Pp(:,xi), n, n);
A(Pm <= opts.thresh) = 0;          % keep only credible edges
A(1:n+1:end) = 0;                  % drop self-connections (shown as node size)

% node sphere size = strength of self-inhibition, a within-node property
selfP = diag(reshape(Pp(:,xi),n,n));         %#ok<NASGU>
sz = 1 + abs(diag(reshape(Ep(:,1),n,n)));    % from the group-mean diagonal

% ---- write .node -----------------------------------------------------------
base = sprintf('%s_%s', cfg.name, opts.covariate);
nodefile = fullfile(OUT, [base '.node']);
fid = fopen(nodefile,'w');
for k = 1:n
    fprintf(fid, '%.1f %.1f %.1f %d %.3f %s\n', ...
        coord(k,1), coord(k,2), coord(k,3), colidx(k), sz(k), lab{k});
end
fclose(fid);

% ---- write .edge -----------------------------------------------------------
edgefile = fullfile(OUT, [base '.edge']);
writematrix(A, edgefile, 'FileType','text', 'Delimiter','\t');
% writematrix appends .txt sometimes; ensure .edge name
if exist([edgefile '.txt'],'file'); movefile([edgefile '.txt'], edgefile); end

fprintf('\nBrainNet files written:\n  %s\n  %s\n', nodefile, edgefile);
fprintf('nodes: %d   credible edges (Pp>%.2f): %d   covariate: %s\n', ...
    n, opts.thresh, nnz(A), opts.covariate);

% ---- render ----------------------------------------------------------------
if opts.render
    if ~exist(opts.bnv,'dir')
        fprintf(['\nBrainNet Viewer not found at %s.\n' ...
                 'Set opts.bnv to your unzipped BrainNetViewer folder, or render\n' ...
                 'manually (see the printed commands below).\n'], opts.bnv);
    else
        addpath(opts.bnv);
        surf = fullfile(opts.bnv, 'Data', 'SurfTemplate', 'BrainMesh_ICBM152.nv');
        if ~exist(surf,'file')
            surf = fullfile(opts.bnv, 'Data', 'SurfTemplate', 'BrainMesh_ICBM152_smoothed.nv');
        end
        outpng = fullfile('/path/to/datasets/spdcm/paper/figures', ...
                          sprintf('fig_brainnet_%s.png', base));
        if ~exist(fileparts(outpng),'dir'); mkdir(fileparts(outpng)); end
        try
            BrainNet_MapCfg(surf, nodefile, edgefile, outpng);
            fprintf('rendered -> %s\n', outpng);
        catch ME
            fprintf('BrainNet_MapCfg failed (%s). Render manually:\n', ME.message);
            print_manual(opts.bnv, surf, nodefile, edgefile);
        end
    end
end

fprintf('\nTo render/adjust interactively in BrainNet Viewer:\n');
print_manual(opts.bnv, '<surface .nv>', nodefile, edgefile);
end

% ------------------------------------------------------------------------
function print_manual(bnv, surf, nodefile, edgefile)
fprintf('  addpath(''%s'')\n', bnv);
fprintf('  BrainNet          %% opens the GUI; then:\n');
fprintf('    File -> Load File: Surface = %s\n', surf);
fprintf('    Node = %s\n', nodefile);
fprintf('    Edge = %s\n', edgefile);
fprintf('    (Option -> Edge -> Directed, if your version supports arrowheads)\n');
fprintf('  Then File -> Save Image -> fig_brainnet.png, and place it in paper/figures/.\n');
end
