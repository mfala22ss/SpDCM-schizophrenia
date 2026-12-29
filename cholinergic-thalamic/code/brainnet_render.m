function brainnet_render(nodefile, edgefile, opts)
% brainnet_render  Glass-brain rendering of directed connections, in plain MATLAB.
%
%   brainnet_render                                   % uses the cholthal_mean files
%   brainnet_render(nodefile, edgefile)
%   brainnet_render(nodefile, edgefile, struct('zoom',false))  % whole brain, not zoomed
%
%   A self-contained replacement for BrainNet Viewer (which is incompatible with
%   MATLAB R2026a). Reads the SAME .node/.edge files and renders four angles:
%   an oblique 3-D view plus sagittal, coronal, and axial. Edges are drawn with
%   plot3 + manual arrowheads (NOT quiver3, which mis-scaled one arrow to ~10x
%   its length). By default it ZOOMS to the node region so the deep, tightly
%   clustered midline nodes (brainstem -> thalamus -> hippocampus) are separable;
%   the glass surface stays for anatomical context.
%
%   HONESTY / CITATION. This is NOT BrainNet Viewer; it is a custom routine
%   reproducing its style. The manuscript must describe it as such rather than
%   citing Xia et al. (2013) as the renderer. The .node/.edge FORMAT is BrainNet's.
%
%   Node colour: 1=brainstem (red), 2=limbic (green), 3=thalamic (blue).
%   Edge = directed A-matrix; A(i,j) drawn as an arrow FROM node j TO node i.
%   Arrow colour: red = positive coupling, blue = negative.

if nargin < 1 || isempty(nodefile)
    nodefile = '/path/to/datasets/spdcm/paper/brainnet/cholthal_mean.node';
end
if nargin < 2 || isempty(edgefile); edgefile = strrep(nodefile,'.node','.edge'); end
if nargin < 3; opts = struct; end
if ~isfield(opts,'surf'); opts.surf = ...
    '/path/to/Downloads/BrainNetViewer_20191031/Data/SurfTemplate/BrainMesh_ICBM152.nv'; end
if ~isfield(opts,'out');  opts.out = ...
    '/path/to/datasets/spdcm/paper/figures/fig10_brainnet.png'; end
if ~isfield(opts,'alpha'); opts.alpha = 0.06; end
if ~isfield(opts,'zoom');  opts.zoom  = true;  end
if ~isfield(opts,'margin'); opts.margin = 35; end   % mm around nodes when zoomed

assert(exist(nodefile,'file')==2, 'no node file: %s (run make_brainnet first)', nodefile);
[V, Fq] = read_nv(opts.surf);
[xyz, col, sz, lab] = read_node(nodefile);
n = size(xyz,1);
A = readmatrix(edgefile, 'FileType','text'); A = A(1:n,1:n);

terrcol = [0.85 0.20 0.20; 0.25 0.60 0.30; 0.20 0.40 0.80];
ncol = terrcol(min(max(col,1),3),:);
rad  = 2.6*sz;                                     % node sphere radius (mm)
amax = max(abs(A(:))) + eps;

% zoom limits around the node cloud
lims = [min(xyz)-opts.margin; max(xyz)+opts.margin];

f = figure('Color','w','Position',[40 40 1150 900]);
views = { [-90 0],'Sagittal (from left)'; [180 0],'Coronal (from front)'; ...
          [0 90],'Axial (from top)';      [-40 20],'Oblique 3-D' };

for p = 1:4
    ax = subplot(2,2,p); hold(ax,'on');
    patch(ax,'Vertices',V,'Faces',Fq,'FaceColor',[0.8 0.8 0.82], ...
        'EdgeColor','none','FaceAlpha',opts.alpha,'FaceLighting','gouraud');
    % directed edges, drawn between sphere surfaces (no overshoot)
    for i = 1:n
        for j = 1:n
            if i==j || A(i,j)==0; continue; end
            draw_arrow3(ax, xyz(j,:), xyz(i,:), rad(j), rad(i), ...
                pick_col(A(i,j)), 1.2 + 3*min(abs(A(i,j))/amax,1));
        end
    end
    % node spheres + labels
    [sx,sy,sz0] = sphere(18);
    for k = 1:n
        r = rad(k);
        surf(ax, sx*r+xyz(k,1), sy*r+xyz(k,2), sz0*r+xyz(k,3), ...
            'FaceColor',ncol(k,:),'EdgeColor','none','FaceLighting','gouraud');
        text(ax, xyz(k,1), xyz(k,2), xyz(k,3)+r+3, lab{k}, 'FontWeight','bold', ...
            'FontSize',9,'HorizontalAlignment','center','Color',[0 0 0]);
    end
    axis(ax,'equal'); axis(ax,'off'); view(ax, views{p,1});
    if opts.zoom
        xlim(ax,lims(:,1)'); ylim(ax,lims(:,2)'); zlim(ax,lims(:,3)');
    end
    camlight(ax,'headlight'); lighting(ax,'gouraud');
    title(ax, views{p,2}, 'FontSize',10);
end
sgtitle('Directed effective connectivity: brainstem cholinergic - thalamic gate circuit', ...
    'FontSize',12,'Interpreter','none');
annotation('textbox',[0.2 0.005 0.6 0.04],'String', ...
    ['red node = brainstem (LDTg, PPT)   green = hippocampus   blue = thalamic (MD, LGN, MGN)' ...
     '     |     red arrow = excitatory,  blue = inhibitory'], ...
    'HorizontalAlignment','center','EdgeColor','none','FontSize',8);

if ~exist(fileparts(opts.out),'dir'); mkdir(fileparts(opts.out)); end
print(f, opts.out, '-dpng','-r200');
fprintf('rendered -> %s\n', opts.out);
fprintf('%d nodes, %d directed edges. %s.\n', n, nnz(A), ...
    ternary(opts.zoom,'zoomed to node region','whole brain'));
end

% ------------------------------------------------------------------------
function draw_arrow3(ax, p0, p1, r0, r1, col, lw)
% Line from the surface of sphere p0 to the surface of sphere p1, plus a
% two-barb arrowhead at the p1 end. plot3 only - no quiver3 scaling.
d = p1 - p0; L = norm(d); if L < (r0+r1); return; end
u = d / L;
a = p0 + r0*u;              % start at source sphere surface
b = p1 - r1*u;             % stop at target sphere surface
plot3(ax,[a(1) b(1)],[a(2) b(2)],[a(3) b(3)],'-','Color',col,'LineWidth',lw);
% barbs
ref = [0 0 1]; if abs(dot(u,ref)) > 0.9; ref = [0 1 0]; end
perp = cross(u,ref); perp = perp/norm(perp);
hl = min(3.5, 0.35*norm(b-a));
base = b - hl*u;
for s = [-1 1]
    q = base + s*0.6*hl*perp;
    plot3(ax,[b(1) q(1)],[b(2) q(2)],[b(3) q(3)],'-','Color',col,'LineWidth',lw);
end
end

function c = pick_col(w)
if w >= 0; c = [0.85 0.25 0.25]; else; c = [0.25 0.35 0.80]; end
end

function [V, F] = read_nv(fname)
fid = fopen(fname,'r');
line = fgetl(fid);
while ischar(line) && (isempty(line) || line(1)=='#'); line = fgetl(fid); end
nv = sscanf(line,'%d');
V = fscanf(fid, '%f', [3, nv])';
nf = fscanf(fid, '%d', 1);
F = fscanf(fid, '%d', [3, nf])';
fclose(fid);
end

function [xyz, col, sz, lab] = read_node(fname)
fid = fopen(fname,'r'); xyz=[]; col=[]; sz=[]; lab={};
while true
    line = fgetl(fid);
    if ~ischar(line); break; end
    if isempty(strtrim(line)) || line(1)=='#'; continue; end
    parts = strsplit(strtrim(line));
    xyz(end+1,:) = [str2double(parts{1}) str2double(parts{2}) str2double(parts{3})]; %#ok<AGROW>
    col(end+1,1) = str2double(parts{4}); %#ok<AGROW>
    sz(end+1,1)  = str2double(parts{5}); %#ok<AGROW>
    if numel(parts) >= 6; lab{end+1,1} = parts{6}; else; lab{end+1,1} = ''; end %#ok<AGROW>
end
fclose(fid);
end

function s = ternary(c,a,b); if c; s=a; else; s=b; end; end
