function fig_ec_network(mode, thr, layout)
% fig_ec_network  Sagittal anatomical rendering of the cholthal EC network.
%
%   fig_ec_network                 % 'split' (recommended): afferent | efferent panels
%   fig_ec_network('single')       % all credible edges on one sagittal view
%   fig_ec_network('split', 0.99)  % stricter posterior threshold
%
%   Reads the group-mean effective connectivity from PEB_cholthal.mat and draws
%   it on a sagittal (posterior-anterior x inferior-superior) layout using the
%   nodes' true MNI y,z coordinates - so the brainstem-to-thalamus axis is real.
%
%   Encoding (state the legend in the CAPTION, per the brief):
%     - node colour  = territory (brainstem / thalamic / limbic)
%     - arrow colour = sign of coupling: red excitatory (Ep>0), blue inhibitory (Ep<0)
%     - arrow width  = |Ep| in Hz (thicker = stronger)
%     - arrow points from source to target; labels offset with leader lines.
%
%   'split' draws two panels: connections INTO the cholinergic tegmentum
%   (LDTg, PPT) and connections OUT of it - the afferent-inhibitory /
%   efferent-excitatory asymmetry that is the finding. Saves PDF+PNG to
%   figures/final as cholthal_ec_network_<mode>.

if nargin < 1 || isempty(mode); mode = 'split'; end
if nargin < 2 || isempty(thr); thr = 0.95; end
if nargin < 3 || isempty(layout); layout = 'spread'; end   % 'spread' (readable) | 'anatomical'
ROOT = '/path/to/datasets/spdcm';
FIGDIR = fullfile(ROOT, 'figures', 'final');
if ~exist(FIGDIR, 'dir'); mkdir(FIGDIR); end

cfg = node_sets_cholthal();
lab = cfg.labels; grp = cfg.groups; n = numel(lab);
if strcmpi(layout, 'anatomical')
    POS = zeros(n, 2);                     % true sagittal (y,z) - nodes cluster
    for k = 1:n; c = cfg.nodes{k, 2}; POS(k, :) = [mean(c(:, 2)), mean(c(:, 3))]; end
    showbrain = true;
else
    POS = spread_layout(grp);              % tiered schematic - nodes forced apart
    showbrain = false;
end

S = load(fullfile(ROOT, 'PEB_cholthal.mat'), 'BMA');
Np = numel(S.BMA.Pnames); Nx = round(numel(S.BMA.Ep) / Np);
A  = reshape(full(S.BMA.Ep(1:Np)), n, n);      % group mean, A(i,j)=from j to i
Pp = reshape(full(S.BMA.Pp(1:Np)), n, n);

% credible directed edges: struct list (from j -> to i)
E = [];
for i = 1:n
    for j = 1:n
        if i ~= j && Pp(i, j) > thr
            E(end+1).to = i; E(end).from = j; E(end).w = A(i, j); %#ok<AGROW>
        end
    end
end
wmax = max(abs([E.w]));
teg = find(ismember(grp, 'brainstem'));         % cholinergic tegmentum nodes

col.brainstem = [0.80 0.30 0.25];
col.thalamic  = [0.25 0.45 0.75];
col.limbic    = [0.35 0.60 0.35];

if strcmpi(mode, 'single')
    h = figure('Color', 'w', 'Position', [80 80 620 760]);
    draw_panel(gca, POS, lab, grp, col, E, wmax, teg, showbrain, 'All credible directed connections');
else
    aff = E(arrayfun(@(e) ismember(e.to, teg) && ~ismember(e.from, teg), E));
    eff = E(arrayfun(@(e) ismember(e.from, teg) && ~ismember(e.to, teg), E));
    h = figure('Color', 'w', 'Position', [60 60 1160 760]);
    subplot(1, 2, 1); draw_panel(gca, POS, lab, grp, col, aff, wmax, teg, showbrain, ...
        sprintf('Inputs to tegmentum (%d edges)', numel(aff)));
    subplot(1, 2, 2); draw_panel(gca, POS, lab, grp, col, eff, wmax, teg, showbrain, ...
        sprintf('Outputs from tegmentum (%d edges)', numel(eff)));
    sgtitle('Cholinergic tegmentum: afferent (inhibitory) vs efferent (excitatory) traffic', ...
        'FontSize', 12, 'FontWeight', 'bold');
end

base = ['cholthal_ec_network_' lower(mode)];
print(h, fullfile(FIGDIR, [base '.pdf']), '-dpdf', '-bestfit');
print(h, fullfile(FIGDIR, [base '.png']), '-dpng', '-r150');
fprintf('%d credible edges (Pp>%.2f). Saved %s.pdf/.png in %s\n', numel(E), thr, base, FIGDIR);
end

% ------------------------------------------------------------------------
function draw_panel(ax, POS, lab, grp, col, E, wmax, teg, showbrain, ttl)
axes(ax); hold on; axis equal;
if showbrain; draw_brain_silhouette(); end
cen = mean(POS, 1);

% edges first (under nodes)
for e = E
    p0 = POS(e.from, :); p1 = POS(e.to, :);
    c  = tern(e.w >= 0, [0.75 0.15 0.15], [0.15 0.30 0.75]);   % red exc / blue inh
    lw = 1 + 5 * abs(e.w) / wmax;
    curv = 0.18 * (1 - 2 * (e.from > e.to));                    % reciprocal pairs bow apart
    draw_arrow(p0, p1, curv, c, lw);
end

% nodes
for k = 1:size(POS, 1)
    c = col.(grp{k});
    plot(POS(k, 1), POS(k, 2), 'o', 'MarkerSize', 16, ...
        'MarkerFaceColor', c, 'MarkerEdgeColor', 'k', 'LineWidth', 1.2);
    % label offset radially outward from the cluster centre, with a leader line
    d = POS(k, :) - cen; if norm(d) < 1; d = [1 0]; end
    off = POS(k, :) + 16 * d / norm(d);
    plot([POS(k, 1) off(1)], [POS(k, 2) off(2)], '-', 'Color', [0.5 0.5 0.5], 'LineWidth', 0.5);
    ha = tern(off(1) >= POS(k, 1), 'left', 'right');
    text(off(1), off(2), lab{k}, 'FontWeight', 'bold', 'FontSize', 10, ...
        'HorizontalAlignment', ha, 'Interpreter', 'none');
end

% zoom to the node region (+margin) so the spheres and labels are readable
mrg = 34;
xlim([min(POS(:, 1)) - mrg, max(POS(:, 1)) + mrg]);
ylim([min(POS(:, 2)) - mrg, max(POS(:, 2)) + mrg]);
xl = xlim; yl = ylim;
text(xl(1) + 3, yl(2) - 4, ttl, 'FontSize', 10, 'FontWeight', 'bold');
if showbrain
    xlabel('posterior  \leftarrow  y (mm)  \rightarrow  anterior');
    ylabel('inferior  \leftarrow  z (mm)  \rightarrow  superior');
else
    ylabel('brainstem  \rightarrow  thalamic  \rightarrow  limbic   (schematic, not to scale)');
end
set(ax, 'XTick', [], 'YTick', []); box on; hold off;
end

function draw_arrow(p0, p1, curv, c, lw)
% quadratic Bezier from p0 to p1, bowed by curv; arrowhead at p1.
mid = (p0 + p1) / 2; v = p1 - p0; nrm = [-v(2) v(1)];
if norm(nrm) > 0; nrm = nrm / norm(nrm); end
ctrl = mid + curv * norm(v) * nrm;
t = linspace(0, 1, 40)';
B = (1 - t).^2 * p0 + 2 * (1 - t) .* t * ctrl + t.^2 * p1;
plot(B(:, 1), B(:, 2), '-', 'Color', c, 'LineWidth', lw);
% arrowhead: direction near the end of the curve
d = B(end, :) - B(end - 2, :); d = d / max(norm(d), eps);
perp = [-d(2) d(1)]; s = 2.6;
tip = p1; a = tip - s * d + 0.6 * s * perp; b = tip - s * d - 0.6 * s * perp;
patch([tip(1) a(1) b(1)], [tip(2) a(2) b(2)], c, 'EdgeColor', c);
end

function draw_brain_silhouette()
% faint stylised mid-sagittal brain outline (context only, not data).
y = [70 60 40 10 -20 -45 -70 -90 -100 -102 -95 -80 -62 -45 -30 -20 -14 2 22 42 56 66 70];
z = [30 55 70 78 75 68 50 30 10 -5 -20 -30 -36 -40 -44 -47 -44 -36 -30 -24 -14 2 30];
patch(y, z, [0.5 0.5 0.5], 'FaceAlpha', 0.05, 'EdgeColor', [0.7 0.7 0.7], 'LineWidth', 0.5);
end

function P = spread_layout(grp)
% Tiered schematic layout: territories stacked vertically (brainstem bottom ->
% thalamic top, limbic to the side), members spread horizontally. Deliberately
% NOT anatomical - chosen so all nodes and edges are legible for a small,
% densely-coupled network whose true positions overlap.
lvl = struct('brainstem', 0, 'thalamic', 44, 'limbic', 22);   % vertical tier
xof = struct('brainstem', 0, 'thalamic', 0, 'limbic', 55);    % horizontal offset
n = numel(grp); P = zeros(n, 2);
terrs = unique(grp, 'stable');
for t = 1:numel(terrs)
    key = terrs{t}; idx = find(strcmp(grp, key)); m = numel(idx);
    xs = linspace(-(m - 1) / 2, (m - 1) / 2, m) * 28;         % spread within tier
    yv = 0; xo = 0;
    if isfield(lvl, key); yv = lvl.(key); end
    if isfield(xof, key); xo = xof.(key); end
    for q = 1:m; P(idx(q), :) = [xs(q) + xo, yv]; end
end
end

function s = tern(c, a, b); if c; s = a; else; s = b; end; end
