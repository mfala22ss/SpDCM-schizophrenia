function figs_peb(setname, opts)
% figs_peb  Turn PEB_<set>.mat numbers into figures that explain a run.
%
%   figs_peb('hipins')
%   figs_peb(node_sets_cholthal())
%   figs_peb(cfg, struct('save',true))      % -> figures/<set>_*.png
%
%   Reads PEB_<set>.mat (written by peb_group). Read-only, seconds.
%
%   Produces four figures, each answering ONE question:
%     1. connectivity  - what is the group-average architecture, and what does
%                        the group effect do to it?
%     2. dominance     - which covariate actually drives connectivity here?
%                        (this is the figure that explains the cholthal run)
%     3. per-edge      - on each connection, how big is the group effect NEXT TO
%                        the motion effect? same-edge comparison, same units.
%     4. model space   - how concentrated is the posterior over models?
%
%   ------------------------------------------------------------------
%   UNITS - why the diagonal is excluded from figures 2 and 3
%   ------------------------------------------------------------------
%   Off-diagonal A(i,j) is extrinsic coupling in Hz, FROM j TO i.
%   Diagonal A(i,i) is a UNITLESS log self-inhibition; the actual self-
%   connection is -exp(A)/2 Hz, defaulting to -0.5 Hz at A=0.
%   (spm-docs-main/docs/wikibooks/DCM_units.md:84-97; spm_fx_fmri.m:103-106)
%
%   [ANALYSIS] Ranking a log-scaling parameter against an Hz rate constant is
%   a category error - they are not the same quantity and their magnitudes are
%   not comparable. Figures 2 and 3 therefore use OFF-DIAGONAL entries only.
%   Figure 1 shows the diagonal but labels it separately and decodes it to Hz.
%
%   ------------------------------------------------------------------
%   WHAT THESE FIGURES DO NOT SHOW
%   ------------------------------------------------------------------
%   [ANALYSIS] Nothing here speaks to signal QUALITY. A node made of pulsation
%   produces a clean, confident, beautiful heatmap. Read these next to
%   qc_lfpower - that is the only thing in this pipeline asking whether the
%   variance being modelled is plausibly neural.
%
%   Pp is IN-SAMPLE throughout. peb_loo is the out-of-sample test.

if nargin < 1; error('usage: figs_peb(''hipins'')'); end
if nargin < 2; opts = struct; end
if ~isfield(opts,'save');   opts.save   = false; end
if ~isfield(opts,'thresh'); opts.thresh = 0.95;  end
if isstruct(setname); cfg = setname; else; cfg = node_sets(setname); end

f = fullfile('/path/to/datasets/spdcm', ['PEB_' cfg.name '.mat']);
assert(exist(f,'file')==2, 'no PEB at %s - run peb_group first', f);
S   = load(f,'BMA','Xn');
BMA = S.BMA;
Xn  = BMA.Xnames; if isempty(Xn); Xn = S.Xn; end

nodes = cfg.nodes(:,1);
n     = numel(nodes);
% Presentation labels, not internal keys. 'node3_MDthal' encodes array position,
% not anatomy - it does not belong on a figure a reviewer will read.
if isfield(cfg,'labels') && numel(cfg.labels)==n
    lab = cfg.labels(:);
else
    lab = regexprep(nodes, '^node\d+_', '');
end
if isfield(cfg,'display_name'); dispname = cfg.display_name; else; dispname = cfg.name; end
Np    = numel(BMA.Pnames);
Nx    = numel(BMA.Ep) / Np;
assert(Np == n*n, 'expected %d A-parameters for %d nodes, got %d', n*n, n, Np);

Ep = reshape(full(BMA.Ep), Np, Nx);            % full(): PEB stores these sparse
Pp = reshape(full(BMA.Pp), Np, Nx);
offd = ~eye(n); offd = offd(:);                % column-major, matches Pnames

figdir = '/path/to/datasets/spdcm/figures';
if opts.save && ~exist(figdir,'dir'); mkdir(figdir); end

%% 1. Connectivity heatmaps ----------------------------------------------
h1 = figure('Name',[cfg.name ': connectivity'],'Color','w','Position',[80 80 340*min(Nx,3) 340]);
show = min(Nx,3);                               % mean, group, and one more
for x = 1:show
    A  = reshape(Ep(:,x), n, n);
    Pm = reshape(Pp(:,x), n, n);
    subplot(1,show,x);
    imagesc(A); axis square; colorbar;
    cl = max(abs(A(:))); if cl==0; cl=1; end; caxis([-cl cl]);
    colormap(bluered());
    set(gca,'XTick',1:n,'XTickLabel',lab,'YTick',1:n,'YTickLabel',lab, ...
        'XTickLabelRotation',45,'TickLabelInterpreter','none');
    xlabel('FROM'); ylabel('TO');
    title(sprintf('%s\n(box = Pp>%.2f)', Xn{x}, opts.thresh));
    hold on;
    for i = 1:n
        for j = 1:n
            if Pm(i,j) > opts.thresh
                rectangle('Position',[j-0.5 i-0.5 1 1],'EdgeColor','k','LineWidth',1.6);
            end
            if i==j   % mark the diagonal: different units
                plot(j,i,'kx','MarkerSize',7,'LineWidth',1.2);
            end
        end
    end
    hold off;
end
sgtitle({dispname, ...
    ['Endogenous connectivity (A matrix). Off-diagonal: coupling in Hz, from column to row. ' ...
     'Black outline: posterior probability > ' sprintf('%.2f',opts.thresh) '.'], ...
    'Crossed cells: self-connections (unitless log self-inhibition, not Hz).'}, ...
    'Interpreter','none','FontSize',10);
sv(h1, opts, figdir, cfg, 'connectivity');

%% 2. Which covariate dominates? -----------------------------------------
% Off-diagonal only, and only what survived the Pp threshold. This is the
% figure that explains the cholthal run: if a nuisance covariate out-muscles the
% group effect, the group effect is not the story.
h2 = figure('Name',[cfg.name ': dominance'],'Color','w');
mx = zeros(1,Nx); nsig = zeros(1,Nx);
for x = 1:Nx
    e = abs(Ep(:,x)); p = Pp(:,x);
    keep = offd & p > opts.thresh;
    if any(keep); mx(x) = max(e(keep)); end
    nsig(x) = sum(keep);
end
b = bar(mx, 'FaceColor', [0.6 0.6 0.75]); hold on;
[~,gi] = max(strcmpi(Xn,'SCHZ') | strcmpi(Xn,'group'));
if any(strcmpi(Xn,'SCHZ')); gi = find(strcmpi(Xn,'SCHZ'),1); end
if ~isempty(gi) && gi>0 && gi<=Nx
    b.CData = repmat([0.6 0.6 0.75], Nx, 1); b.FaceColor = 'flat';
    b.CData(gi,:) = [0.2 0.4 0.8];
end
for x = 1:Nx
    text(x, mx(x), sprintf(' %.2f\n (%d edges)', mx(x), nsig(x)), ...
         'HorizontalAlignment','center','VerticalAlignment','bottom');
end
set(gca,'XTick',1:Nx,'XTickLabel',Xn,'TickLabelInterpreter','none');
ylabel(sprintf('Largest |Ep| (Hz) at Pp > %.2f', opts.thresh));
title({dispname, ...
    'Magnitude of each between-subject effect on extrinsic connectivity', ...
    'Nuisance covariates exceeding the group effect indicate the group effect is not the dominant source of variance.'}, ...
    'Interpreter','none','FontSize',10);
ylim([0 max(mx)*1.25 + eps]); grid on; box on; hold off;
sv(h2, opts, figdir, cfg, 'dominance');

%% 3. Same-edge comparison: group vs motion ------------------------------
ig = find(strcmpi(Xn,'SCHZ') | strcmpi(Xn,'group'), 1);
im = find(strcmpi(Xn,'meanFD'), 1);
if ~isempty(ig) && ~isempty(im)
    keep = find(offd & (Pp(:,ig) > opts.thresh | Pp(:,im) > opts.thresh));
    if ~isempty(keep)
        g = Ep(keep,ig); m = Ep(keep,im);
        [~,o] = sort(abs(m),'descend'); keep = keep(o); g = g(o); m = m(o);
        h3 = figure('Name',[cfg.name ': group vs motion'],'Color','w', ...
                    'Position',[80 80 760 420]);
        bar([g m]); colormap default;
        legend({Xn{ig}, Xn{im}},'Location','best','Interpreter','none');
        set(gca,'XTick',1:numel(keep), ...
            'XTickLabel',pretty_names(BMA.Pnames(keep), lab, n), ...
            'XTickLabelRotation',60,'TickLabelInterpreter','none');
        ylabel('Ep (Hz)');
        title({dispname, ...
            'Diagnosis and head-motion effects on the same connections, in the same units', ...
            'Ordered by |motion effect|. Opposing bars indicate the two covariates act in opposite directions on that connection.'}, ...
            'Interpreter','none','FontSize',10);
        grid on; box on;
        sv(h3, opts, figdir, cfg, 'group_vs_motion');

        fprintf('\n=== same-edge: %s vs %s (off-diagonal, Pp>%.2f on either) ===\n', ...
                Xn{ig}, Xn{im}, opts.thresh);
        fprintf('%-22s %10s %10s %8s  %s\n','edge',Xn{ig},Xn{im},'ratio','note');
        pn = pretty_names(BMA.Pnames(keep), lab, n);
        for k = 1:numel(keep)
            r = abs(m(k))/max(abs(g(k)),eps);
            note = '';
            if sign(g(k))~=sign(m(k)) && g(k)~=0 && m(k)~=0; note = 'OPPOSITE SIGN'; end
            fprintf('%-22s %+10.4f %+10.4f %8.1fx  %s\n', pn{k}, g(k), m(k), r, note);
        end
        fprintf('\n[ANALYSIS] Ratios above ~1 mean motion moves that connection more\n');
        fprintf('than diagnosis does. peb_group DOES adjust for meanFD, so these are\n');
        fprintf('partial effects - but a large ratio means the adjustment is carrying\n');
        fprintf('the analysis, and Parkes et al. 2018 (doi:10.1016/j.neuroimage.2017.12.073)\n');
        fprintf('found regressing motion summaries does not remove motion artefact.\n\n');
    end
end

%% 4. Model space --------------------------------------------------------
if isfield(BMA,'P') && ~isempty(BMA.P)
    P = full(BMA.P); P = P(:);
    h4 = figure('Name',[cfg.name ': model space'],'Color','w');
    [Ps,~] = sort(P,'descend');
    bar(Ps(1:min(40,numel(Ps))), 'FaceColor',[0.6 0.6 0.75]);
    xlabel('Model (rank-ordered)'); ylabel('Posterior probability p(m|Y)');
    title({dispname, ...
        sprintf('Posterior over the reduced-model space: %d models, maximum p(m|Y) = %.3f', ...
                numel(P), max(P)), ...
        'A posterior close to uniform indicates the automatic search has not identified a preferred model.'}, ...
        'Interpreter','none','FontSize',10);
    yline(1/numel(P),'r--',sprintf('uniform = %.4f',1/numel(P)));
    grid on; box on;
    sv(h4, opts, figdir, cfg, 'model_space');
    fprintf('[ANALYSIS] model space: %d models, best p(m|Y)=%.3f (uniform=%.4f).\n', ...
            numel(P), max(P), 1/numel(P));
    if max(P) < 0.20
        fprintf('  Best model barely beats uniform -> this posterior is FLAT and the\n');
        fprintf('  greedy search is not answering a question. Use a named model space\n');
        fprintf('  (see bmc_hypotheses.m; tutorials/dcm/dcm_fmri_second_level.md:61-66).\n\n');
    end
end

if opts.save; fprintf('figures saved -> %s\n\n', figdir); end
end

% ------------------------------------------------------------------------
function pn = pretty_names(pnames, lab, n)
% 'A(2,1)' -> 'PPT->LDTg'  (A(i,j) is FROM j TO i)
pn = cell(numel(pnames),1);
for k = 1:numel(pnames)
    d = regexp(pnames{k}, '\((\d+),(\d+)\)', 'tokens', 'once');
    if numel(d)==2
        i = str2double(d{1}); j = str2double(d{2});
        if i<=n && j<=n; pn{k} = sprintf('%s->%s', lab{j}, lab{i});
        else; pn{k} = pnames{k}; end
    else
        pn{k} = pnames{k};
    end
end
end

function c = bluered()
% Diverging map centred on zero. Built by hand - no colormap toolbox needed.
m = 128; t = linspace(0,1,m)';
c = [ [t, t, ones(m,1)]; flipud([ones(m,1), t, t]) ];
end

function sv(h, opts, figdir, cfg, name)
if opts.save
    print(h, fullfile(figdir, sprintf('%s_%s.png', cfg.name, name)), '-dpng','-r150');
end
end
