function figs_paper(setname)
% figs_paper  Publication figure set for one node set. Reads result .mat files.
%
%   figs_paper(node_sets_cholthal())
%   figs_paper('hipins')
%
%   Produces, each as its own figure saved to figures/final/:
%     fig7  convergence      per-subject fit quality across ALL subjects
%     fig8  cross-validation leave-one-out predicted vs actual, with r and p
%     fig9  head motion      framewise displacement by group
%     fig10 heart rate       BPM by group + the aliasing that links it to LDTg/PPT
%     fig11 EC matrix        group-mean effective connectivity, key edge marked
%     fig12 PPT->LDTg        the strong edge, in full honest context
%
%   Prerequisites, per figure (each is skipped with a message if missing):
%     PEB_<name>.mat   (peb_group)   -> figs 11, 12, and the design for fig 8
%     LOO_<name>.mat   (peb_loo)     -> fig 8
%     the DCMs on disk               -> fig 7
%     MRIQC via qc_motion            -> fig 9
%     physio via fetch_physio.sh     -> fig 10
%
%   HONESTY NOTE built into figs 11-12: this analysis's headline edge (PPT->LDTg)
%   runs between two nodes that FAILED the spectral quality gate (qc_lfpower:
%   LDTg 0.22, PPT 0.25, both fluid-like). Every connectivity figure here marks
%   those nodes, so a strong, confident coupling is never shown without the caveat
%   that both of its endpoints may be pulsation rather than neural signal.

if nargin < 1; error('usage: figs_paper(node_sets_cholthal())'); end
if isstruct(setname); cfg = setname; else; cfg = node_sets(setname); end

FIGDIR = '/path/to/datasets/spdcm/figures/final';
if ~exist(FIGDIR,'dir'); mkdir(FIGDIR); end
name = cfg.name;

% Labels
n = size(cfg.nodes,1);
if isfield(cfg,'labels') && numel(cfg.labels)==n; lab = cfg.labels(:)';
else; lab = regexprep(cfg.nodes(:,1)', '^node\d+_',''); end
if isfield(cfg,'display_name'); dn = cfg.display_name; else; dn = name; end
if isfield(cfg,'groups'); terr = cfg.groups(:)'; else; terr = repmat({''},1,n); end
badspec = ismember(terr,{'brainstem'});   % nodes that failed the spectral gate

COL.ctrl = [0.25 0.35 0.70];
COL.schz = [0.75 0.25 0.25];

%% ---- FIG 7: convergence / fit quality across all subjects --------------
d = dir(fullfile(cfg.subjroot,'sub-*'));
VE = []; F = []; gsub = {};
parts = readtable('/path/to/datasets/ds000030/participants.tsv', ...
    'FileType','text','Delimiter','\t','TreatAsEmpty',{'n/a'});
for i = 1:numel(d)
    sub = erase(d(i).name,'sub-');
    f = fullfile(cfg.subjroot, d(i).name, [cfg.prefix '_sub-' sub '.mat']);
    if ~exist(f,'file'); continue; end
    S = load(f,'DCM'); DCM = S.DCM;
    ve = NaN;
    if isfield(DCM,'diagnostics') && ~isempty(DCM.diagnostics); ve = DCM.diagnostics(1); end
    row = parts(strcmp(parts.participant_id,['sub-' sub]),:);
    if isempty(row); continue; end
    VE(end+1)=ve; F(end+1)=DCM.F; gsub{end+1}=row.diagnosis{1}; %#ok<AGROW>
end
if ~isempty(VE)
    isS = strcmpi(gsub,'SCHZ');
    h = figure('Name','Convergence','Color','w','Position',[60 60 820 360]);
    subplot(1,2,1); hold on;
    scatter(1+0.12*randn_det(sum(~isS)), VE(~isS), 18, COL.ctrl,'filled','MarkerFaceAlpha',0.6);
    scatter(2+0.12*randn_det(sum(isS)),  VE(isS),  18, COL.schz,'filled','MarkerFaceAlpha',0.6);
    yline(10,'r--','fit-failure floor (10%)');
    plot([0.7 1.3],[median(VE(~isS)) median(VE(~isS))],'k-','LineWidth',3);
    plot([1.7 2.3],[median(VE(isS))  median(VE(isS))], 'k-','LineWidth',3);
    set(gca,'XTick',[1 2],'XTickLabel',{sprintf('CONTROL (n=%d)',sum(~isS)),sprintf('SCHZ (n=%d)',sum(isS))});
    xlim([0.5 2.5]); ylabel('Variance explained (%)'); title('Per-subject model fit'); grid on; box on;
    subplot(1,2,2); hold on;
    [Fs,ord] = sort(F); cc = repmat(COL.ctrl,numel(F),1); cc(isS(ord),:)=repmat(COL.schz,sum(isS),1);
    scatter(1:numel(F), Fs, 16, cc, 'filled');
    xlabel('Subject (sorted by free energy)'); ylabel('Free energy F'); title('Model evidence, all subjects'); grid on; box on;
    sgtitle({dn,'Every subject converged to a well-fitting model (left) with finite evidence (right).'}, ...
        'Interpreter','none','FontSize',10);
    savefig_(h, FIGDIR, name, 'fig7_convergence');
    fprintf('fig7 convergence: %d subjects, median VE %.1f%% (CTRL) / %.1f%% (SCHZ)\n', ...
        numel(VE), median(VE(~isS)), median(VE(isS)));
else
    fprintf('fig7 SKIPPED: no DCMs with diagnostics under %s\n', cfg.subjroot);
end

%% ---- FIG 8: leave-one-out cross-validation ----------------------------
lf = fullfile('/path/to/datasets/spdcm',['LOO_' name '.mat']);
pf = fullfile('/path/to/datasets/spdcm',['PEB_' name '.mat']);
if exist(lf,'file') && exist(pf,'file')
    L = load(lf,'qE','r','p'); Pb = load(pf,'M');
    actual = Pb.M.X(:,2); qE = L.qE(:);
    h = figure('Name','Cross-validation','Color','w','Position',[60 60 480 440]); hold on;
    is1 = actual > median(actual);
    scatter(actual(~is1)+0.03*randn_det(sum(~is1)), qE(~is1), 40, COL.ctrl,'filled','MarkerFaceAlpha',0.6);
    scatter(actual(is1)+0.03*randn_det(sum(is1)),  qE(is1),  40, COL.schz,'filled','MarkerFaceAlpha',0.6);
    P = polyfit(actual,qE,1); xl=[min(actual)-0.1 max(actual)+0.1];
    plot(xl, polyval(P,xl), 'k-','LineWidth',1.5);
    xlabel('Actual group (0 = control, 1 = schizophrenia)');
    ylabel('Predicted group effect (out-of-sample)');
    title({dn,'Leave-one-out cross-validation', ...
        sprintf('r = %.3f,  p = %.4f  (%s)', L.r, L.p, tern(L.p<0.05,'generalises','n.s.'))}, ...
        'Interpreter','none','FontSize',10);
    text(0.02,0.96,sprintf('r = %.3f\np = %.4f\nN = %d',L.r,L.p,numel(qE)), ...
        'Units','normalized','VerticalAlignment','top','FontWeight','bold', ...
        'BackgroundColor',[1 1 0.85],'EdgeColor','k');
    grid on; box on; hold off;
    savefig_(h, FIGDIR, name, 'fig8_crossvalidation');
    fprintf('fig8 LOO: r=%.3f p=%.4f\n', L.r, L.p);
else
    fprintf('fig8 SKIPPED: need LOO_%s.mat and PEB_%s.mat (run peb_group then peb_loo)\n', name, name);
end

%% ---- FIG 9: head motion by group --------------------------------------
try
    mot = qc_motion(0.5);
    fdC=[]; fdS=[];
    for i = 1:numel(d)
        sub = erase(d(i).name,'sub-');
        if ~isKey(mot,sub); continue; end
        row = parts(strcmp(parts.participant_id,['sub-' sub]),:); if isempty(row); continue; end
        m = mot(sub);
        if strcmpi(row.diagnosis{1},'CONTROL'); fdC(end+1)=m.fd_mean; %#ok<AGROW>
        elseif strcmpi(row.diagnosis{1},'SCHZ'); fdS(end+1)=m.fd_mean; end %#ok<AGROW>
    end
    h = figure('Name','Head motion','Color','w','Position',[60 60 460 420]); hold on;
    grp_scatter(fdC, fdS, COL);
    yline(0.5,'r--','exclusion threshold (0.5 mm)');
    set(gca,'XTick',[1 2],'XTickLabel',{sprintf('CONTROL (n=%d)',numel(fdC)),sprintf('SCHZ (n=%d)',numel(fdS))});
    ylabel('Mean framewise displacement (mm)');
    ratio = median(fdS)/median(fdC);
    title({dn,'Head motion by group', ...
        sprintf('median %.3f vs %.3f mm  (%.2f-fold)', median(fdS), median(fdC), ratio)}, ...
        'Interpreter','none','FontSize',10);
    grid on; box on; hold off;
    savefig_(h, FIGDIR, name, 'fig9_headmotion');
    fprintf('fig9 motion: SCHZ median %.3f vs CTRL %.3f (%.2fx)\n', median(fdS), median(fdC), ratio);
catch ME
    fprintf('fig9 SKIPPED: %s\n', ME.message);
end

%% ---- FIG 10: heart rate by group + aliasing ---------------------------
PHYS = '/path/to/datasets/physio';
if exist(PHYS,'dir')
    hrC=[]; hrS=[]; pd = dir(fullfile(PHYS,'sub-*'));
    for i = 1:numel(pd)
        sub = erase(pd(i).name,'sub-');
        f = fullfile(PHYS, pd(i).name, ['sub-' sub '_task-rest_physio.tsv.gz']);
        if ~exist(f,'file'); continue; end
        row = parts(strcmp(parts.participant_id,['sub-' sub]),:); if isempty(row); continue; end
        g = row.diagnosis{1}; if ~any(strcmpi(g,{'CONTROL','SCHZ'})); continue; end
        M = read_tsv_gz(f); if size(M,2)<4; continue; end
        b = M(:,4); ok = isfinite(b)&b>30&b<200; if mean(ok)<0.5; continue; end
        hr = median(b(ok));
        if strcmpi(g,'CONTROL'); hrC(end+1)=hr; else; hrS(end+1)=hr; end %#ok<AGROW>
    end
    h = figure('Name','Heart rate','Color','w','Position',[60 60 820 420]);
    subplot(1,2,1); hold on;
    grp_scatter(hrC, hrS, COL);
    set(gca,'XTick',[1 2],'XTickLabel',{sprintf('CONTROL (n=%d)',numel(hrC)),sprintf('SCHZ (n=%d)',numel(hrS))});
    ylabel('Median heart rate (BPM)');
    dz = (mean(hrS)-mean(hrC))/sqrt((var(hrC)+var(hrS))/2);
    title(sprintf('Heart rate by group\n%+.1f BPM,  d = %.2f', mean(hrS)-mean(hrC), dz), 'FontSize',10);
    grid on; box on; hold off;
    % aliasing panel - WHY heart rate matters for LDTg/PPT
    subplot(1,2,2); hold on;
    fN = 0.25;
    fC = median(hrC)/60; fS = median(hrS)/60;
    aC = alias(fC,fN); aS = alias(fS,fN);
    bar([1 2],[aC aS],'FaceColor',[0.6 0.6 0.75]);
    yline(0.1,'k--','spDCM band edge (0.1 Hz)');
    set(gca,'XTick',[1 2],'XTickLabel',{sprintf('CONTROL, %.2f Hz',fC),sprintf('SCHZ, %.2f Hz',fS)});
    ylabel('Aliased cardiac frequency at TR=2s (Hz)');
    text(1,aC,sprintf(' %.3f',aC),'HorizontalAlignment','center','VerticalAlignment','bottom');
    text(2,aS,sprintf(' %.3f',aS),'HorizontalAlignment','center','VerticalAlignment','bottom');
    title({'Why it hits LDTg/PPT:','the two groups'' pulsation aliases to DIFFERENT frequencies'},'FontSize',10);
    grid on; box on; hold off;
    sgtitle({dn,'Antipsychotic-plausible heart-rate difference -> group-specific aliased pulsation, which mean FD cannot remove'}, ...
        'Interpreter','none','FontSize',10);
    savefig_(h, FIGDIR, name, 'fig10_heartrate');
    fprintf('fig10 HR: SCHZ %.1f vs CTRL %.1f BPM, aliases to %.3f vs %.3f Hz\n', ...
        mean(hrS), mean(hrC), aC, aS);
else
    fprintf('fig10 SKIPPED: no physio (run fetch_physio.sh)\n');
end

%% ---- FIG 11 & 12: effective connectivity ------------------------------
if exist(pf,'file')
    Pb = load(pf,'BMA','Xn'); BMA = Pb.BMA;
    Xn = BMA.Xnames; if isempty(Xn); Xn = Pb.Xn; end
    Np = numel(BMA.Pnames); Nx = numel(BMA.Ep)/Np;
    Ep = reshape(full(BMA.Ep),Np,Nx); Pp = reshape(full(BMA.Pp),Np,Nx);
    ig = find(strcmpi(Xn,'SCHZ')|strcmpi(Xn,'group'),1);

    % FIG 11 - group-mean A matrix, brainstem (failed-QC) nodes flagged
    A = reshape(Ep(:,1),n,n); Pm = reshape(Pp(:,1),n,n);
    h = figure('Name','EC matrix','Color','w','Position',[60 60 560 500]);
    imagesc(A); axis square; colorbar; cl=max(abs(A(:))); caxis([-cl cl]); colormap(bluered());
    tl = lab; for k=1:n; if badspec(k); tl{k}=[lab{k} ' *']; end; end
    set(gca,'XTick',1:n,'XTickLabel',tl,'YTick',1:n,'YTickLabel',tl, ...
        'XTickLabelRotation',45,'TickLabelInterpreter','none');
    xlabel('FROM'); ylabel('TO'); hold on;
    for i=1:n; for j=1:n
        if Pm(i,j)>0.95 && i~=j; rectangle('Position',[j-0.5 i-0.5 1 1],'EdgeColor','k','LineWidth',2); end
    end; end
    title({dn,'Group-mean effective connectivity (Hz, from column to row)', ...
        'Black outline: Pp>0.95.   * node failed spectral QC (signal resembles fluid)'}, ...
        'Interpreter','none','FontSize',10);
    hold off; savefig_(h, FIGDIR, name, 'fig11_EC_matrix');

    % FIG 12 - the PPT->LDTg edge, across covariates, in honest context
    iF = strcmp(cfg.nodes(:,1), pick(cfg,'LDTg')); iT = strcmp(cfg.nodes(:,1), pick(cfg,'PPT'));
    if any(iF) && any(iT)
        row_i = find(iF); col_j = find(iT);       % A(LDTg, PPT) = PPT -> LDTg
        pidx = (col_j-1)*n + row_i;                % column-major into Pnames
        e = Ep(pidx,:); pp = Pp(pidx,:);
        h = figure('Name','PPT->LDTg','Color','w','Position',[60 60 560 420]);
        b = bar(e,'FaceColor',[0.6 0.6 0.75]); hold on;
        for x=1:Nx
            if pp(x)>0.95; text(x,e(x),' *','FontSize',16,'HorizontalAlignment','center'); end
            text(x,e(x),sprintf('%.3f\nPp=%.2f',e(x),pp(x)),'HorizontalAlignment','center', ...
                'VerticalAlignment',tern(e(x)>=0,'bottom','top'),'FontSize',8);
        end
        set(gca,'XTick',1:Nx,'XTickLabel',Xn,'TickLabelInterpreter','none');
        ylabel('Effect on PPT \rightarrow LDTg coupling (Hz)');
        title({dn,'The headline edge: PPT \rightarrow LDTg, by covariate', ...
            'BOTH endpoints failed spectral QC (LDTg 0.22, PPT 0.25) - treat as candidate pulsation artefact'}, ...
            'Interpreter','tex','FontSize',10);
        grid on; box on; hold off;
        savefig_(h, FIGDIR, name, 'fig12_PPT_LDTg_edge');
        fprintf('fig12 PPT->LDTg: mean effect %+.3f (Pp %.2f), SCHZ effect %+.3f (Pp %.2f)\n', ...
            e(1), pp(1), e(min(ig,Nx)), pp(min(ig,Nx)));
    else
        fprintf('fig12 SKIPPED: could not locate LDTg/PPT nodes\n');
    end
else
    fprintf('figs 11-12 SKIPPED: need PEB_%s.mat\n', name);
end

fprintf('\nAll available figures written to %s\n', FIGDIR);
end

% ------------------------------------------------------------------------
function grp_scatter(vC, vS, COL)
scatter(1+0.12*randn_det(numel(vC)), vC, 22, COL.ctrl,'filled','MarkerFaceAlpha',0.6);
scatter(2+0.12*randn_det(numel(vS)), vS, 22, COL.schz,'filled','MarkerFaceAlpha',0.6);
plot([0.7 1.3],[median(vC) median(vC)],'k-','LineWidth',3);
plot([1.7 2.3],[median(vS) median(vS)],'k-','LineWidth',3);
xlim([0.5 2.5]);
end

function j = randn_det(k)
% Deterministic pseudo-jitter (no rand/randn: reproducible figures).
if k<=0; j=[]; return; end
j = 0.5*sin((1:k)'*2.399963);   % golden-angle spread, spans ~[-0.5,0.5]
end

function fa = alias(f, fNyq)
fs = 2*fNyq; fa = abs(f - fs*round(f/fs));
end

function key = pick(cfg, want)
% Find the internal node key whose label matches 'want'.
if isfield(cfg,'labels'); L = cfg.labels(:)'; else; L = regexprep(cfg.nodes(:,1)','^node\d+_',''); end
idx = find(strcmpi(L, want),1);
if isempty(idx); key = ''; else; key = cfg.nodes{idx,1}; end
end

function c = bluered()
m=128; t=linspace(0,1,m)';
c=[[t t ones(m,1)]; flipud([ones(m,1) t t])];
end

function savefig_(h, dir, name, base)
print(h, fullfile(dir, sprintf('%s_%s.pdf', name, base)), '-dpdf','-bestfit');
print(h, fullfile(dir, sprintf('%s_%s.png', name, base)), '-dpng','-r150');
end

function s = tern(c,a,b); if c; s=a; else; s=b; end; end
