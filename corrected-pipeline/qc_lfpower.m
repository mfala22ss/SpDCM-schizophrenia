function T = qc_lfpower(setname, opts)
% qc_lfpower  Low-frequency power fraction per node - the SPECTRAL QUALITY GATE.
%
%   T = qc_lfpower('hipins')
%   T = qc_lfpower(node_sets_cholthal())
%   T = qc_lfpower(cfg, struct('plot',false))
%   T = qc_lfpower(cfg, struct('cutoff',0.08))
%
%   Answers the question check_adjust CANNOT: is what remains in this VOI
%   plausibly neural, or is it pulsation?
%
%   THE TWO CHECKS ARE ORTHOGONAL. Do not confuse them:
%     check_adjust  -> did the 14 confound regressors come OUT of the VOI?
%                      (motion params, aCompCor, WhiteMatter, FramewiseDisplacement)
%     qc_lfpower    -> is the signal that REMAINS shaped like neural activity?
%   A VOI can be perfectly confound-free and still be pulsation, because
%   cardiac pulsation is NOT among those 14 regressors. At TR=2s the Nyquist
%   limit is 0.25 Hz, so a ~1 Hz heartbeat ALIASES to ~0.2 Hz and lands inside
%   the passband. No amount of regressing the 14 confounds can remove it.
%
%   METHOD. Neural BOLD fluctuation is dominated by low frequencies; CSF and
%   arterial pulsation are not. For each node/subject we take the extracted VOI
%   first-eigenvariate, compute its periodogram, and report
%
%       lf_frac = power(f_lo .. cutoff) / power(f_lo .. Nyquist)
%
%   f_lo  = 1/128 Hz  - the GLM high-pass (extract_dcm.m hpf=128); nothing below
%                       it survives, so including it would only add zeros.
%   cutoff= 0.1 Hz    - conventional neural band edge.
%   Nyquist = 1/(2*TR) = 0.25 Hz at TR=2.
%
%   This band is not invented here: spm-docs-main/docs/manual/dcm_rs/dcm_rs.md
%   :131-132 states "The frequencies usually considered for fMRI range from
%   1/128 Hz to 0.1 Hz in 32 evenly spaced frequency bins" - i.e. exactly the
%   band spectral DCM fits. A node whose power sits ABOVE 0.1 Hz is a node whose
%   variance spDCM is largely ignoring, or worse, modelling as neural.
%
%   BENCHMARKS carried from the project record (NOT measured by this function -
%   provenance is the earlier brainstem analysis, and they are quoted here so a
%   new number has something to sit against):
%       pons  0.24   <- FAILED. behaved like CSF, not tissue.
%       CSF   0.27
%       DLPFC 0.49   <- what cortical grey matter looks like here.
%   Treat these as indicative. The within-run comparison below is the stronger
%   evidence: if LDTg/PPT sit far below Hippocampus/MDthal in the SAME subjects
%   and the SAME run, that is a controlled contrast.
%
%   NO TOOLBOXES. Periodogram is computed by hand (fft), so this does not need
%   the Signal Processing or Statistics toolbox.
%
%   WHAT THIS MEASURE CAN AND CANNOT SUPPORT. Each claim tagged.
%
%     [ESTABLISHED] Neural BOLD fluctuation at rest is dominated by frequencies
%       below ~0.1 Hz. This is why spDCM fits 1/128-0.1 Hz (dcm_rs.md:131-132)
%       and why the band is the conventional one.
%     [ESTABLISHED] At TR=2s the Nyquist limit is 0.25 Hz, so a ~1 Hz cardiac
%       cycle is undersampled and aliases into the measured band. Sampling
%       theory, not an assumption about this dataset.
%
%     [ANALYSIS] A LOW lf_frac means this node's variance sits mostly ABOVE the
%       band spDCM models. That is a reason to distrust a DCM built on it. It
%       does NOT identify the cause.
%     [ANALYSIS] A HIGH lf_frac is consistent with neural signal but does not
%       establish it. Slow drift and respiration (~0.3 Hz, aliasing to ~0.2 Hz
%       at TR=2s) are also structured and can sit in-band.
%
%     [SPECULATIVE] That a low lf_frac in LDTg/PPT specifically reflects
%       basilar-artery pulsation. Plausible given the anatomy and the earlier
%       pons/CSF benchmarks, but this function cannot distinguish pulsation
%       from plain low SNR - a 3 mm sphere at ~3 mm voxel size has few voxels
%       and poor signal, which ALSO flattens a spectrum.
%
%   THE ADVERSARY'S BEST ATTACK on any conclusion drawn from this: "your
%   brainstem nodes are tiny and noisy, so of course their spectra are flat;
%   you have measured ROI size, not physiology." That attack is not answerable
%   from this table alone. Answering it needs EITHER a size-matched control ROI
%   in a structure known to be neural, OR RETROICOR (TAPAS PhysIO; 262/272
%   subjects have cardiac+resp recordings) to test whether lf_frac IMPROVES
%   when pulsation is modelled. If it improves, pulsation was there. If it does
%   not, the flat spectrum was SNR and the node is still unusable - just for a
%   different reason.

if nargin < 1; error('usage: qc_lfpower(''hipins'') or qc_lfpower(node_sets_cholthal())'); end
if nargin < 2; opts = struct; end
if ~isfield(opts,'plot');   opts.plot   = true; end
if ~isfield(opts,'cutoff'); opts.cutoff = 0.1;  end
if isstruct(setname); cfg = setname; else; cfg = node_sets(setname); end

TR    = cfg.TR;
fNyq  = 1/(2*TR);
f_lo  = 1/128;                 % extract_dcm.m: hpf = 128
nodes = cfg.nodes(:,1);        % internal keys - used for FILENAMES only
nN    = numel(nodes);

% Presentation labels. Never put the internal keys ('node1_LDTg') on a figure or
% in a table: they encode array position, not anatomy, and they are not what a
% reader or reviewer can interpret. cfg.labels/labels_full are set by the node_sets
% file; fall back to a stripped key if a set has not defined them yet.
if isfield(cfg,'labels') && numel(cfg.labels)==nN
    lab = cfg.labels(:)';
else
    lab = regexprep(nodes(:)', '^node\d+_', '');
end
if isfield(cfg,'labels_full') && numel(cfg.labels_full)==nN
    labf = cfg.labels_full(:)';
else
    labf = lab;
end
if isfield(cfg,'display_name'); dispname = cfg.display_name; else; dispname = cfg.name; end
if isfield(cfg,'groups') && numel(cfg.groups)==nN; grp = cfg.groups(:)'; else; grp = repmat({''},1,nN); end

assert(opts.cutoff < fNyq, ...
    'cutoff %.3f Hz is above Nyquist %.3f Hz for TR=%.1f', opts.cutoff, fNyq, TR);

d = dir(fullfile(cfg.subjroot,'sub-*'));
subs = {}; F = [];
for i = 1:numel(d)
    sub  = erase(d(i).name,'sub-');
    gdir = fullfile(cfg.subjroot, d(i).name, 'glm');
    row  = nan(1,nN); ok = true;
    for k = 1:nN
        f = fullfile(gdir, ['VOI_' nodes{k} '_1.mat']);
        if ~exist(f,'file'); ok = false; break; end
        S = load(f,'Y');
        row(k) = lf_fraction(S.Y, TR, f_lo, opts.cutoff, fNyq);
    end
    if ok; subs{end+1,1} = sub; F(end+1,:) = row; end %#ok<AGROW>
end
nS = numel(subs);
assert(nS > 0, 'no VOIs found under %s - run extract_dcm first', cfg.subjroot);

T = array2table(F, 'VariableNames', matlab.lang.makeValidName(lab));
T = addvars(T, subs, 'Before', 1, 'NewVariableNames', 'subject');
T.Properties.VariableDescriptions = [{'subject'}, labf];
T.Properties.Description = dispname;

%% Report -----------------------------------------------------------------
fprintf('\n=== SPECTRAL QUALITY: low-frequency power fraction ===\n');
fprintf('Circuit : %s\n', dispname);
fprintf('Sample  : N = %d   TR = %.1f s   3T\n', nS, TR);
fprintf('Measure : power(%.4f-%.2f Hz) / power(%.4f-%.2f Hz), per node per subject\n', ...
        f_lo, opts.cutoff, f_lo, fNyq);
fprintf('          Band = the range spectral DCM fits (dcm_rs.md:131-132).\n\n');
fprintf('%-42s %-10s %6s %8s %8s %8s %8s   %s\n', ...
        'Region', 'Territory', 'radius', 'median', 'mean', 'p25', 'p75', 'Interpretation');
for k = 1:nN
    v = F(:,k); v = v(isfinite(v));
    q = quantile_(v, [0.25 0.5 0.75]);
    fprintf('%-42s %-10s %5.0fmm %8.3f %8.3f %8.3f %8.3f   %s\n', ...
            labf{k}, grp{k}, cfg.nodes{k,3}, q(2), mean(v), q(1), q(3), read_verdict(q(2)));
end

fprintf('\nBenchmarks from the project record (not measured here):\n');
fprintf('   pons 0.24 (FAILED)   CSF 0.27   DLPFC 0.49 (cortical grey)\n');
fprintf('\nThe controlled contrast is WITHIN this table: nodes are compared in\n');
fprintf('the same subjects, same run, same preprocessing. A node far below the\n');
fprintf('others here is the finding - not its distance from 0.49.\n');

% Rank, because the ordering is what matters
med = arrayfun(@(k) median(F(isfinite(F(:,k)),k)), 1:nN);
[~,ord] = sort(med,'descend');
fprintf('\nRanking (highest low-frequency fraction first): ');
for k = 1:nN; fprintf('%s %.2f | ', lab{ord(k)}, med(ord(k))); end
fprintf('\n   Range: %s %.2f to %s %.2f (%.2f-fold)\n', ...
        lab{ord(1)}, med(ord(1)), lab{ord(end)}, med(ord(end)), ...
        med(ord(1))/max(med(ord(end)),eps));

% SIZE-MATCHED CONTRAST. This is the part that carries inferential weight, so it
% is computed rather than left to the reader.
if isfield(cfg,'groups')
    r  = cell2mat(cfg.nodes(:,3))';
    bs = strcmp(grp,'brainstem'); th = strcmp(grp,'thalamic');
    if any(bs) && any(th) && isequal(unique(r(bs)), unique(r(th)))
        fprintf(['\nSIZE-MATCHED CONTRAST [ANALYSIS]. Brainstem and thalamic nodes ' ...
                 'share an identical\n%.0f mm sphere radius, so any difference between ' ...
                 'them cannot be attributed to ROI extent:\n'], unique(r(bs)));
        fprintf('   brainstem (%s): median %.3f\n', strjoin(lab(bs),', '), mean(med(bs)));
        fprintf('   thalamic  (%s): median %.3f\n', strjoin(lab(th),', '), mean(med(th)));
        fprintf('   difference: %+.3f (%.0f%%)\n', mean(med(bs))-mean(med(th)), ...
                100*(mean(med(bs))-mean(med(th)))/mean(med(th)));
        fprintf(['   This is the control for the "tiny ROI, poor SNR" explanation.\n' ...
                 '   A difference here tracks anatomical territory, not sphere size.\n']);
    end
end
fprintf('\n');

fprintf(['HOW TO READ THIS [ANALYSIS]:\n' ...
         '  A LOW value means the node''s variance sits mostly ABOVE the band\n' ...
         '  spDCM models (1/128-0.1 Hz). That is grounds to distrust a DCM\n' ...
         '  built on it. It does NOT identify the cause.\n' ...
         '  A HIGH value is consistent with neural signal but does not\n' ...
         '  establish it - drift and aliased respiration also sit in-band.\n' ...
         '[SPECULATIVE] that a low value here is basilar pulsation: a tiny ROI\n' ...
         '  with poor SNR flattens a spectrum identically. This table cannot\n' ...
         '  separate the two. RETROICOR can - if lf_frac improves when\n' ...
         '  pulsation is modelled, it was pulsation.\n' ...
         'Variance explained is silent on all of this. This project already\n' ...
         'produced a converged 88%%-VE model on a node scoring 0.24.\n\n']);

%% Figures ----------------------------------------------------------------
if opts.plot
    plot_lf(F, lab, grp, cfg, opts.cutoff, dispname);
    plot_spectra(cfg, nodes, lab, TR, f_lo, fNyq, opts.cutoff, dispname);
end
end

% ------------------------------------------------------------------------
function frac = lf_fraction(y, TR, f_lo, cutoff, fNyq)
% Periodogram by hand - no Signal Processing Toolbox.
y = y(:); y = y - mean(y);
n = numel(y);
P = abs(fft(y)).^2 / n;
f = (0:n-1)' / (n*TR);
h = 1:floor(n/2)+1;            % positive frequencies only
f = f(h); P = P(h);
lo  = f >= f_lo & f <= cutoff;
all = f >= f_lo & f <= fNyq;
if ~any(all) || sum(P(all)) == 0; frac = NaN; return; end
frac = sum(P(lo)) / sum(P(all));
end

function q = quantile_(v, p)
% Linear-interpolated quantiles. Avoids the Statistics Toolbox.
v = sort(v(:)); n = numel(v);
if n == 0; q = nan(size(p)); return; end
pos = p(:)*(n-1) + 1;
lo = floor(pos); hi = ceil(pos); w = pos - lo;
q = v(lo).*(1-w) + v(hi).*w;
end

function s = read_verdict(m)
% Deliberately coarse. These cut-points are OUR convention, anchored on the
% project's own pons 0.24 / CSF 0.27 / DLPFC 0.49, not on a published standard.
if     m >= 0.40; s = 'neural-like';
elseif m >= 0.30; s = 'marginal';
else;             s = 'CSF/pulsation-like  <-- DO NOT INTERPRET DCM ON THIS NODE';
end
end

function plot_lf(F, lab, grp, cfg, cutoff, dispname)
% Per-subject points + median, coloured by anatomical territory. No boxplot
% (Statistics Toolbox dependency).
figure('Name','Spectral quality by region','Color','w','Position',[80 80 720 440]);
hold on; nN = numel(lab);
% Colour by territory, so the size-matched brainstem/thalamic contrast is visible
% without the reader having to cross-reference a table.
cmap = containers.Map( ...
    {'brainstem','thalamic','limbic','cortical','midbrain',''}, ...
    {[0.75 0.25 0.25],[0.25 0.35 0.7],[0.3 0.55 0.3],[0.55 0.40 0.70],[0.85 0.55 0.20],[0.5 0.5 0.5]});
for k = 1:nN
    v = F(:,k); v = v(isfinite(v));
    if isKey(cmap, grp{k}); c = cmap(grp{k}); else; c = [0.5 0.5 0.5]; end
    % deterministic jitter - no rand(), so the figure is reproducible
    j = linspace(-0.18, 0.18, numel(v))';
    plot(k + j, v, '.', 'MarkerSize', 7, 'Color', min(c+0.35,1));
    m = median(v);
    plot([k-0.3 k+0.3], [m m], '-', 'LineWidth', 3.5, 'Color', c);
    text(k, m, sprintf('  %.2f',m), 'FontWeight','bold', 'VerticalAlignment','bottom');
end
yline(0.49,'--','cortical grey matter (DLPFC), 0.49','Color',[0 0.5 0],'LabelHorizontalAlignment','left');
yline(0.27,'--','cerebrospinal fluid, 0.27','Color',[0.8 0.4 0],'LabelHorizontalAlignment','left');
% Radii in the tick labels: the reader can then see the size-matched contrast.
r  = cell2mat(cfg.nodes(:,3))';
tl = arrayfun(@(k) sprintf('%s\n(%s, %.0fmm)', lab{k}, grp{k}, r(k)), 1:nN, 'uni', 0);
set(gca,'XTick',1:nN,'XTickLabel',tl,'TickLabelInterpreter','none','FontSize',9);
xlim([0.4 nN+0.6]);
ylabel(sprintf('Low-frequency power fraction (<%.2f Hz)', cutoff));
title({dispname, sprintf(['Spectral quality by region (N=%d). Dashed lines: reference ' ...
       'tissue values.'], size(F,1)), ...
       'Brainstem and thalamic nodes share an identical radius: a size-matched contrast.'}, ...
       'Interpreter','none','FontSize',10);
grid on; box on; hold off;
end

function plot_spectra(cfg, nodes, lab, TR, f_lo, fNyq, cutoff, dispname)
% Median spectrum per node. This is the figure that shows WHY a node fails:
% pulsation puts a shoulder near the aliased cardiac frequency (~0.2 Hz at
% TR=2s), whereas neural fluctuation falls off as a power law.
d = dir(fullfile(cfg.subjroot,'sub-*'));
nN = numel(nodes); Pall = cell(1,nN); fref = [];
for i = 1:numel(d)
    gdir = fullfile(cfg.subjroot, d(i).name, 'glm');
    for k = 1:nN
        f = fullfile(gdir, ['VOI_' nodes{k} '_1.mat']);
        if ~exist(f,'file'); continue; end
        S = load(f,'Y'); y = S.Y(:); y = y - mean(y); n = numel(y);
        P = abs(fft(y)).^2 / n; fr = (0:n-1)'/(n*TR);
        h = 1:floor(n/2)+1; P = P(h); fr = fr(h);
        P = P / sum(P);                      % normalise: shape, not amplitude
        if isempty(fref); fref = fr; end
        if numel(P) == numel(fref); Pall{k} = [Pall{k}, P]; end
    end
end
figure('Name','Median power spectra by region','Color','w','Position',[80 80 720 460]);
hold on;
co = lines(nN);
for k = 1:nN
    if isempty(Pall{k}); continue; end
    plot(fref, median(Pall{k},2), '-', 'LineWidth', 1.8, 'Color', co(k,:), ...
         'DisplayName', lab{k});
end
xline(cutoff,'k--','HandleVisibility','off');
xline(f_lo,'k:','HandleVisibility','off');
set(gca,'XScale','log','YScale','log');
xlim([f_lo fNyq]);
xlabel('Frequency (Hz)'); ylabel('Normalised power');
title({dispname, ...
       sprintf(['Median power spectra (N=%d). Dashed: %.2f Hz, the upper edge of the ' ...
                'band spectral DCM fits.'], size(Pall{1},2), cutoff), ...
       ['At TR = 2 s the Nyquist limit is ' sprintf('%.2f',fNyq) ...
        ' Hz; a ~1 Hz cardiac cycle aliases to ~0.2 Hz.']}, ...
       'Interpreter','none','FontSize',10);
legend('Location','southwest','Interpreter','none'); grid on; box on; hold off;
end
