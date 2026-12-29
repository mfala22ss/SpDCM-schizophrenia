function compare_physio(opts)
% compare_physio  Matched before/after RETROICOR comparison of spectral quality.
%
%   compare_physio
%
%   Fixes two problems with the inline comparison in run_retroicor.m:
%     1. It compared 124 uncorrected vs 96 corrected subjects - DIFFERENT samples.
%        A spectral-quality change could then be a sample difference, not an effect
%        of RETROICOR. This restricts BOTH sides to the subjects that have a
%        corrected DCM, so the only thing that differs is the correction.
%     2. It indexed the qc_lfpower table by internal node keys (node1_LDTg), which
%        no longer name the columns after the anatomical relabelling. Uses the
%        display labels.
%
%   Reads the VOIs already on disk under subjects_cholthal/ (uncorrected) and
%   subjects_cholthal_physio/ (RETROICOR). No re-extraction.
%
%   [ANALYSIS] The interpretive weight is on the CONTRAST between territories, not
%   the absolute change. If RETROICOR removed cardiac pulsation, the low-frequency
%   fraction should rise MORE for nodes that carried pulsation (brainstem) than for
%   tissue-like nodes. A uniform rise across all nodes would instead suggest
%   RETROICOR simply removed broadband variance, which is not the same claim.

if nargin < 1; opts = struct; end
if ~isfield(opts,'plot'); opts.plot = true; end

cfg0 = node_sets_cholthal();                       % uncorrected: subjects_cholthal/
cfg1 = node_sets_cholthal();                        % corrected:   subjects_cholthal_physio/
cfg1.name = [cfg1.name '_physio'];
cfg1.subjroot = [cfg1.subjroot '_physio'];
cfg1.prefix   = [cfg1.prefix '_physio'];

lab = cfg0.labels(:)';
grp = cfg0.groups(:)';
nN  = numel(lab);

% Only subjects that have BOTH an uncorrected and a corrected VOI set.
have0 = list_done(cfg0.subjroot);
have1 = list_done(cfg1.subjroot);
common = intersect(have0, have1);
fprintf('\nmatched sample: %d subjects with both uncorrected and RETROICOR VOIs\n', numel(common));
fprintf('(uncorrected on disk: %d; corrected: %d)\n', numel(have0), numel(have1));
assert(numel(common) >= 8, 'too few matched subjects (%d)', numel(common));

F0 = lf_table(cfg0, common, lab);
F1 = lf_table(cfg1, common, lab);

fprintf('\n=== BEFORE vs AFTER RETROICOR (same %d subjects) ===\n', numel(common));
fprintf('%-42s %-10s %8s %8s %9s   %s\n', ...
        'Region','Territory','before','after','change','reading');
chg = zeros(1,nN); b = zeros(1,nN); a = zeros(1,nN);
for k = 1:nN
    b(k) = median(F0(:,k),'omitnan');
    a(k) = median(F1(:,k),'omitnan');
    chg(k) = a(k) - b(k);
    if     chg(k) >  0.03; r = 'rises';
    elseif chg(k) < -0.03; r = 'falls';
    else;                  r = 'unchanged';
    end
    fprintf('%-42s %-10s %8.3f %8.3f %+9.3f   %s\n', ...
            cfg0.labels_full{k}, grp{k}, b(k), a(k), chg(k), r);
end

% The territory contrast - the actual inference.
bs = strcmp(grp,'brainstem');
th = strcmp(grp,'thalamic');
fprintf('\n[ANALYSIS] Territory contrast (this is the inference):\n');
fprintf('   brainstem nodes (%s): mean change %+.3f\n', strjoin(lab(bs),', '), mean(chg(bs)));
fprintf('   thalamic  nodes (%s): mean change %+.3f\n', strjoin(lab(th),', '), mean(chg(th)));
d = mean(chg(bs)) - mean(chg(th));
fprintf('   brainstem-minus-thalamic differential: %+.3f\n', d);
if d > 0.02
    fprintf(['   -> RETROICOR raised the brainstem nodes MORE than the thalamic\n' ...
             '      nodes. Consistent with cardiac pulsation having been present in\n' ...
             '      the brainstem specifically, and partly removed.\n']);
else
    fprintf(['   -> No brainstem-specific rise. RETROICOR did not selectively help\n' ...
             '      the brainstem nodes; the low scores are less likely to be cardiac.\n']);
end

% Did it rescue them? Separate question from "was it pulsation".
fprintf('\n[ANALYSIS] Are the brainstem nodes now usable?\n');
for k = find(bs)
    status = 'STILL below tissue range - NOT usable';
    if a(k) >= 0.40; status = 'now tissue-like - usable'; end
    fprintf('   %-6s after = %.3f (CSF ~0.27, cortex ~0.49)  ->  %s\n', lab{k}, a(k), status);
end
fprintf(['\n[ANALYSIS] "Was it pulsation" and "is the node now usable" are DIFFERENT\n' ...
         'questions. A brainstem-specific rise answers the first YES; whether the\n' ...
         'after-value clears the tissue range answers the second.\n\n']);

% PERSIST the before/after result so collect_results / the paper can read it.
RES = '/path/to/datasets/spdcm/results';
if ~exist(RES,'dir'); mkdir(RES); end
Tba = table(lab(:), grp(:), b(:), a(:), chg(:), ...
    'VariableNames', {'region','territory','before','after','change'});
summary = sprintf(['matched N=%d | brainstem mean change %+.3f, thalamic %+.3f, ' ...
    'differential %+.3f'], numel(common), mean(chg(bs)), mean(chg(th)), d);
save(fullfile(RES,'retroicor.mat'), 'Tba', 'summary', 'common');
writetable(Tba, fullfile(RES,'retroicor_before_after.csv'));
fprintf('saved -> results/retroicor.mat and results/retroicor_before_after.csv\n');

if opts.plot
    figure('Name','RETROICOR before/after','Color','w','Position',[80 80 720 440]);
    hold on;
    for k = 1:nN
        col = [0.5 0.5 0.5];
        if bs(k); col = [0.75 0.25 0.25]; elseif th(k); col = [0.25 0.35 0.7];
        else;     col = [0.3 0.55 0.3]; end
        plot([1 2], [b(k) a(k)], '-o', 'Color', col, 'LineWidth', 2, ...
             'MarkerFaceColor', col, 'DisplayName', lab{k});
        text(2.02, a(k), lab{k}, 'Color', col, 'FontWeight','bold');
    end
    yline(0.27,'--','CSF','Color',[0.8 0.4 0]);
    yline(0.49,'--','cortical grey','Color',[0 0.5 0]);
    set(gca,'XTick',[1 2],'XTickLabel',{'uncorrected','RETROICOR'});
    xlim([0.8 2.4]); ylabel('Low-frequency power fraction (<0.1 Hz)');
    title({'Effect of RETROICOR on spectral quality, by region', ...
           sprintf('Matched sample, N = %d. Brainstem (red) vs thalamic (blue).', numel(common))}, ...
           'Interpreter','none','FontSize',10);
    grid on; box on; hold off;
    if isfield(opts,'save') && opts.save
        print(gcf, '/path/to/datasets/spdcm/figures/final/fig6_retroicor_beforeafter.pdf','-dpdf','-bestfit');
    end
end
end

% ------------------------------------------------------------------------
function s = list_done(subjroot)
d = dir(fullfile(subjroot,'sub-*'));
s = {};
for i = 1:numel(d)
    if exist(fullfile(subjroot, d(i).name, 'glm', 'VOI_node1_LDTg_1.mat'),'file')
        s{end+1} = erase(d(i).name,'sub-'); %#ok<AGROW>
    end
end
s = s(:);
end

function F = lf_table(cfg, subs, lab)
% Low-frequency fraction for a fixed subject list. Same periodogram as qc_lfpower.
TR = cfg.TR; fNyq = 1/(2*TR); f_lo = 1/128; cutoff = 0.1;
nodes = cfg.nodes(:,1); nN = numel(nodes);
F = nan(numel(subs), nN);
for i = 1:numel(subs)
    gdir = fullfile(cfg.subjroot, ['sub-' subs{i}], 'glm');
    for k = 1:nN
        f = fullfile(gdir, ['VOI_' nodes{k} '_1.mat']);
        if ~exist(f,'file'); continue; end
        S = load(f,'Y'); y = S.Y(:); y = y - mean(y); n = numel(y);
        P = abs(fft(y)).^2 / n; fr = (0:n-1)'/(n*TR);
        h = 1:floor(n/2)+1; P = P(h); fr = fr(h);
        lo = fr >= f_lo & fr <= cutoff; all = fr >= f_lo & fr <= fNyq;
        if any(all) && sum(P(all)) > 0; F(i,k) = sum(P(lo))/sum(P(all)); end
    end
end
end
