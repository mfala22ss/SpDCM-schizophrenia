function T = qc_heartrate(opts)
% qc_heartrate  Does heart rate differ between groups? The medication confound test.
%
%   T = qc_heartrate
%   T = qc_heartrate(struct('plot',false))
%
%   PREREQUISITE: bash /path/to/datasets/spdcm/fetch_physio.sh
%
%   ------------------------------------------------------------------
%   WHY THIS MATTERS
%   ------------------------------------------------------------------
%   The brainstem nodes (LDTg 0.222, PPT 0.245) have spectra resembling fluid
%   rather than tissue, while size-matched thalamic nodes (LGN 0.335, MGN 0.330)
%   do not. The leading explanation is cardiac pulsation off the basilar artery.
%
%   [ESTABLISHED] At TR = 2 s the Nyquist limit is 0.25 Hz. A ~1 Hz cardiac cycle
%   is undersampled and aliases into the measured band. Sampling theory.
%
%   [ANALYSIS] The aliased frequency DEPENDS ON THE HEART RATE. Two people with
%   different heart rates alias to different frequencies. So if heart rate differs
%   systematically between groups, the pulsation signal differs between groups -
%   and a classifier can exploit that with no neural effect whatsoever.
%
%   [SPECULATIVE, and the point of this function] That antipsychotic medication
%   produces such a difference in this sample. Antipsychotics affecting heart rate
%   is well documented clinically, but whether ds000030's schizophrenia group
%   actually has a different heart rate is an EMPIRICAL question nobody here has
%   asked. This function asks it.
%
%   THIS IS THE ROUTE mean framewise displacement CANNOT CLOSE. FD measures head
%   movement. Heart rate is not head movement. Our motion covariate is blind to it,
%   so "motion-adjusted" (including the leave-one-out r = 0.211) provides no
%   protection at all against this particular confound.
%
%   ------------------------------------------------------------------
%   HOW TO READ THE OUTCOME
%   ------------------------------------------------------------------
%   groups DIFFER    -> the confound is real and specific. Any brainstem group
%                       effect is then suspect as a medication artefact rather
%                       than pathology, until RETROICOR removes the pulsation and
%                       the effect survives.
%   groups DO NOT    -> this particular route is closed. It does NOT rescue nodes
%                       whose spectra look like fluid; it only removes one
%                       explanation for why they might track diagnosis.
%
%   ------------------------------------------------------------------
%   THE COLUMN
%   ------------------------------------------------------------------
%   ds000030 physio: Columns [respiration, O2_saturation, pulse, cardiac, O2_status],
%   Units [Volts, %O2 saturation, Pulse, BPM, Status], 1000 Hz.
%   Here we want column 4 ("cardiac"), which IS the BPM trace - the opposite of
%   make_physio.m, which needs column 3 ("pulse", the waveform) so RETROICOR can
%   detect individual beats. Same file, different column, for different reasons.
%
%   LIMITS. Median BPM over the run is a crude summary: it ignores variability, and
%   a pulse-oximeter BPM trace can drop out. Values outside 30-200 BPM are treated
%   as artefact and excluded. This is a screening test, not a cardiology result.

if nargin < 1; opts = struct; end
if ~isfield(opts,'plot'); opts.plot = true; end

PHYSIO = '/path/to/datasets/physio';
PARTS  = '/path/to/datasets/ds000030/participants.tsv';
BPM_COL = 4;                 % "cardiac", in BPM. NOT col 3 (the waveform).
BPM_LO = 30; BPM_HI = 200;   % physiological plausibility gate

assert(exist(PHYSIO,'dir')==7, ...
    'no physio at %s - run: bash /path/to/datasets/spdcm/fetch_physio.sh', PHYSIO);

P = readtable(PARTS,'FileType','text','Delimiter','\t','TreatAsEmpty',{'n/a'});
d = dir(fullfile(PHYSIO,'sub-*'));
subs = {}; dx = {}; hr = []; hrsd = []; frac_ok = [];

for i = 1:numel(d)
    sub = erase(d(i).name,'sub-');
    f = fullfile(PHYSIO, d(i).name, ['sub-' sub '_task-rest_physio.tsv.gz']);
    if ~exist(f,'file'); continue; end
    r = P(strcmp(P.participant_id, ['sub-' sub]), :);
    if isempty(r); continue; end
    g = r.diagnosis{1};
    if ~any(strcmpi(g, {'CONTROL','SCHZ'})); continue; end   % 2-group question

    M = read_tsv_gz(f);
    if size(M,2) < BPM_COL; continue; end
    b = M(:,BPM_COL);
    ok = isfinite(b) & b > BPM_LO & b < BPM_HI;
    if mean(ok) < 0.5
        warning('sub-%s: only %.0f%% of BPM samples plausible - excluded', sub, 100*mean(ok));
        continue;
    end
    subs{end+1,1} = sub;   dx{end+1,1} = g;              %#ok<AGROW>
    hr(end+1,1)   = median(b(ok));                        %#ok<AGROW>
    hrsd(end+1,1) = std(b(ok));                           %#ok<AGROW>
    frac_ok(end+1,1) = mean(ok);                          %#ok<AGROW>
end

T = table(subs, dx, hr, hrsd, frac_ok, ...
    'VariableNames', {'subject','diagnosis','bpm_median','bpm_sd','frac_valid'});

isC = strcmpi(dx,'CONTROL'); isS = strcmpi(dx,'SCHZ');
c = hr(isC); s = hr(isS);

fprintf('\n=== HEART RATE BY GROUP - the medication-confound test ===\n');
fprintf('Source : ds000030 physiological recordings, "cardiac" channel (BPM), 1000 Hz\n');
fprintf('Summary: median BPM per subject over the resting run\n\n');
fprintf('%-10s %5s %9s %9s %9s %9s\n','group','n','mean','SD','median','IQR');
fprintf('%-10s %5d %9.1f %9.1f %9.1f %9.1f\n','CONTROL',numel(c),mean(c),std(c),median(c),iqr_(c));
fprintf('%-10s %5d %9.1f %9.1f %9.1f %9.1f\n','SCHZ',   numel(s),mean(s),std(s),median(s),iqr_(s));

if numel(c) > 2 && numel(s) > 2
    % Welch's t (unequal variances) computed by hand - no Statistics Toolbox.
    [tstat, df, p] = welch_t(c, s);
    dz = (mean(s)-mean(c)) / sqrt((var(c)+var(s))/2);   % Cohen's d, pooled
    fprintf('\ndifference (SCHZ - CONTROL): %+.1f BPM\n', mean(s)-mean(c));
    fprintf('Welch t(%.1f) = %.2f, p = %.4f, Cohen''s d = %+.2f\n', df, tstat, p, dz);

    % PERSIST the result. Previously console-only, so it vanished when MATLAB
    % closed. Save both the per-subject table (CSV) and the group statistics.
    RES = '/path/to/datasets/spdcm/results';
    if ~exist(RES,'dir'); mkdir(RES); end
    stats = struct('n_control',numel(c),'n_schz',numel(s), ...
        'mean_control',mean(c),'mean_schz',mean(s), ...
        'median_control',median(c),'median_schz',median(s), ...
        'sd_control',std(c),'sd_schz',std(s), ...
        'diff_bpm',mean(s)-mean(c),'welch_t',tstat,'df',df,'p',p,'cohen_d',dz);
    save(fullfile(RES,'heartrate.mat'),'T','stats');
    writetable(T, fullfile(RES,'heartrate_per_subject.csv'));
    fprintf('saved -> results/heartrate.mat and results/heartrate_per_subject.csv\n');

    fprintf('\n[ANALYSIS] ');
    if p < 0.05
        fprintf(['Heart rate DIFFERS between groups. The pulsation confound is\n' ...
                 'real and specific: different heart rate -> different aliased frequency at\n' ...
                 'TR=2s -> a group difference in brainstem signal with no neural effect\n' ...
                 'required. Mean FD cannot control for this. Any brainstem group effect\n' ...
                 '(including the leave-one-out r = 0.211) must be treated as a candidate\n' ...
                 'medication artefact until RETROICOR removes the pulsation and it survives.\n']);
    else
        fprintf(['No detectable heart-rate difference between groups (p = %.3f). This\n' ...
                 'particular route from medication to a spurious group effect is closed.\n' ...
                 'It does NOT rescue LDTg/PPT: their spectra still resemble fluid, and\n' ...
                 'pulsation can still add noise that differs in AMPLITUDE rather than\n' ...
                 'frequency. Absence of a mean difference is also not absence of an effect -\n' ...
                 'with n=%d/%d this test detects only moderate-to-large differences.\n'], ...
                 p, numel(c), numel(s));
    end
end

fprintf('\nAliased frequency at TR = 2 s (Nyquist %.2f Hz):\n', 1/(2*2));
for grp = {'CONTROL','SCHZ'}
    v = hr(strcmpi(dx,grp{1}));
    f_hz = median(v)/60;
    fprintf('   %-8s median %5.1f BPM = %.2f Hz -> aliases to %.3f Hz\n', ...
            grp{1}, median(v), f_hz, alias_freq(f_hz, 0.5));
end
fprintf(['   [ESTABLISHED] Both fall inside the 1/128-0.1 Hz band spectral DCM fits\n' ...
         '   only if the aliased value is < 0.1 Hz; otherwise they sit above it but\n' ...
         '   still inside the sampled spectrum and still inflate total power.\n\n']);

if opts.plot
    figure('Name','Heart rate by group','Color','w','Position',[80 80 520 420]); hold on;
    for k = 1:2
        if k==1; v = c; nm='CONTROL'; col=[0.25 0.35 0.7];
        else;    v = s; nm='SCHZ';    col=[0.75 0.25 0.25]; end
        j = linspace(-0.15,0.15,numel(v))';        % deterministic jitter
        plot(k+j, v, '.', 'MarkerSize',9,'Color',min(col+0.35,1));
        plot([k-0.28 k+0.28],[median(v) median(v)],'-','LineWidth',3.5,'Color',col);
        text(k, median(v), sprintf('  %.1f',median(v)),'FontWeight','bold','VerticalAlignment','bottom');
    end
    set(gca,'XTick',1:2,'XTickLabel',{sprintf('CONTROL (n=%d)',numel(c)), ...
                                      sprintf('SCHZ (n=%d)',numel(s))});
    xlim([0.5 2.5]); ylabel('Median heart rate (BPM)');
    title({'Heart rate by diagnostic group', ...
           'A group difference implies a group difference in aliased cardiac frequency at TR = 2 s,', ...
           'which mean framewise displacement cannot control for.'}, ...
           'Interpreter','none','FontSize',10);
    grid on; box on; hold off;
end
end

% ------------------------------------------------------------------------
function fa = alias_freq(f, fNyq)
% Where a frequency f folds to, given Nyquist fNyq. Standard folding.
fs = 2*fNyq;
fa = abs(f - fs*round(f/fs));
end

function [t, df, p] = welch_t(x, y)
% Welch's unequal-variance t test. Hand-rolled: no Statistics Toolbox.
nx = numel(x); ny = numel(y);
vx = var(x)/nx; vy = var(y)/ny;
t  = (mean(y) - mean(x)) / sqrt(vx + vy);
df = (vx + vy)^2 / (vx^2/(nx-1) + vy^2/(ny-1));      % Welch-Satterthwaite
p  = 2 * (1 - tcdf_(abs(t), df));
end

function p = tcdf_(t, v)
% Student t CDF via the incomplete beta function (betainc is core MATLAB).
x = v ./ (v + t.^2);
p = 1 - 0.5 * betainc(x, v/2, 0.5);
end

function r = iqr_(v)
v = sort(v(:)); n = numel(v);
q = @(pp) interp1(1:n, v, pp*(n-1)+1, 'linear');
r = q(0.75) - q(0.25);
end

function M = read_tsv_gz(f)
tmp = tempname; mkdir(tmp);
g = gunzip(f, tmp);
M = readmatrix(g{1}, 'FileType','text', 'Delimiter','\t');
rmdir(tmp,'s');
end
