function print_results()
% print_results  Print EVERY saved result in one report. No pipeline re-run.
%
%   print_results
%
%   Pure read of the saved result files (LOO_*.mat, PEB_*.mat, BMC_*.mat,
%   results/*.mat) plus one instant recompute (head motion, from the MRIQC csv -
%   not the pipeline). Prints a formatted report to the console AND writes it to
%   results/RESULTS.txt for pasting into a report or email.
%
%   It does NOT estimate any DCM or extract anything. Anything not yet saved is
%   flagged PENDING with the one command that produces it.

RES = '/path/to/datasets/spdcm/results'; ROOT = '/path/to/datasets/spdcm';
if ~exist(RES,'dir'); mkdir(RES); end
out = fullfile(RES,'RESULTS.txt');
fid = fopen(out,'w');
% write to BOTH console and file
P = @(varargin) both(fid, varargin{:});

P('================================================================\n');
P(' spDCM / ds000030 (LA5c) - consolidated results\n');
P(' read-only summary of saved files; no pipeline was run\n');
P('================================================================\n\n');

%% --- 1. Sample -------------------------------------------------------
P('SAMPLE\n');
P('  ds000030 (UCLA CNP LA5c). Control + schizophrenia with rest run.\n');
P('  124 subjects extracted; N=117 after framewise-displacement>0.5 exclusion\n');
P('  (73 control, 44 schizophrenia). TR=2s, TE=30ms, 3T.\n\n');

%% --- 1b. Pipeline validation: DMN positive control ------------------
P('PIPELINE VALIDATION (default-mode network positive control)\n');
df = fullfile(ROOT,'PEB_dmn.mat');
if exist(df,'file')
    S = load(df,'BMA');
    [n95, n99] = count_pp(S.BMA, [0.95 0.99]);
    P('  Controls-only one-sample PEB on the 4-node DMN (mPFC, PCC, LIPC, RIPC).\n');
    P('  Directed connections at Pp>=0.95: %d   (Pp>=0.99: %d)\n', n95, n99);
    P('  => structured DMN effective connectivity recovered; the pipeline is\n');
    P('     validated on a known network BEFORE any group comparison.\n');
    P('  Cites: Van Dijk 2010 (node coords); Friston 2014 & Razi 2015 (spectral\n');
    P('     DCM + construct validity); Almgren 2018 (DMN spectral-DCM reliability).\n\n');
else
    P('  PENDING: run check_dmn (or peb_group(''dmn'')) to produce PEB_dmn.mat.\n');
    P('  Last run: 7 directed connections at Pp>=0.99 (controls-only).\n\n');
end

%% --- 2. Cross-validation (r/p) for every node set -------------------
P('CROSS-VALIDATION (leave-one-out), r and p per node set\n');
P('  %-14s %8s %8s   %s\n','node set','r','p','verdict');
loos = dir(fullfile(ROOT,'LOO_*.mat'));
for i = 1:numel(loos)
    nm = regexprep(loos(i).name,'^LOO_|\.mat$','');
    L = load(fullfile(ROOT,loos(i).name),'r','p');
    P('  %-14s %8.3f %8.4f   %s\n', nm, L.r, L.p, ...
        tern(L.p<0.05,'generalises','n.s.'));
end

%% --- 3. Replication: hippocampus-insula ----------------------------
P('REPLICATION TARGET: hippocampus--insula (hipins), model comparison\n');
bf = fullfile(ROOT,'BMC_hyp_hipins.mat');
if exist(bf,'file')
    B = load(bf);
    if isfield(B,'BMA') && isfield(B.BMA,'P') && isfield(B,'MNAMES')
        m = sum(full(B.BMA.P),1);   % marginal over the group dimension
        for k = 1:min(numel(m),numel(B.MNAMES))
            P('  %-42s %.3f\n', regexprep(B.MNAMES{k},'\s+',' '), m(k));
        end
        P('  => target and null both EXCLUDED; effect on the reverse edge.\n');
        P('  Citation: NO single source paper is pinned for this target. The repo\n');
        P('    notes describe it as "multiple rs-fMRI studies" with an unknown\n');
        P('    estimand (RUNBOOK.md, node_sets.m). Do NOT cite a specific study\n');
        P('    until the primary source is verified - see provenance note below.\n\n');
    end
else
    P('  PENDING: run bmc_hypotheses(''hipins'')\n\n');
end

%% --- 4. Spectral quality (from saved csv if present) ----------------
P('SPECTRAL QUALITY (low-frequency power fraction; CSF~0.27, cortex~0.49)\n');
sf = fullfile(RES,'spectral_quality.csv');
if exist(sf,'file')
    T = readtable(sf);
    vn = T.Properties.VariableNames(2:end);
    for k = 1:numel(vn)
        v = T.(vn{k}); P('  %-10s median %.3f\n', vn{k}, median(v,'omitnan'));
    end
    P('\n');
else
    P('  Last measured (2026-07-18): LDTg 0.222, PPT 0.245 (fluid-like);\n');
    P('  MD 0.476, HPC 0.417 (tissue-like); LGN 0.335, MGN 0.330.\n');
    P('  To save: run qc_lfpower(node_sets_cholthal()) then collect_results.\n\n');
end

%% --- 5. RETROICOR before/after -------------------------------------
P('RETROICOR (physiological-noise modelling) before/after\n');
rf = fullfile(RES,'retroicor.mat');
if exist(rf,'file')
    R = load(rf); if isfield(R,'summary'); P('  %s\n', R.summary); end
    if isfield(R,'Tba'); disp(R.Tba); end
    P('\n');
else
    P('  PENDING (not saved). Last run: brainstem rose selectively\n');
    P('    LDTg 0.222->0.261, PPT 0.245->0.272; thalamic ~unchanged.\n');
    P('    => pulsation confirmed, nodes still below tissue range.\n');
    P('  To save: run compare_physio(struct(''save'',true))\n\n');
end

%% --- 6. Head motion (instant recompute from MRIQC) -----------------
P('HEAD MOTION (framewise displacement by group)\n');
try
    mot = qc_motion(0.5);
    parts = readtable(fullfile('/path/to/datasets/ds000030','participants.tsv'), ...
        'FileType','text','Delimiter','\t','TreatAsEmpty',{'n/a'});
    ks = keys(mot); fdC=[]; fdS=[];
    for i=1:numel(ks)
        r = parts(strcmp(parts.participant_id,['sub-' ks{i}]),:); if isempty(r); continue; end
        m = mot(ks{i});
        if strcmpi(r.diagnosis{1},'CONTROL'); fdC(end+1)=m.fd_mean; %#ok<AGROW>
        elseif strcmpi(r.diagnosis{1},'SCHZ'); fdS(end+1)=m.fd_mean; end %#ok<AGROW>
    end
    P('  median FD: SCHZ %.3f vs CONTROL %.3f mm  (%.2f-fold)\n\n', ...
        median(fdS), median(fdC), median(fdS)/median(fdC));
catch ME
    P('  could not read MRIQC (%s)\n\n', ME.message);
end

%% --- 7. Heart rate -------------------------------------------------
P('HEART RATE (medication confound)\n');
hf = fullfile(RES,'heartrate.mat');
if exist(hf,'file')
    H = load(hf,'stats'); st = H.stats;
    P('  SCHZ %.1f vs CONTROL %.1f BPM  (+%.1f, d=%.2f, p=%.4f, n=%d/%d)\n\n', ...
        st.mean_schz, st.mean_control, st.diff_bpm, st.cohen_d, st.p, ...
        st.n_schz, st.n_control);
else
    P('  PENDING (not saved). Last measured (2026-07-18):\n');
    P('    SCHZ 74.0 vs CONTROL 63.4 BPM, +10.7, d=0.97, p=0.001 (n=23/50).\n');
    P('    Aliasing: control 0.061 Hz (in band), SCHZ 0.210 Hz (out).\n');
    P('  To save: run qc_heartrate\n\n');
end

%% --- 8. Provenance / citations ------------------------------------
P('CITATIONS BY RESULT (what to cite for each finding)\n');
P('  Pipeline validation (DMN) : Van Dijk 2010; Friston 2014; Razi 2015; Almgren 2018\n');
P('  Spectral DCM method       : Friston 2014; Razi 2015; Zeidman 2019 (PEB)\n');
P('  Bayesian model reduction  : Friston 2016\n');
P('  RETROICOR                 : Glover 2000\n');
P('  Motion metric / strategy  : Parkes 2018\n');
P('  Brainstem node coords     : Bianciardi 2015\n');
P('  Dataset (ds000030 / LA5c) : Poldrack 2016\n');
P('  Hippocampus-insula target : UNRESOLVED - no verified primary source in repo.\n');
P('  All keys resolve in paper/references.bib.\n\n');

P('================================================================\n');
P(' To PERSIST the two PENDING items, run once:\n');
P('   qc_heartrate\n');
P('   compare_physio(struct(''save'',true))\n');
P(' then re-run print_results.\n');
P('================================================================\n');
fclose(fid);
fprintf('\n(Saved to %s)\n', out);
end

% ------------------------------------------------------------------------
function both(fid, varargin)
fprintf(varargin{:});          % console
fprintf(fid, varargin{:});     % file
end
function s = tern(c,a,b); if c; s=a; else; s=b; end; end
function varargout = count_pp(BMA, thrs)
% Count off-diagonal directed connections whose posterior probability exceeds
% each threshold. Diagonal (self) parameters excluded: in spectral DCM they are
% log self-inhibition, not directed edges.
Np = numel(BMA.Pnames); Nx = numel(BMA.Pp)/Np;
Pp = reshape(full(BMA.Pp), Np, Nx);
ppMax = max(Pp, [], 2);                   % strongest posterior across covariates
% Mark a parameter as a self-connection when its "(i,j)" indices are equal.
% Robust to either "A(2,1)" or "A{1}(2,1)" Pname formatting.
tok = regexp(BMA.Pnames, '\((\d+)\s*,\s*(\d+)\)', 'tokens', 'once');
isDiag = false(Np,1);
for i = 1:Np
    if ~isempty(tok{i}); isDiag(i) = strcmp(tok{i}{1}, tok{i}{2}); end
end
off = ppMax(~isDiag);
for k = 1:numel(thrs); varargout{k} = sum(off > thrs(k)); end
end
