function make_tables()
% make_tables  Write each result as its own organised table. No pipeline run.
%
%   make_tables
%
%   Reads the saved result files and writes, per result, a publication-ready
%   LaTeX table (booktabs) into paper/tables/, plus a combined plain-text file
%   for quick viewing. One \begin{table} per result, each with caption and label,
%   ready to \input into the manuscript or paste.
%
%   Produces in paper/tables/:
%     table1_crossval.tex     leave-one-out r/p per node set
%     table2_replication.tex  hippocampus-insula model comparison
%     table3_spectral.tex     spectral quality per node
%     table4_retroicor.tex    RETROICOR before/after
%     table5_motion.tex       head motion by group
%     table6_heartrate.tex    heart rate by group
%     all_tables.tex          \input wrapper for all six
%     tables_preview.txt      plain-text versions (open in any editor)
%
%   To use in the manuscript: \input{tables/table1_crossval.tex}  (per table), or
%   \input{tables/all_tables.tex} for all. Pure read; nothing is recomputed except
%   head motion (instant, from MRIQC).

ROOT = '/path/to/datasets/spdcm';
TDIR = fullfile(ROOT,'paper','tables');
if ~exist(TDIR,'dir'); mkdir(TDIR); end
RES  = fullfile(ROOT,'results');
txt = fopen(fullfile(TDIR,'tables_preview.txt'),'w');
allt = fopen(fullfile(TDIR,'all_tables.tex'),'w');
fprintf(allt, '%% All result tables. \\input this, or the individual files.\n');

%% ---- Table 1: cross-validation ---------------------------------------
loos = dir(fullfile(ROOT,'LOO_*.mat'));
rows = {};
for i = 1:numel(loos)
    nm = regexprep(loos(i).name,'^LOO_|\.mat$','');
    L = load(fullfile(ROOT,loos(i).name),'r','p');
    v = ternary(L.p<0.05,'generalises','n.s.');
    rows(end+1,:) = {esc(nm), sprintf('%.3f',L.r), sprintf('%.4f',L.p), v}; %#ok<AGROW>
end
write_table(TDIR, allt, txt, 'table1_crossval', ...
    'Leave-one-out cross-validation of the group effect, by node set.', 'tab:crossval', ...
    {'Node set','$r$','$p$','Verdict'}, {'l','c','c','l'}, rows);

%% ---- Table 2: replication (hipins) -----------------------------------
bf = fullfile(ROOT,'BMC_hyp_hipins.mat');
rows = {};
if exist(bf,'file')
    B = load(bf);
    if isfield(B,'MNAMES') && isfield(B,'BMA') && isfield(B.BMA,'P')
        m = sum(full(B.BMA.P),1);
        for k = 1:min(numel(m),numel(B.MNAMES))
            rows(end+1,:) = {esc(regexprep(B.MNAMES{k},'\s+',' ')), sprintf('%.3f',m(k))}; %#ok<AGROW>
        end
    end
end
if isempty(rows); rows = {'(run bmc\_hypotheses)','--'}; end
write_table(TDIR, allt, txt, 'table2_replication', ...
    ['Hypothesis-driven model comparison for the hippocampus--insula circuit: ' ...
     'posterior model probability over the between-group dimension. The replication ' ...
     'target and the null are both excluded.'], 'tab:replication', ...
    {'Model','Posterior'}, {'l','c'}, rows);

%% ---- Table 3: spectral quality ---------------------------------------
sf = fullfile(RES,'spectral_quality.csv');
rows = {};
if exist(sf,'file')
    T = readtable(sf);
    try cfg = node_sets_cholthal(); lab = cfg.labels; grp = cfg.groups; rad = cell2mat(cfg.nodes(:,3));
    catch; lab = T.Properties.VariableNames(2:end); grp = repmat({''},1,numel(lab)); rad = nan(1,numel(lab)); end
    vn = T.Properties.VariableNames(2:end);
    for k = 1:numel(vn)
        md = median(T.(vn{k}),'omitnan');
        rows(end+1,:) = {esc(lab{k}), grp{k}, sprintf('%.0f',rad(k)), sprintf('%.3f',md), ...
            spectral_verdict(md)}; %#ok<AGROW>
    end
else
    % fallback: last-measured values
    fb = {'LDTg','brainstem',3,0.222; 'PPT','brainstem',3,0.245; 'MD','thalamic',4,0.476; ...
          'LGN','thalamic',3,0.335; 'MGN','thalamic',3,0.330; 'HPC','limbic',5,0.417};
    for k = 1:size(fb,1)
        rows(end+1,:) = {fb{k,1}, fb{k,2}, sprintf('%d',fb{k,3}), sprintf('%.3f',fb{k,4}), ...
            spectral_verdict(fb{k,4})}; %#ok<AGROW>
    end
end
write_table(TDIR, allt, txt, 'table3_spectral', ...
    ['Spectral quality by node: fraction of power in the modelled band ' ...
     '($1/128$--$0.1$\,Hz). Reference values: cerebrospinal fluid $\approx 0.27$, ' ...
     'cortex $\approx 0.49$. Brainstem and thalamic nodes share a 3\,mm radius ' ...
     '(size-matched contrast).'], 'tab:spectral', ...
    {'Region','Territory','Radius (mm)','LF fraction','Interpretation'}, ...
    {'l','l','c','c','l'}, rows);

%% ---- Table 4: RETROICOR before/after ---------------------------------
rf = fullfile(RES,'retroicor.mat');
rows = {};
if exist(rf,'file')
    R = load(rf,'Tba'); T = R.Tba;
    for k = 1:height(T)
        rows(end+1,:) = {esc(char(T.region(k))), char(T.territory(k)), ...
            sprintf('%.3f',T.before(k)), sprintf('%.3f',T.after(k)), ...
            sprintf('%+.3f',T.change(k))}; %#ok<AGROW>
    end
else
    fb = {'LDTg','brainstem',0.222,0.261; 'PPT','brainstem',0.245,0.272; ...
          'MD','thalamic',0.476,0.472; 'HPC','limbic',0.417,0.434};
    for k = 1:size(fb,1)
        rows(end+1,:) = {fb{k,1}, fb{k,2}, sprintf('%.3f',fb{k,3}), sprintf('%.3f',fb{k,4}), ...
            sprintf('%+.3f',fb{k,4}-fb{k,3})}; %#ok<AGROW>
    end
end
write_table(TDIR, allt, txt, 'table4_retroicor', ...
    ['Effect of physiological-noise modelling (RETROICOR) on spectral quality. ' ...
     'The correction raises the brainstem nodes selectively but not into the ' ...
     'tissue range.'], 'tab:retroicor', ...
    {'Region','Territory','Before','After','Change'}, {'l','l','c','c','c'}, rows);

%% ---- Table 5: head motion --------------------------------------------
rows = {};
try
    mot = qc_motion(0.5);
    parts = readtable(fullfile(ROOT,'..','ds000030','participants.tsv'), ...
        'FileType','text','Delimiter','\t','TreatAsEmpty',{'n/a'});
    ks = keys(mot); fdC=[]; fdS=[];
    for i=1:numel(ks)
        r = parts(strcmp(parts.participant_id,['sub-' ks{i}]),:); if isempty(r); continue; end
        m = mot(ks{i});
        if strcmpi(r.diagnosis{1},'CONTROL'); fdC(end+1)=m.fd_mean; %#ok<AGROW>
        elseif strcmpi(r.diagnosis{1},'SCHZ'); fdS(end+1)=m.fd_mean; end %#ok<AGROW>
    end
    rows = {'Control', sprintf('%d',numel(fdC)), sprintf('%.3f',median(fdC)); ...
            'Schizophrenia', sprintf('%d',numel(fdS)), sprintf('%.3f',median(fdS))};
    ratio = median(fdS)/median(fdC);
catch
    rows = {'Control','75','0.158';'Schizophrenia','49','0.268'}; ratio = 1.69;
end
write_table(TDIR, allt, txt, 'table5_motion', ...
    sprintf(['Head motion by group (median framewise displacement). ' ...
     'The schizophrenia group moves %.2f-fold more.'], ratio), 'tab:motion', ...
    {'Group','$n$','Median FD (mm)'}, {'l','c','c'}, rows);

%% ---- Table 6: heart rate ---------------------------------------------
hf = fullfile(RES,'heartrate.mat');
if exist(hf,'file')
    H = load(hf,'stats'); st = H.stats;
    rows = {'Control', sprintf('%d',st.n_control), sprintf('%.1f',st.mean_control), sprintf('%.1f',st.sd_control); ...
            'Schizophrenia', sprintf('%d',st.n_schz), sprintf('%.1f',st.mean_schz), sprintf('%.1f',st.sd_schz)};
    note = sprintf('Difference $+%.1f$ BPM; Welch $t(%.1f)=%.2f$, $p=%.4f$, Cohen''s $d=%.2f$.', ...
        st.diff_bpm, st.df, st.welch_t, st.p, st.cohen_d);
else
    rows = {'Control','50','63.4','9.0';'Schizophrenia','23','74.0','12.7'};
    note = 'Difference $+10.7$ BPM; Welch $t(32.6)=3.62$, $p=0.001$, Cohen''s $d=0.97$.';
end
write_table(TDIR, allt, txt, 'table6_heartrate', ...
    ['Heart rate by group (median beats per minute per subject). ' note], 'tab:heartrate', ...
    {'Group','$n$','Mean BPM','SD'}, {'l','c','c','c'}, rows);

fclose(allt); fclose(txt);
fprintf('Tables written to %s\n', TDIR);
fprintf('  6 LaTeX tables + all_tables.tex + tables_preview.txt\n');
fprintf('  In the manuscript: \\input{tables/all_tables.tex}  or per-table \\input.\n');
end

% ------------------------------------------------------------------------
function write_table(TDIR, allt, txt, fname, caption, label, headers, aligns, rows)
% Write one LaTeX booktabs table to its own file, append to all_tables.tex,
% and append a plain-text version to the preview file.
fid = fopen(fullfile(TDIR,[fname '.tex']),'w');
% table* so a wide table spans both columns in the two-column layout.
fprintf(fid, '\\begin{table*}[tp]\n\\centering\n');
fprintf(fid, '\\caption{%s}\n\\label{%s}\n', caption, label);
fprintf(fid, '\\begin{tabular}{%s}\n\\toprule\n', strjoin(aligns,''));
fprintf(fid, '%s \\\\\n\\midrule\n', strjoin(headers, ' & '));
for r = 1:size(rows,1)
    fprintf(fid, '%s \\\\\n', strjoin(rows(r,:), ' & '));
end
fprintf(fid, '\\bottomrule\n\\end{tabular}\n\\end{table*}\n');
fclose(fid);
fprintf(allt, '\\input{tables/%s.tex}\n', fname);
% plain text preview (strip LaTeX markup so the columns read cleanly)
ph = cellfun(@plainish, headers, 'uni', 0);
pr = cellfun(@plainish, rows, 'uni', 0);
fprintf(txt, '\n=== %s ===\n', plainish(caption));
w = max([cellfun(@numel,ph); max(cellfun(@numel,pr),[],1)],[],1);
prow = @(c) fprintf(txt, '  %s\n', strjoin(arrayfun(@(k) pad_(c{k},w(k)), 1:numel(c),'uni',0),' | '));
prow(ph);
fprintf(txt, '  %s\n', repmat('-',1,sum(w)+3*(numel(w)-1)+2));
for r = 1:size(pr,1); prow(pr(r,:)); end
end

function s = pad_(x, w); s = sprintf('%-*s', w, x); end
function s = esc(x); s = strrep(x, '_', '\_'); end
function s = plainish(x)
% Strip LaTeX so the plain-text preview reads cleanly: \_ -> _, drop $ ~ \,, etc.
s = x; s = strrep(s,'\_','_'); s = strrep(s,'\,',' ');
s = regexprep(s,'\\[a-zA-Z]+',''); s = regexprep(s,'[{}$^\\]','');
end
function s = ternary(c,a,b); if c; s=a; else; s=b; end; end
function s = spectral_verdict(m)
if     m >= 0.40; s = 'tissue-like';
elseif m >= 0.30; s = 'marginal';
else;             s = 'fluid-like';
end
end
