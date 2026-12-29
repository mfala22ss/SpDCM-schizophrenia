function peb_group(setname, opts)
% peb_group  Second-level PEB over the A-matrix for a node set.
%   peb_group('thal6')                 exclude fd_mean>0.5, CONTROL vs patient groups
%   peb_group('thal6', struct('exclude_motion',false))
%   peb_group('dmn')                   one-sample PEB (positive control)
%
%   Replaces peb_group / peb_group6. Joins participants.tsv (diagnosis, age,
%   sex) and MRIQC motion (qc_motion). Motion enters TWICE, per convention:
%   as an exclusion gate (fd_mean>thresh dropped) AND as a nuisance covariate
%   on the retained sample. Saves PEB_<set>.mat with GCM for LOO.
%   Method: Zeidman et al. 2019 part 2 (PEB).
if nargin < 1; error('usage: peb_group(''dmn'') or peb_group(''thal6'')'); end
if nargin < 2; opts = struct; end
if ~isfield(opts,'exclude_motion'); opts.exclude_motion = true; end
if ~isfield(opts,'fd_thresh');      opts.fd_thresh = 0.5; end
% DCM quality gates (Almgren et al. 2018 pipeline): exclude poorly-fit or
% implausibly-coupled first-level DCMs before the group model.
if ~isfield(opts,'dcm_gates');      opts.dcm_gates = true; end
if ~isfield(opts,'thresh_ve');      opts.thresh_ve = 60; end        % min variance explained (%)
% Connection-magnitude gate DISABLED by default: Almgren's 1/8 Hz threshold does
% NOT transfer to this data - it rejects 100% of subjects including the DMN
% positive control (median max|A| ~0.75). It cannot discriminate valid from
% invalid circuits here. Set thresh_maxconn to a data-calibrated value to re-enable.
if ~isfield(opts,'thresh_maxconn'); opts.thresh_maxconn = Inf; end  % max |off-diagonal A| (Hz)
spm('defaults','FMRI');

if isstruct(setname); cfg = setname; else; cfg = node_sets(setname); end   % accept name or cfg
parts = readtable('/path/to/datasets/ds000030/participants.tsv', ...
        'FileType','text','Delimiter','\t','TreatAsEmpty',{'n/a'});
mot = qc_motion(opts.fd_thresh);

d = dir(fullfile(cfg.subjroot,'sub-*'));
GCM = {}; dx = {}; age = []; sex = []; fd = []; excl = {}; excl_qc = {};
for i = 1:numel(d)
  sub = erase(d(i).name,'sub-');
  f = fullfile(cfg.subjroot, d(i).name, [cfg.prefix '_sub-' sub '.mat']);
  if ~exist(f,'file'); continue; end
  row = parts(strcmp(parts.participant_id,['sub-' sub]),:); if isempty(row); continue; end
  % motion gate + covariate value (MRIQC fd_mean; fallback 0)
  fdv = NaN;
  if isKey(mot,sub)
    m = mot(sub); fdv = m.fd_mean;
    if opts.exclude_motion && ~m.include; excl{end+1} = sub; continue; end %#ok<SAGROW>
  end
  % DCM quality gates (Almgren's exact formulas): explained variance of the
  % cross-spectra >= thresh_ve AND max |off-diagonal A| < thresh_maxconn.
  if opts.dcm_gates
    Sd = load(f,'DCM'); Dd = Sd.DCM;
    ve = NaN;
    if isfield(Dd,'Hc') && isfield(Dd,'Rc')                 % Almgren: 100*PSS/(PSS+RSS)
      PSS = sum(abs(Dd.Hc(:)).^2); RSS = sum(abs(Dd.Rc(:)).^2); ve = 100*PSS/(PSS+RSS);
    elseif isfield(Dd,'diagnostics') && ~isempty(Dd.diagnostics); ve = Dd.diagnostics(1);
    end
    Aa = full(Dd.Ep.A); Aa = Aa - diag(diag(Aa));           % Almgren: off-diagonal only
    if (~isnan(ve) && ve < opts.thresh_ve) || max(abs(Aa(:))) > opts.thresh_maxconn
      excl_qc{end+1} = sub; continue; %#ok<SAGROW>
    end
  end
  GCM{end+1,1} = f; dx{end+1,1} = row.diagnosis{1}; %#ok<SAGROW>
  age(end+1,1) = row.age; sex(end+1,1) = double(strcmpi(row.gender{1},'F')); %#ok<SAGROW>
  if isnan(fdv); fdv = 0; end
  fd(end+1,1) = fdv; %#ok<SAGROW>
end
nS = numel(GCM);
fprintf('%s PEB: N=%d retained (excluded %d for fd>%.2f; %d for DCM QC: VE>=%d%% & max|A|<%.3f)\n', ...
    cfg.name, nS, numel(excl), opts.fd_thresh, numel(excl_qc), opts.thresh_ve, opts.thresh_maxconn);
assert(nS >= 8, 'need >= 8 subjects with a DCM (found %d) - run extract_dcm first?', nS);
tab = tabulate(cellstr(dx)); for i=1:size(tab,1); fprintf('   %-8s %d\n', tab{i,1}, tab{i,2}); end

% design matrix: mean + present patient groups (vs CONTROL) + covariates
uq = unique(dx); patient = setdiff(uq, {'CONTROL'});
Xg = []; Xgn = {};
for g = 1:numel(patient)
  col = double(strcmp(dx,patient{g}));
  if sum(col) > 0; Xg = [Xg col]; Xgn{end+1} = patient{g}; end %#ok<AGROW>
end
if isempty(Xg)   % one-sample (e.g. DMN controls-only positive control)
  X = ones(nS,1); Xn = {'mean'};
else
  X = [ones(nS,1), Xg, age-mean(age), sex-mean(sex), fd-mean(fd)];
  Xn = [{'mean'}, Xgn, {'age','sex','meanFD'}];
end

M = struct('Q','all','X',X,'Xnames',{Xn},'maxit',256);
GCM = spm_dcm_load(GCM);
[PEB,~] = spm_dcm_peb(GCM,M,{'A'});
BMA = spm_dcm_peb_bmc(PEB);

outf = fullfile('/path/to/datasets/spdcm', ['PEB_' cfg.name '.mat']);
save(outf,'PEB','BMA','M','X','Xn','GCM','excl','excl_qc','opts');
fprintf('PEB saved -> %s\n', outf);
if numel(Xn) > 1
  fprintf('Inspect group regressors at Pp>0.95; run peb_loo(''%s'') to cross-validate.\n', cfg.name);
else
  fprintf('One-sample PEB (positive control); run check_dmn for the DMN verdict.\n');
end
end
