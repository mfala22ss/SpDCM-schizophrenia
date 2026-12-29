function mot = qc_motion(fd_thresh)
% qc_motion  Per-subject mean framewise displacement, from fMRIPrep confounds.
%   mot = qc_motion()        default fd_thresh = 0.5 mm
%   mot = qc_motion(0.25)    stricter
%
%   Returns a containers.Map keyed by the 5-digit subject id ->
%   struct(fd_mean, tsnr, include), with include = fd_mean <= fd_thresh.
%
%   SOURCE (changed 2026-07-18): mean framewise displacement now comes from the
%   fMRIPrep confounds (FramewiseDisplacement column), which exist for EVERY
%   preprocessed subject. The previous source, MRIQC funcMRIQC.csv, covered only
%   ~2/3 of the analysed subjects, so peb_group substituted fd = 0 for ~1/3 of
%   the sample (42/117) - a corrupted covariate that made "motion-adjusted"
%   partly hollow and deflated corr(diagnosis, meanFD). Using fMRIPrep gives
%   complete, real motion for all subjects. tsnr is still read from MRIQC when
%   available (reporting-only; NaN otherwise) and is NOT used as a covariate.
%   FD: Power et al. 2012. fMRIPrep: Esteban et al. 2019.

if nargin < 1; fd_thresh = 0.5; end
FMRIPREP = '/path/to/datasets/derivatives/fmriprep';
assert(exist(FMRIPREP,'dir')==7, 'fMRIPrep derivatives not found: %s', FMRIPREP);

% optional tSNR from MRIQC (reporting only; safe if the file is absent)
tsnr = containers.Map('KeyType','char','ValueType','double');
mq = '/path/to/Downloads/ds000030_R1.0.5/derivatives/mriqc/funcMRIQC.csv';
if exist(mq,'file')
    Q = readtable(mq,'FileType','text','Delimiter',',','TreatAsEmpty',{'n/a','NA',''});
    Q = Q(strcmp(Q.run_id,'task-rest'),:);
    for i = 1:height(Q)
        sid = erase(Q.subject_id{i},'sub-');
        v = Q.m_tsnr(i); if ~isnumeric(v); v = str2double(v); end
        tsnr(sid) = v;
    end
end

mot = containers.Map('KeyType','char','ValueType','any');
d = dir(fullfile(FMRIPREP,'sub-*'));
for i = 1:numel(d)
    sid = erase(d(i).name,'sub-');
    f = fullfile(FMRIPREP, d(i).name, 'func', ['sub-' sid '_task-rest_bold_confounds.tsv']);
    if ~exist(f,'file'); continue; end
    T = readtable(f,'FileType','text','Delimiter','\t','TreatAsEmpty',{'n/a','NA',''});
    if ~ismember('FramewiseDisplacement', T.Properties.VariableNames); continue; end
    fd = T.FramewiseDisplacement; fd = fd(~isnan(fd));
    if isempty(fd); continue; end
    ts = NaN; if isKey(tsnr, sid); ts = tsnr(sid); end
    mot(sid) = struct('fd_mean', mean(fd), 'tsnr', ts, 'include', mean(fd) <= fd_thresh);
end

nInc = sum(cellfun(@(k) mot(k).include, mot.keys));
fprintf('qc_motion (fMRIPrep FD): %d rest subjects, %d pass fd<=%.2f mm\n', ...
    mot.Count, nInc, fd_thresh);
end
