function M = read_tsv_gz(f)
% read_tsv_gz  Read a gzip-compressed TSV into a numeric matrix.
%
%   M = read_tsv_gz(f)
%
%   f  path to a .tsv.gz file (e.g. a ds000030 physio recording).
%   M  numeric matrix of the file's contents (rows = samples, cols = channels).
%
%   Decompresses to a temporary directory, reads with readmatrix, then removes
%   the temporary copy. Shared utility: qc_heartrate.m, figs_paper.m and
%   make_physio.m all read the same physio format.

tmp = tempname;
mkdir(tmp);
g = gunzip(f, tmp);
M = readmatrix(g{1}, 'FileType', 'text', 'Delimiter', '\t');
rmdir(tmp, 's');
end
