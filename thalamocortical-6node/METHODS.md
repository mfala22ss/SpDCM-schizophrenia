# Methods

## Data
- OpenNeuro **ds000030** (UCLA CNP LA5c). https://openneuro.org/datasets/ds000030/ · https://legacy.openfmri.org/dataset/ds000030/
- fMRIPrep derivatives (MNI152NLin2009cAsym), resting-state, TR=2.0s, ~152 volumes.
- Diagnosis/age/sex from `participants.tsv`.

## Subjects (N=124)
CONTROL (n=75): 10159 10171 10189 10206 10217 10225 10227 10228 10235 10249 10269 10271 10273 10274 10280 10290 10292 10624 10629 10631 10638 10668 10672 10674 10678 10680 10686 10692 10696 10697 10704 10707 10708 10719 10724 10746 10762 10779 10785 10788 10844 10855 10871 10877 10882 10891 10893 11019 11030 11044 11050 11052 11059 11061 11062 11066 11067 11068 11077 11088 11090 11097 11098 11104 11105 11106 11108 11112 11122 11128 11131 11142 11143 11149 11156

SCHZ (n=49): 50004 50005 50006 50007 50008 50010 50013 50014 50015 50016 50020 50021 50022 50023 50025 50027 50029 50032 50033 50034 50035 50036 50038 50043 50047 50048 50049 50050 50051 50052 50053 50054 50055 50056 50058 50059 50060 50061 50064 50066 50067 50073 50075 50076 50077 50080 50081 50083 50085

Excluded: 10193, 11082 (no rest scan); 50069 (DCM inversion failed).

## Software
- MATLAB R2026a (Signal Processing + Statistics toolboxes).
- SPM25 (25.01.02) at `/path/to/spm`. macOS install fix: `xattr -dr com.apple.quarantine /path/to/spm`.
- Bianciardi Brainstem Navigator atlas v1.0 (brainstem nodes only).

## Nodes
4-node (nodes/): MD-thalamus [±5,−18,8 r4], ACC [0,24,28 r8], Visual [±8,−84,4 r6], DLPFC [±42,30,30 r8].
6-node (nodes6/): MD-thalamus, Pulvinar [±16,−28,8 r4], DLPFC, ACC, STG [±50,−20,6 r6], Visual.
All bilateral spheres on the BOLD grid. Coordinates are literature-based; verify vs atlas before publication.

## Pipeline
1. `build_nodes6.m` — build node masks.
2. `extract_dcm6.m` — per subject: clean NaN/Inf → smooth 6mm → nuisance GLM (6 motion + 6 aCompCor + WM + FD) → first-eigenvariate VOI per node → spectral DCM (`spm_dcm_fmri_csd`, induced=1). Resumes if interrupted.
3. `peb_group6.m` — group PEB over the A-matrix, SCHZ regressor + age/sex/meanFD covariates, Bayesian model averaging. Saves `PEB6_transdx.mat`.
4. Read effect + validate:
```matlab
load('PEB6_transdx.mat')
ic = find(strcmp(BMA.Xnames,'SCHZ'));
Ep = reshape(full(BMA.Ep),6,6,[]); Pp = reshape(full(BMA.Pp),6,6,[]);
nm = {'MDthal','Pulv','DLPFC','ACC','STG','Vis'};
for i=1:6, for j=1:6, if Pp(i,j,ic)>0.95, fprintf('%s -> %s : %+0.3f (Pp=%.2f)\n',nm{j},nm{i},Ep(i,j,ic),Pp(i,j,ic)); end, end, end
[qE,qC,Q] = spm_dcm_loo(GCM,M,{'A'});
[r,p] = corr(qE(:), M.X(:,2));
fprintf('LOO n=%d: r=%.3f p=%.4f\n', size(M.X,1), r, p);
```

## Node quality control
Low-frequency power fraction (<0.1 Hz) per node, 20 subjects (`screen6.m`, `screen_thal2.m`, `test_pgo.m`). Neural if high, pulsation if low. Gate = 0.65. Values in RESULTS.md.

## Scripts
build_nodes / build_nodes6 (masks) · extract_dcm / extract_dcm6 (VOI+DCM) · peb_group / peb_group6 (group PEB) · screen6 / screen_thal2 (node LF screen) · test_ve_pulsation / test_pgo / test_pons_definitive (pons tests) · qc_nodes / qc_brainstem / qc_vta_dmn / screen_networks (QC) · save_all_figures (figures).
