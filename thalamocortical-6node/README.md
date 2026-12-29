# spDCM — Thalamocortical Effective Connectivity in Schizophrenia

Spectral DCM (SPM25) + group PEB on resting-state fMRI, CONTROL vs SCHZ.
Dataset: OpenNeuro **ds000030** (UCLA CNP LA5c), fMRIPrep derivatives.

## Contents
| File / folder | What it is |
|---|---|
| README.md | this index |
| METHODS.md | data, nodes, pipeline, commands |
| RESULTS.md | every number |
| FIGURES.md | one line per figure |
| PONS_FINDING.md | why the brainstem nodes are unusable |
| scripts/ | all MATLAB scripts |
| nodes/ , nodes6/ | node masks (.nii) |
| figures/ | result figures |
| 1st_ex/ | original brainstem pipeline (kept for reproducibility) |

## Sample
124 subjects: 75 CONTROL (sub-1xxxx) + 49 SCHZ (sub-5xxxx). Full IDs in METHODS.md.

## Run
```matlab
addpath('/path/to/spm')
cd /path/to/datasets/spdcm
build_nodes6      % build node masks
extract_dcm6      % per-subject spectral DCM (~20 min)
peb_group6        % group PEB, CONTROL vs SCHZ
```

## Findings
1. Brainstem/pons nodes unusable at 3T (pulsation). See PONS_FINDING.md.
2. Thalamocortical EC does not predict SZ out-of-sample (LOO null, n=124, two node sets).
3. In-sample directed differences exist but flip sign across node sets — not robust.
