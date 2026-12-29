# 1st_ex — original brainstem pipeline

The first pipeline: 4-node brainstem spectral DCM (pontine cholinergic, MD-thalamus, visual, DLPFC). Gave pontine VE ≈ 0.62. Kept for reproducibility; the result was later shown to be pulsation, not neural (see ../PONS_FINDING.md).

## Files
| File | Runs |
|---|---|
| build_nodes.m | 4 brainstem node masks (PTg+LDTg pontine, MD-thalamus, visual, DLPFC) |
| voi_dcm_fmriprep.m | per-subject VOI + spectral DCM |
| qc_ve.m | pontine node VE (the 0.62 result) |

## Run
```matlab
addpath('/path/to/spm')
cd '/path/to/datasets/1st ex'
build_nodes
voi_dcm_fmriprep
qc_ve
```
Expected: mean pontine VE ≈ 0.62. VE measures coherence, not neural origin — this "positive" is coherent pulsation.
