# Pons finding — brainstem nodes unusable at 3T

The pontine cholinergic node's fMRI signal is cardiac/CSF pulsation, not neural (the pons overlies the basilar artery). Three agreeing tests:

1. Low-frequency fraction: pons LF ≈ 0.40 vs DLPFC 0.74–0.87. Pons signal is in the wrong frequency band.
2. VE vs CSF control: the original "positive" was VE ≈ 0.62, but VE is size-confounded — a pure-CSF ventricle ROI had higher VE (0.52) than clean DLPFC (0.29). VE measures coherence, not neural origin. LF discriminates; pons LF (0.40) is below the CSF reference (0.55).
3. Physio denoising: RETROICOR barely changed pons LF (≈0.46→0.47). Contamination is intrinsic.

Upper-brainstem PGO pathway (PPN→LGN→V1) tested the same way: PPN LF 0.54 ≈ CSF, LGN 0.58 — also pulsation-limited. REM/PGO route not measurable at 3T.

Conclusion: brainstem cholinergic nodes are not usable at 3T. fMRI also cannot measure acetylcholine directly (needs cholinergic PET). Original pipeline kept in `1st_ex/` for reproducibility.
