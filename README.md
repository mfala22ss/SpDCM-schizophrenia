# Spectral DCM in schizophrenia: two analyses of ds000030

Resting-state effective connectivity in people with schizophrenia and controls, estimated with
spectral dynamic causal modelling (SPM25) and parametric empirical Bayes. Data: the public UCLA
CNP LA5c study, OpenNeuro `ds000030`.

This is exploratory work and has not been peer reviewed. **It does not show a neural difference
between the groups.** Read the status column before using any number.

| Folder | What it is | Status |
|---|---|---|
| `thalamocortical-6node/` | July 11, 2026. Six thalamic and cortical regions, 124 people (75 controls, 49 schizophrenia). | **DCM results superseded.** The region signals were extracted with a wrong setting (`adjust = 1`) that kept the head-motion and body signals instead of removing them. Neither the directed effects nor the null predictions can be relied on. |
| `cholinergic-thalamic/` | July 18, 2026. Brainstem cholinergic nuclei, thalamus and hippocampus, 117 people (73 controls, 44 schizophrenia). | That setting is fixed. Diagnosis was predicted out of sample (r = 0.226, p = 0.014), but the group effects do not survive a label-permutation test, and the groups also differ in heart rate and head motion. The group results predate the 60% variance-explained gate added on July 23, 2026. |
| `corrected-pipeline/` | The four scripts as corrected by July 23, 2026, and the note explaining the extraction error. | Use these for any re-run. |

The documents inside the first two folders are kept as they were written, so some of their
statements are overtaken by the table above.

## What was left out

- Region masks and coordinates from the Brainstem Navigator atlas (Bianciardi and colleagues).
  Its licence does not allow redistribution. Get the atlas from its authors, then fill in
  `cholinergic-thalamic/code/node_sets_cholthal.example.m` and save it as `node_sets_cholthal.m`.
  `thalamocortical-6node/1st_ex/build_nodes.m` rebuilds the pontine mask from the atlas.
- The Neuromorphometrics coordinate table (non-commercial licence).
  `brain_coordinates/build_atlas_registry.py` makes it from the copy that ships with SPM.
- The interactive MATLAB figures, because the atlas coordinates are stored inside them.
- The imaging data. Download it from OpenNeuro.

## Running it

You need MATLAB (R2026a was used), SPM25 (25.01.02), and the fMRIPrep derivatives of `ds000030`.
Paths are written as `/path/to/...`: change them at the top of each script. Then follow
`thalamocortical-6node/METHODS.md` or `cholinergic-thalamic/docs/PROTOCOL_cholthal.md`.

## Licence

**Free to use, but credit Meshaal Alenezi.**

- **Code: [MIT](LICENSE).** Every copy or substantial part must keep the copyright notice with my name.
- **Documents and figures: [CC BY 4.0](LICENSE-CC-BY-4.0.txt).** You must credit me, link to the licence and say what you changed.
- **In a paper, thesis, talk or product, please cite it as:** Meshaal Alenezi (2026). https://github.com/mfala22ss/spdcm-schizophrenia. GitHub's "Cite this repository" button gives other formats, from [CITATION.cff](CITATION.cff).

SPM (GNU GPL), the atlases and `ds000030` (CC0)
keep their own terms. Please cite the dataset: https://www.nature.com/articles/sdata2016110
