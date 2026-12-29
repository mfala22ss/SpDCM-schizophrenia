# Results

N=124 (75 CONTROL + 49 SCHZ). Spectral DCM + group PEB.

## Node quality — low-frequency fraction (<0.1 Hz), gate 0.65
| Node | LF | usable |
|---|---|---|
| Visual | 0.82 | yes |
| ACC | 0.77 | yes |
| MD-thalamus | 0.76 | yes |
| STG | 0.76 | yes |
| DLPFC | 0.74 | yes |
| Pulvinar | 0.67 | marginal |
| VPL thalamus | 0.63 | no |
| AV thalamus | 0.60 | no |
| VL thalamus | 0.60 | no |
| VA thalamus | 0.59 | no |
| LGN | 0.58 | no |
| PPN | 0.54 | no |
| PONS | 0.40 | no |

## Pons pulsation test — VE vs LF (6 ROIs)
| ROI | vox | VE | LF |
|---|---|---|---|
| PONS | 12 | 0.41 | 0.40 |
| PPN | 3 | 0.54 | 0.54 |
| LGN | 8 | 0.39 | 0.58 |
| V1 | 40 | 0.49 | 0.82 |
| DLPFC | 130 | 0.29 | 0.74 |
| CSF | 8 | 0.52 | 0.55 |

CSF VE (0.52) > DLPFC VE (0.29): VE cannot flag non-neural signal. PONS LF (0.40) < CSF LF: pons is pulsation.

## In-sample directed SCHZ effects (Pp=1.00, 6-node)
| from → to | Ep |
|---|---|
| MD-thal → ACC | +0.236 |
| STG → DLPFC | +0.145 |
| DLPFC → ACC | −0.134 |
| Pulvinar → STG | +0.120 |
| Visual → MD-thal | +0.092 |
| DLPFC → STG | −0.210 |

Pattern: thalamus→cortex increased, DLPFC top-down decreased.

4-node comparison: Thal→ACC = −0.193 (opposite sign to 6-node +0.236 → model-dependent).

## Out-of-sample validation (leave-one-out)
| Model | N | r | p |
|---|---|---|---|
| 4-node | 35 | 0.032 | 0.86 |
| 4-node | 124 | 0.095 | 0.29 |
| 6-node | 124 | −0.094 | 0.30 |

All null. Significance needs |r|>~0.18. Effect does not generalise.

## Confidence
- High: brainstem unusable at 3T; thalamocortical EC does not predict SZ.
- Low: directed differences (in-sample only; sign-flips across node sets; no independent replication).
