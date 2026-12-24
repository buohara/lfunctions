# W Against Accelerator Measurements (24 December 2026)

The predictions are in [PREDICTIONS.md](PREDICTIONS.md), written before the tables were opened. `python3 mining/w-accelerator/compare.py` reproduces every number and names the sources.

| Test | Prediction | Measured | Verdict |
|---|---|---|---|
| Gluon and quark labels, jets at LEP | C(8) = 3, C(3) = 4/3, ratio 2.25 | 2.89 ± 0.21, 1.30 ± 0.09, ratio 2.22 ± 0.09 | holds within the errors |
| Change of the strong coupling from 1.777 GeV (τ decays, 0.314 ± 0.014) to 91.19 GeV (Z, electroweak fit, 0.1221 ± 0.0027) | x = 11/3 = 3.67 | x = 3.49 ± 0.12 | holds, 1.5 errors |
| mass² against spin, same step for mesons and baryons | ratio of the steps 1 | ρ 1.092, K* 1.131, Δ 1.121, Λ 1.069, nucleon 1.045 GeV² per unit of J; baryons over mesons 0.97 | holds to 3 % |
| The steps inside one family are equal | equal | ρ family 1.137, 1.114, 1.017; K* family 1.246, 1.120, 1.029 | not exact: up to 20 % in one family, far outside the errors |

The number 11/3 is taken from the standard theory; W has not produced it yet. The higher orders of the running are the standard ones.
All three rules are known (colour factors, asymptotic freedom, Regge trajectories). The tests support the reading of the labels of W and do not separate W from the standard theory.

## Charm and Bottom Pairs

The rules are in [PREDICTIONS_PAIRS.md](PREDICTIONS_PAIRS.md). `pairs.py` reproduces the numbers. The string tension comes from the light mesons, the coupling from its running, and the only fitted numbers are m_b = 4.760 and m_c = 1.454 GeV, each from its own 1S.

| Distance above 1S, MeV | Predicted | Measured | Miss |
|---|---|---|---|
| bottom 1P, 2S, 1D | 449, 535, 684 | 455, 572, 719 | −1 %, −6 %, −5 % |
| bottom 2P, 3S, 3P | 785, 864, 1057 | 815, 910, 1075 | −4 %, −5 %, −2 % |
| charm 1P, 2S, 1D | 506, 621, 808 | 457, 605, 705 | +11 %, +3 %, +15 % |
| B_c 2S − 1S, nothing fitted | 570 | 597 | −5 % |
| B_c 1S mass, nothing fitted | 6198 | 6274.5 | −77 MeV |
| spin splitting of 1S, bottom and charm | 116, 258 | 62, 113 | about twice too large |

**The label read back.** With m, Cα and σ free, the bottom levels ask for Cα = 0.472 and σ = 0.183 GeV², against 0.461 and 0.177 from the rules: C = 1.37 against 4/3. The charm levels ask for C = 0.94, which fails.
**Sensitivity.** The rule takes α at the momentum of the ground state. A factor √2 either way moves the bottom levels by 40 to 100 MeV and the C read back from bottom between 1.18 and 1.55, so the agreement of C at 3 % is partly luck.
**Error made.** The spin formula posted before the run was twice too large; the table has the corrected one.
The formula is the textbook one for heavy quarks. The test shows that the label and the string carry over from light mesons to bottom, and that at charm, where α is 0.49, the rule for α is no longer good.
