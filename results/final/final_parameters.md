# Final triangles: hard constraint

Written by `examples/final_parameters/make_final.py`. Paper weights. The run with the lowest training loss wins; test scores are on the held-out profiles. RMSE units: flux and forcing W m⁻², heating rate K day⁻¹.

## W26

Final run: `W26_multistart_s0_r6.67_lam0_fixed-nu0_co2-nu0_h2o-vr_b15000`

| triangle | ν0 published | ν0 final | l published | l final | κ0 published | κ0 final |
|---|---|---|---|---|---|---|
| co2 | 667.00 | 667.00 | 12.00 | 12.63 | 110 | 85.99 |
| h2o-rot | 0.00 | 123.75 | 64.00 | 30.63 | 282 | 8889 |
| h2o-vr | 1600.00 | 1600.00 | 52.00 | 97.80 | 24 | 13.74 |

ν0 and l in cm⁻¹, κ0 in m² kg⁻¹.

| ν0 | train C_paper | test C_paper | flux RMSE | heating RMSE | CO2 forcing RMSE | run |
|---|---|---|---|---|---|---|
| published triangles | | 12.704 | 33.78 | 4.490 | 3.146 | |
| free | 5.834 | 5.776 | 5.49 | 3.824 | 1.129 | `W26_multistart_s0_f1_1_b5000` |
| soft (λ = 0.1) | 5.952 | 5.914 | 5.59 | 3.831 | 1.245 | `W26_multistart_s0_r6.67_lam0.1_b15000` |
| hard, **final** | 6.427 | 6.522 | 5.70 | 3.848 | 1.820 | `W26_multistart_s0_r6.67_lam0_fixed-nu0_co2-nu0_h2o-vr_b15000` |

## CP26

Final run: `CP26_multistart_s4_r6.67_lam0_fixed-nu0_co2-nu0_h2o-vr_b15000`

| triangle | ν0 published | ν0 final | l published | l final | κ0 published | κ0 final |
|---|---|---|---|---|---|---|
| co2 | 667.50 | 667.50 | 10.20 | 12.80 | 500 | 158.2 |
| h2o-rot | 150.00 | 123.75 | 58.00 | 32.04 | 165 | 1e+04 |
| h2o-vr | 1500.00 | 1500.00 | 60.00 | 78.04 | 15 | 37.22 |
| h2o-cont | 700.00 | 669.82 | 275.00 | 127.22 | 0.1 | 0.01 |

ν0 and l in cm⁻¹, κ0 in m² kg⁻¹.

| ν0 | train C_paper | test C_paper | flux RMSE | heating RMSE | CO2 forcing RMSE | run |
|---|---|---|---|---|---|---|
| published triangles | | 13.533 | 12.32 | 4.464 | 7.221 | |
| free | 5.849 | 5.727 | 4.80 | 3.857 | 1.149 | `CP26_multistart_s0_f1_1_b2500` |
| soft (λ = 0.1) | 5.974 | 5.933 | 5.06 | 3.932 | 1.243 | `CP26_multistart_s0_r6.67_lam0.1_b15000` |
| hard, **final** | 6.532 | 6.642 | 5.13 | 3.979 | 1.893 | `CP26_multistart_s4_r6.67_lam0_fixed-nu0_co2-nu0_h2o-vr_b15000` |

## Errors by pressure

RMSE and, in brackets, the mean error of the test profiles in each pressure band, averaged over the datasets with equal weight (RCE reaches only 1 hPa). A positive heating-rate error means too little longwave cooling.

| set | triangles | quantity | 0.0001 to 1 hPa | 1 to 10 hPa | 10 to 100 hPa | 100 to 1100 hPa |
|---|---|---|---|---|---|---|
| W26 | published | flux | 25.99 (-22.86) | 29.87 (-27.51) | 32.44 (-30.53) | 37.18 (-33.62) |
| W26 | published | heating rate | 9.27 (+8.08) | 7.21 (+5.47) | 0.87 (+0.22) | 0.54 (+0.16) |
| W26 | final | flux | 3.21 (-0.74) | 4.10 (-2.29) | 6.06 (-1.86) | 6.98 (+0.94) |
| W26 | final | heating rate | 9.24 (+8.05) | 6.00 (+3.14) | 0.94 (-0.41) | 0.43 (+0.00) |
| CP26 | published | flux | 7.30 (-5.11) | 8.88 (-7.46) | 10.86 (-9.64) | 15.51 (+3.05) |
| CP26 | published | heating rate | 9.24 (+8.06) | 7.14 (+5.37) | 0.81 (+0.05) | 0.58 (-0.25) |
| CP26 | final | flux | 2.93 (-0.24) | 3.73 (-2.06) | 5.87 (-2.49) | 6.13 (+0.97) |
| CP26 | final | heating rate | 9.26 (+8.07) | 6.25 (+3.91) | 0.93 (-0.26) | 0.38 (-0.02) |

Share of the squared heating-rate error (the heating term of the loss) that comes from above 10 hPa, where the datasets have this share of their levels (ckdmip 39 %, rfmip 23 %, rce 34 %):

- W26 published: ckdmip 99 %, rfmip 96 %, rce 100 %
- W26 final: ckdmip 99 %, rfmip 98 %, rce 97 %
- CP26 published: ckdmip 99 %, rfmip 96 %, rce 99 %
- CP26 final: ckdmip 99 %, rfmip 98 %, rce 98 %

## Parameters at a search bound

Each parameter that ended at a bound is moved past it in steps of 0.5 % of the search range (up to 10 %), with the other parameters unchanged. The table gives the lowest test C_paper found.

| set | parameter | bound | test C_paper at the bound | lowest past the bound | at |
|---|---|---|---|---|---|
| CP26 | log10_kappa0_h2o-rot | upper, 4 | 6.6417 | 6.6214 (-0.31 %) | 4.06 (κ0 = 1.15e+04) |
| CP26 | log10_kappa0_h2o-cont | lower, -2 | 6.6417 | none lower: C_paper rises past the bound | |

## Spread between seeds, W26

| run | evaluations | train loss | test C_paper | ν0 h2o-rot | κ0 h2o-rot |
|---|---|---|---|---|---|
| `W26_multistart_s0_r6.67_lam0_fixed-nu0_co2-nu0_h2o-vr_b15000` | 15016 | 6.4273 | 6.5219 | 123.75 | 8889 |
| `W26_multistart_s3_r6.67_lam0_fixed-nu0_co2-nu0_h2o-vr_b15000` | 15104 | 6.4273 | 6.5220 | 123.75 | 8890 |
| `W26_multistart_s4_r6.67_lam0_fixed-nu0_co2-nu0_h2o-vr_b15000` | 15192 | 6.4274 | 6.5214 | 123.75 | 8820 |
| `W26_multistart_s1_r6.67_lam0_fixed-nu0_co2-nu0_h2o-vr_b15000` | 15008 | 6.5037 | 6.6017 | 50.00 | 1e+04 |
| `W26_multistart_s2_r6.67_lam0_fixed-nu0_co2-nu0_h2o-vr_b15000` | 15008 | 6.5037 | 6.6017 | 50.00 | 1e+04 |

## Spread between seeds, CP26

| run | evaluations | train loss | test C_paper | ν0 h2o-rot | κ0 h2o-rot |
|---|---|---|---|---|---|
| `CP26_multistart_s4_r6.67_lam0_fixed-nu0_co2-nu0_h2o-vr_b15000` | 15015 | 6.5322 | 6.6417 | 123.75 | 1e+04 |
| `CP26_multistart_s0_r6.67_lam0_fixed-nu0_co2-nu0_h2o-vr_b15000` | 15059 | 6.5344 | 6.6482 | 123.75 | 1e+04 |
| `CP26_multistart_s1_r6.67_lam0_fixed-nu0_co2-nu0_h2o-vr_b15000` | 15015 | 6.5344 | 6.6482 | 123.75 | 1e+04 |
| `CP26_multistart_s2_r6.67_lam0_fixed-nu0_co2-nu0_h2o-vr_b15000` | 15004 | 6.5344 | 6.6482 | 123.75 | 1e+04 |
| `CP26_multistart_s3_r6.67_lam0_fixed-nu0_co2-nu0_h2o-vr_b15000` | 15004 | 6.5350 | 6.6472 | 123.75 | 1e+04 |
