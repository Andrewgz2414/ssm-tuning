# optimizers: 12 runs, ranked by train C_paper within each set

Test scores on the held-out profiles; RMSE units: flux and forcing W m-2, heating K day-1.

| set | final_run | ratio | co2_share | lambda | nfev | train_C_paper | test_C_paper | test_flux | test_heating | test_forcing_co2 | nu0_co2 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| W26 | multistart | 6.667 | 0.4651 | 0 | 5020 | 5.834 | 5.776 | 5.487 | 3.824 | 1.129 | 624.3 |
| W26 | cmaes | 6.667 | 0.4651 | 0 | 5010 | 5.869 | 5.819 | 5.393 | 3.86 | 1.15 | 734.7 |
| W26 | local | 6.667 | 0.4651 | 0 | 1120 | 5.97 | 5.914 | 4.469 | 4.02 | 1.224 | 660.7 |
| W26 | cmaes | 6.667 | 0.4651 | 0 | 5020 | 6.38 | 6.399 | 3.407 | 3.966 | 1.922 | 702 |
| W26 | powell | 6.667 | 0.4651 | 0 | 2783 | 6.415 | 6.297 | 4.058 | 4.34 | 1.348 | 691.7 |
| W26 | cmaes | 6.667 | 0.4651 | 0 | 5010 | 6.529 | 6.572 | 3.346 | 3.89 | 2.18 | 723.6 |
| CP26 | local | 6.667 | 0.4651 | 0 | 3874 | 5.957 | 5.922 | 4.944 | 3.934 | 1.247 | 660.8 |
| CP26 | multistart | 6.667 | 0.4651 | 0 | 5005 | 5.957 | 5.922 | 4.944 | 3.934 | 1.247 | 660.8 |
| CP26 | powell | 6.667 | 0.4651 | 0 | 3281 | 6.248 | 6.107 | 5.182 | 4.239 | 1.091 | 625.2 |
| CP26 | cmaes | 6.667 | 0.4651 | 0 | 5005 | 6.287 | 6.199 | 3.545 | 4.385 | 1.282 | 691.7 |
| CP26 | cmaes | 6.667 | 0.4651 | 0 | 5005 | 6.635 | 6.583 | 3.924 | 4.04 | 1.955 | 628 |
| CP26 | cmaes | 6.667 | 0.4651 | 0 | 5005 | 7.104 | 6.921 | 6.09 | 4.062 | 1.946 | 652.7 |

W26: best train C_paper 5.8335 (W26_multistart_s0_f1_1_b5000), test C_paper 5.7759 vs 12.7038 for the default triangles.

CP26: best train C_paper 5.9572 (CP26_local_s0_f1_1_b5000), test C_paper 5.9222 vs 13.5329 for the default triangles.
