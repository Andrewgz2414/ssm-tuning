# f1_sweep: 11 runs, ranked by train C_paper within each set

Test scores on the held-out profiles; RMSE units: flux and forcing W m-2, heating K day-1.

| set | final_run | ratio | co2_share | lambda | nfev | train_C_paper | test_C_paper | test_flux | test_heating | test_forcing_co2 | nu0_co2 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| W26 | multistart | 3.333 | 0.6061 | 0 | 5010 | 5.875 | 5.816 | 5.122 | 3.956 | 1.092 | 623.8 |
| W26 | multistart | 13.33 | 0.3175 | 0 | 5020 | 5.904 | 5.73 | 5.552 | 3.71 | 1.187 | 626.5 |
| W26 | multistart | 26.67 | 0.1942 | 0 | 5010 | 6.069 | 5.871 | 5.908 | 3.544 | 1.44 | 627.8 |
| W26 | multistart | 1.667 | 0.7143 | 0 | 5020 | 6.104 | 6.039 | 4.652 | 4.231 | 1.11 | 624 |
| W26 | multistart | 0.8333 | 0.7843 | 0 | 5010 | 6.157 | 6.1 | 4.579 | 4.296 | 1.117 | 623.8 |
| CP26 | multistart | 6.667 | 0.4651 | 0 | 2509 | 5.849 | 5.727 | 4.803 | 3.857 | 1.149 | 727.8 |
| CP26 | multistart | 3.333 | 0.6061 | 0 | 2509 | 5.884 | 5.808 | 4.863 | 3.901 | 1.178 | 728.8 |
| CP26 | multistart | 13.33 | 0.3175 | 0 | 2509 | 5.937 | 5.782 | 5.1 | 3.589 | 1.427 | 724.7 |
| CP26 | multistart | 1.667 | 0.7143 | 0 | 2509 | 6.208 | 6.159 | 3.369 | 4.408 | 1.246 | 661 |
| CP26 | multistart | 0.8333 | 0.7843 | 0 | 2509 | 6.211 | 6.162 | 3.354 | 4.412 | 1.247 | 661 |
| CP26 | multistart | 26.67 | 0.1942 | 0 | 2509 | 6.317 | 6.197 | 5.905 | 3.732 | 1.579 | 658.7 |

W26: best train C_paper 5.8749 (W26_multistart_s0_f1_0.5_b5000), test C_paper 5.8159 vs 12.7038 for the default triangles.

CP26: best train C_paper 5.8488 (CP26_multistart_s0_f1_1_b2500), test C_paper 5.7270 vs 13.5329 for the default triangles.
