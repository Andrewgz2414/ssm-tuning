# fixed_nu0_co2: 12 runs, ranked by train C_paper within each set

Test scores on the held-out profiles; RMSE units: flux and forcing W m-2, heating K day-1.

| set | final_run | ratio | co2_share | lambda | fixed | nfev | train_C_paper | test_C_paper | test_flux | test_heating | test_forcing_co2 | nu0_co2 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| W26 | multistart | 13.33 | 0.3175 | 0 | nu0_co2 | 5022 | 6.388 | 6.475 | 5.658 | 3.819 | 1.808 | 667 |
| W26 | multistart | 26.67 | 0.1942 | 0 | nu0_co2 | 5004 | 6.402 | 6.483 | 5.779 | 3.812 | 1.804 | 667 |
| W26 | multistart | 6.667 | 0.4651 | 0 | nu0_co2 | 5076 | 6.415 | 6.509 | 5.665 | 3.843 | 1.815 | 667 |
| W26 | multistart | 3.333 | 0.6061 | 0 | nu0_co2 | 5004 | 6.423 | 6.521 | 5.53 | 3.869 | 1.823 | 667 |
| W26 | multistart | 1.667 | 0.7143 | 0 | nu0_co2 | 5004 | 6.777 | 6.864 | 4.238 | 4.419 | 1.809 | 667 |
| W26 | multistart | 0.8333 | 0.7843 | 0 | nu0_co2 | 5004 | 6.797 | 6.87 | 4.015 | 4.47 | 1.797 | 667 |
| CP26 | multistart | 13.33 | 0.3175 | 0 | nu0_co2 | 2520 | 6.512 | 6.623 | 5.023 | 3.98 | 1.889 | 667.5 |
| CP26 | multistart | 6.667 | 0.4651 | 0 | nu0_co2 | 5016 | 6.512 | 6.623 | 5.023 | 3.98 | 1.889 | 667.5 |
| CP26 | multistart | 26.67 | 0.1942 | 0 | nu0_co2 | 2508 | 6.512 | 6.623 | 5.023 | 3.98 | 1.889 | 667.5 |
| CP26 | multistart | 3.333 | 0.6061 | 0 | nu0_co2 | 2520 | 6.512 | 6.624 | 5.02 | 3.981 | 1.89 | 667.5 |
| CP26 | multistart | 0.8333 | 0.7843 | 0 | nu0_co2 | 2508 | 6.806 | 6.906 | 3.611 | 4.476 | 1.888 | 667.5 |
| CP26 | multistart | 1.667 | 0.7143 | 0 | nu0_co2 | 2508 | 6.833 | 6.931 | 3.795 | 4.469 | 1.893 | 667.5 |

W26: best train C_paper 6.3878 (W26_multistart_s0_f1_2_b5000), test C_paper 6.4752 vs 12.7038 for the default triangles.

CP26: best train C_paper 6.5117 (CP26_multistart_s0_f1_2_b2500), test C_paper 6.6230 vs 13.5329 for the default triangles.
