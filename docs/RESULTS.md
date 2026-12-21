# What the tuning runs show

This page summarizes the ~140 runs in [`results/`](../results). `bash analysis/make_results.sh` rebuilds every table
and figure from the shipped files. The one statement marked † comes from evaluation logs that are not shipped.

The setup is the one in the [README](../README.md#the-loss): SSM triangles tuned against RRTMGP LW_G256 on CKDMIP,
RFMIP and RCE, with a 50/50 split by profile and multistart L-BFGS-B from the published triangles unless stated. Runs
with different weights are compared by **C_paper**, the cost at the paper's weights (0.15, 1, 1). Runs are chosen on
the training profiles and reported on the test profiles. RMSE units: flux and forcing W m⁻², heating rate K day⁻¹.

## 1. The published triangles

| | test C_paper | flux RMSE | heating RMSE | 8xCO2 forcing RMSE |
|---|---|---|---|---|
| W26 | 12.70 | 33.8 | 4.49 | 3.15 |
| CP26 | 13.53 | 12.3 | 4.46 | 7.22 |

W26 has a large flux error and CP26 a large CO2 forcing error. Both have a heating-rate error of about 4.5 K day⁻¹,
and 96–100 % of its squared error comes from levels above 10 hPa, where the SSM cools too little
([errors by pressure](../results/final/final_parameters.md#errors-by-pressure)).

## 2. Optimizer comparison (`results/optimizers/`, paper weights, 5000 evaluations)

| set | multistart L-BFGS-B | L-BFGS-B | Powell | CMA-ES (3 seeds) |
|---|---|---|---|---|
| W26, train / test C_paper | **5.834 / 5.776** | 5.970 / 5.914 | 6.415 / 6.297 | 5.869-6.529 / 5.819-6.572 |
| CP26, train / test C_paper | **5.957 / 5.922** | 5.957 / 5.922 | 6.248 / 6.107 | 6.287-7.104 / 6.199-6.921 |

Multistart L-BFGS-B is the only method within 1 % of the best training loss for both sets, so every later campaign
uses it. CMA-ES depends strongly on its seed, and Powell stops early in worse minima. Tuning halves the cost (12.7 →
5.8 for W26).

The six runs per set end in at least four different minima. They differ mainly in the CO2 band centre ν0: about 625,
661, 692-702 and 724-735 cm⁻¹. The loss peaks wherever ν0 sits on a point of the SSM's 41-point spectral grid
(73.75 cm⁻¹ apart) and has a minimum on either side. This makes the loss multimodal in ν0.

## 3. Heating against flux: the weight ratio f1/f0

More weight on the heating rate, relative to the flux, lowers the heating-rate error and raises the flux error. Three
campaigns show this, each with a different design of the weights:

- **`f1_sweep/`** (f0 = 0.15, f2 = 1, f1 = 0.125-4). From f1 = 0.125 to 4, W26's test heating RMSE falls from 4.30 to
  3.54 and its flux RMSE rises from 4.58 to 5.91, all in one ν0 basin (≈ 624 cm⁻¹). CP26 jumps between basins.
  Warm-started from its f1 = 0.5 solution, it finds the 725-729 cm⁻¹ basin. At the paper weights that gives train /
  test C_paper 5.849 / 5.727, the best CP26 result at those weights.
- **`weight_grid/`** (raw f0 ∈ {0.05, 0.15, 0.5} × f1 ∈ {0.25 … 4}, f2 = 1). Flux and heating RMSE are anticorrelated
  over the 15 runs per set (r = −0.83 for W26, −0.80 for CP26). The best pairs by train C_paper are W26 (0.15, 1),
  5.843 / 5.749, and CP26 (0.05, 1), 5.952 / 5.812.
- **`ratio_sweep/`** (f0 + f1 + f2 = 1, CO2 share 0.465, f1/f0 = 0.5-53.3, 15 000 evaluations). With ν0 free (λ = 0)
  the trade-off is tightest: r = −0.95 for W26 and −0.92 for CP26 over 8 ratios. From f1/f0 = 0.5 to 26.7, W26 moves
  from flux 3.7 / heating 4.36 to flux 6.3 / heating 3.71.

![Test flux RMSE against test heating RMSE in the ratio sweep, λ = 0](../results/ratio_sweep/figures/tradeoff_rmse_flux_vs_heating_lam0.png)

The solution moves in **steps** as the ratio changes. The points off the trend sit in a different CO2 ν0 basin (bottom
row of the next figure). The heating-rate error changes much less than the flux error. Most of it comes from above
10 hPa, where the tuning barely changes it (section 1), and that likely limits what any weighting can do. The best runs
by train C_paper are W26 at f1/f0 = 26.7 (test C_paper 5.712) and CP26 at 13.3 (5.716), both with ν0 free.

![Test errors, C_paper and CO2 ν0 against f1/f0, one line per ν0 penalty λ](../results/ratio_sweep/figures/vs_ratio.png)

## 4. Band centres held near their published values

**Hard constraint on CO2 ν0 (`fixed_nu0_co2/`).** Holding CO2 ν0 at its default raises the training C_paper by
10-11 % at the paper weights (W26 6.415, CP26 6.512; test 6.509 and 6.623). Almost all of the extra cost is CO2
forcing error: test RMSE 1.8-1.9 against 1.1-1.2 with ν0 free. The CP26 runs at f1 = 0.5, 2 and 4 find no point
better than their warm start, so their rows in the summary are nearly identical: the optimizer stalls.

**Soft penalty (`ratio_sweep/`, λ > 0).** Any λ ≥ 0.1 holds CO2 ν0 at 654-662 cm⁻¹ (mostly ≈ 661) and H2O vib-rot ν0
at its default, at every ratio. The final penalty is tiny (P = 0.002-0.036), so λ = 0.1, 0.3 and 1 give nearly the
same answers: the penalty acts as a basin selector. The cost of staying in that basin:

| set | best test C_paper, λ = 0 | best test C_paper, λ > 0 | test CO2 RMSE, λ = 0 | test CO2 RMSE, λ > 0 |
|---|---|---|---|---|
| W26 | 5.712 | 5.914 (+3.5 %) | 1.06-1.22 | 1.21-1.27 |
| CP26 | 5.716 | 5.932 (+3.8 %) | 1.11-1.35 | 1.22-1.33 |

With the penalty, test C_paper is flat (≈ 5.91-5.94) for f1/f0 from 2 to 26.7, and the paper's ratio 6.67 sits in
that flat bottom.

**Final triangles (`final/`): hard constraint on both ν0.** The final round holds the CO2 and the H2O vib-rot ν0 at
their published values (paper weights, 5 seeds per set, 15 000 evaluations each):

| set | train C_paper | test C_paper | test flux | test heating | test CO2 forcing | published, test C_paper |
|---|---|---|---|---|---|---|
| W26 | 6.427 | 6.522 | 5.70 | 3.848 | 1.820 | 12.704 |
| CP26 | 6.532 | 6.642 | 5.13 | 3.979 | 1.893 | 13.533 |

Training C_paper is 10 % (W26) and 12 % (CP26) above the best free run at these weights. Fixing the H2O vib-rot ν0 on
top of the CO2 ν0 costs only 0.2-0.3 %. Three of five W26 seeds and all five CP26 seeds agree within 0.05 %; the other
two W26 seeds stop in a minimum 1.2 % higher. The [README](../README.md#why-the-band-centres-are-fixed) gives the
reasons for the hard constraint. [examples/soft_equals_hard/](../examples/soft_equals_hard/) shows that it is the limit
of the soft penalty for λ → ∞.

## 5. Other error measures (`ratio_sweep/error_metrics.csv`, λ = 0)

The runs minimize RMSE. Scoring them with other measures afterwards (step `metrics` of `analysis/analyze_runs.py`)
shows three things:

- **The heating-rate errors are heavy-tailed.** The heating MAE is only 0.46-0.53 of the heating RMSE; for normal
  errors it would be 0.80.
- **Tuning improves the heating rate much less than the flux.** The MSE skill against the published triangles is
  0.05-0.28 for the heating rate, against 0.96-0.99 (W26) and 0.68-0.94 (CP26) for the flux.
- **Every tuned run has a positive heating-rate bias** (+0.89 to +1.81 K day⁻¹), meaning too little longwave cooling.
  The CO2 forcing bias, by contrast, is almost gone: +2.08 (W26) and +6.39 (CP26) for the published triangles, −0.24 to
  0.00 after tuning.

![Test flux bias against heating bias, λ = 0](../results/ratio_sweep/figures/tradeoff_bias_flux_vs_heating_lam0.png)

## 6. Number of evaluations

![Best training loss so far, paper-weight runs of the ratio sweep](../results/ratio_sweep/figures/history.png)

At the paper weights, the ratio-sweep runs come within 1 % of their final loss after 3 331 (W26) and 4 993 (CP26)
evaluations. In the full logs, 10 of the 64 ratio-sweep runs still improved by more than 0.1 % after 10 000
evaluations.† At the paper ratio with λ = 0, 15 000 evaluations do not beat the 5 000-evaluation grid run (W26 train
C_paper 5.852 vs 5.843), because a different restart sequence finds a different basin. 5 000 evaluations are the
minimum, and runs are best compared by their basin (CO2 ν0) as well as their loss.

## Not done yet

- **CO2 share.** No campaign varies the CO2 weight f2 on its own. A `--co2-share` sweep would separate a heating-CO2
  trade-off from the basin effect.
- **Heating rate above 10 hPa.** The heating term of the loss comes almost entirely from above 10 hPa, where the
  tuning barely changes the error. A heating term limited to lower levels, or weighted by pressure, would let the
  tuning act on the troposphere.
- **Spectral grid.** The tuned values are tied to the SSM's 41-point grid. Tuning on a finer grid (the `nus` argument
  of the SSM's `GasOptics`) would show whether the CO2 basins disappear.
- **Test profiles.** The test profiles come from the same three datasets as the training profiles. Tuning on two
  datasets and testing on the third would be a stricter test.
- **Seeds.** Only the final round has several seeds per setting. In the other campaigns, the basin a run ends in can
  depend on its restart sequence.
- **Reference.** The reference is RRTMGP, not a line-by-line model.
