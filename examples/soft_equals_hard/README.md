# An infinitely strong soft constraint is the hard constraint

- **Hard:** minimize C with the CO2 and H2O vib-rot ν0 held at their published values ν*.
- **Soft:** minimize C + λD, where D = Σ ((ν0 − ν*)/σ)² and both ν0 can move.

Claim: as λ → ∞, the soft solution becomes the hard solution.

## Proof

Write C_hard for the lowest loss of the hard problem. For each λ, let x_λ be the parameters with the lowest C + λD.

1. **Soft never costs more than hard.** The hard solution is also allowed in the soft problem, and there D = 0. So
   C(x_λ) + λD(x_λ) ≤ C_hard.
2. **ν0 is forced to the published value.** C is a sum of RMSEs, so C ≥ 0. Step 1 then gives D(x_λ) ≤ C_hard/λ, so
   each ν0 is at most σ√(C_hard/λ) away from ν*. This goes to 0 as λ → ∞.
3. **The loss becomes the hard loss.** The parameters stay inside finite bounds and C is continuous, so as λ → ∞ the
   x_λ accumulate at one or more limit points. By step 2, every limit point has ν0 = ν*, so it is allowed in the hard
   problem and its loss is at least C_hard. By step 1 its loss is at most C_hard. So it equals C_hard, and the limit
   point solves the hard problem. ∎

If the hard problem has a single best solution, l and κ0 also converge to their hard values. For any finite λ the two
problems still differ slightly; they are equal only in the limit.

## Numerical check

```bash
python examples/soft_equals_hard/soft_equals_hard.py
```

This solves the hard problem and the soft problem for λ = 1 to 10⁶ (W26 on the small RCE dataset, about 15 minutes on
a laptop, no cluster needed). Every soft run starts with both ν0 moved 5 cm⁻¹ away from the published values.

![Soft constraint against hard constraint](soft_equals_hard.png)

Panel A shows the distance of each ν0 from its published value, with the limit from step 2 as a dashed line. Panel B shows
the loss gap C_hard − C_soft, with a dotted 1/λ line for comparison.

- Both ν0 shifts and the loss gap shrink in proportion to 1/λ. The gap follows the 1/λ line so closely that the two
  lines overlap.
- The shifts stay far below the limit from step 2.
- The CO2 shift leaves its straight line from λ = 10⁵, and the gap falls below the 1/λ line at λ = 10⁶. This is the
  optimizer's tolerance: there the two losses agree to better than 10⁻⁸.

The numbers are in `soft_equals_hard.csv`.

## Two practical points

- **Use `--constraint hard`, not a huge λ.** In `run_tuning.py` a very large λ makes the problem so stiff that the
  optimizer stalls: in a test with λ = 10⁶ it stopped at C = 3.04, while the hard run from the same start reached
  2.58. This script avoids that by tuning z = √λ (ν0 − ν*)/σ, which turns the penalty into Σz² for every λ.
- **Compare the lowest minimum, not just any minimum.** The proof is about the best solution of each problem, and C
  has several local minima. The script solves every problem from the same six starts, keeps the best, and reports any
  λ where step 1 fails, which would mean that no start found the soft minimum.
