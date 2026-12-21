# The hard constraint as the limit of a quadratic penalty

The hard constraint fixes two band centres at their published values. The soft constraint lets them move
and adds a quadratic penalty to the loss. As $\lambda\to\infty$, every global minimizer of the soft
problem approaches the set of hard minimizers.

## Proof

Write $x=(\nu,y)\in X=V\times Y$. In the W26 example, $\nu$ contains the CO2 and H2O vib-rot band centres,
in that order. The H2O rotational centre stays fixed, and $y$ contains the three pairs
$(\ell_j,\log_{10}\kappa_{0,j})$. The [parameter bounds](../../src/ssm_tuning/tune.py) give a compact box $X$.
In $\mathrm{cm}^{-1}$, the centre bounds, published values and penalty scale are

$$
V=[590,745]\times[1400,1800],\qquad
\nu^\star=(667,1600)\in V,\qquad \sigma=36.875.
$$

Assume the [weighted RMSE loss](../../src/ssm_tuning/loss.py)
$C:X\to[0,\infty)$ is continuous. Define the hard feasible set, minimum and solution set by

$$
H=\lbrace \nu^\star\rbrace\times Y,\qquad
C_{\mathrm{hard}}=\min_{x\in H} C(x),\qquad
S=\lbrace x\in H:C(x)=C_{\mathrm{hard}}\rbrace.
$$

For each $\lambda\gt 0$, choose any global minimizer $x_\lambda=(\nu_\lambda,y_\lambda)$ of the soft problem

$$
F_\lambda(x)=C(x)+\lambda D(x),\qquad
D(x)=\frac{\lVert \nu-\nu^\star\rVert_2^2}{\sigma^2},\qquad
x_\lambda\in\operatorname*{argmin}_{x\in X} F_\lambda(x).
$$

Both minima exist by continuity and compactness. Write
$\operatorname{dist}(x,S)=\min_{s\in S}\lVert x-s\rVert_2$ for the distance to the compact set $S$.

**Theorem.** For every such choice of $x_\lambda$, as $\lambda\to\infty$,

$$
\operatorname{dist}(x_\lambda,S)\to 0,\qquad
C(x_\lambda)\to C_{\mathrm{hard}},\qquad
F_\lambda(x_\lambda)\to C_{\mathrm{hard}}.
$$

If $S=\lbrace x^\star\rbrace$, then $x_\lambda\to x^\star$. With several hard minimizers,
the free parameters $y_\lambda$ need not converge to a single point. The loss need not be convex or differentiable.

**1. Bound the band-centre shifts.** For any $x_h\in S$, global optimality and $D(x_h)=0$ give

$$
C(x_\lambda)+\lambda D(x_\lambda)
=F_\lambda(x_\lambda)\le F_\lambda(x_h)=C_{\mathrm{hard}}. \tag{1}
$$

Let $r_\lambda=\lVert\nu_\lambda-\nu^\star\rVert_2$. Since $C\ge 0$, (1) implies

$$
|\nu_{\lambda,i}-\nu_i^\star|
\le r_\lambda
\le \sigma\sqrt{\frac{C_{\mathrm{hard}}}{\lambda}}
\longrightarrow 0,\qquad i=1,2. \tag{2}
$$

**2. Recover the hard minimum.** Holding $y_\lambda$ fixed, reset the two centres to obtain
$\widehat x_\lambda=(\nu^\star,y_\lambda)\in H$. By (1) and the definition of $C_{\mathrm{hard}}$,

$$
0\le \lambda D(x_\lambda)
\le C_{\mathrm{hard}}-C(x_\lambda)
\le C(\widehat x_\lambda)-C(x_\lambda). \tag{3}
$$

The last difference tends to zero because $C$ is uniformly continuous on the compact set $X$ and
$\lVert \widehat x_\lambda-x_\lambda\rVert_2=r_\lambda\to 0$. Hence $C(x_\lambda)\to C_{\mathrm{hard}}$
and $\lambda D(x_\lambda)\to 0$, so $F_\lambda(x_\lambda)\to C_{\mathrm{hard}}$ as well.

**3. Identify the limiting solutions.** Suppose there exist $\varepsilon\gt 0$ and $\lambda_n\to\infty$
with $\operatorname{dist}(x_{\lambda_n},S)\ge\varepsilon$. By compactness, a subsequence
$x_{\lambda_{n_k}}$ converges to some $\bar x\in X$. By (2), $\bar x\in H$, and by continuity,

$$
C(\bar x)=\lim_{k\to\infty}C(x_{\lambda_{n_k}})=C_{\mathrm{hard}}.
$$

Thus $\bar x\in S$, contradicting

$$
0\lt \varepsilon\le\operatorname{dist}(x_{\lambda_{n_k}},S)
\le\lVert x_{\lambda_{n_k}}-\bar x\rVert_2\longrightarrow 0.
$$

If $S=\lbrace x^\star\rbrace$, the distance is exactly $\lVert x_\lambda-x^\star\rVert_2$. $\square$

### A sharper bound under a Lipschitz assumption

**Corollary.** Suppose in addition that the loss is uniformly Lipschitz in the band centres, so that
for some $L\ge 0$ and all $\nu,\nu'\in V$, $y\in Y$,

$$
|C(\nu,y)-C(\nu',y)|\le L\lVert \nu-\nu'\rVert_2.
$$

Then (3) gives

$$
\frac{\lambda}{\sigma^2}r_\lambda^2
\le C_{\mathrm{hard}}-C(x_\lambda)\le Lr_\lambda.
$$

If $r_\lambda\gt 0$, divide by $r_\lambda$ and substitute the resulting bound back into the inequality.
The same bounds hold immediately when $r_\lambda=0$. Thus

$$
r_\lambda\le\frac{L\sigma^2}{\lambda},\qquad
0\le C_{\mathrm{hard}}-C(x_\lambda)\le\frac{L^2\sigma^2}{\lambda}.
$$

This gives an $O(\lambda^{-1})$ upper bound for both quantities under the extra assumption.
Without that assumption, (2) still gives a bound for each finite $\lambda$, and $\lambda D(x_\lambda)\to 0$
implies $\sqrt{\lambda}r_\lambda\to 0$.

## Numerical check

```bash
python examples/soft_equals_hard/soft_equals_hard.py
```

The script uses W26 on the small RCE dataset and takes about 15 minutes on a laptop. It runs the hard fit
and seven soft fits with $\lambda=10^k$ for $k=0,\ldots,6$. Every soft run starts with the two centres
shifted by $(-5,+5)~\mathrm{cm}^{-1}$ from their published values.

![Soft constraint against hard constraint](soft_equals_hard.png)

Panel A compares the shifts with the bound in (2), using the best hard loss found. Panel B compares the
estimated unpenalized loss gap $C_{\mathrm{hard}}-C(x_\lambda)$ with a dotted $1/\lambda$ line.

- For $\lambda=1$ through $10^4$, both shifts and the gap decrease roughly as $1/\lambda$.
  Over these runs, the gap multiplied by $\lambda$ stays between $3.06\times10^{-4}$ and $3.15\times10^{-4}$.
- The shifts stay well below the dashed bound. At $\lambda=10^5$ and $10^6$, the loss gap is already
  below $10^{-8}$, so the apparent rate is sensitive to numerical tolerances.

The numbers are in [`soft_equals_hard.csv`](soft_equals_hard.csv).

## Two practical points

- **Use `--constraint hard` to fix the centres.** In a test of `run_tuning.py` with $\lambda=10^6$, the optimizer
  stalled at $C=3.04$, while the hard run from the same start reached $2.58$. This example rescales the centres
  as $z=\sqrt{\lambda}(\nu-\nu^\star)/\sigma$, so the penalty is $\lVert z\rVert_2^2$ for every $\lambda$.
- **Check the objective against a feasible point.** The script keeps the best of six L-BFGS-B runs for each problem.
  Every hard candidate has zero penalty. If the best soft objective exceeds the loss of any hard candidate,
  the soft runs missed the global minimum. Passing this check does not certify global optimality.
