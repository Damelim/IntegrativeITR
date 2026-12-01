# Integrative policy learning: simulation code

R code for the simulation study (Section 5 and Appendix A) of
*Minimax Rates for Integrative Policy Learning under Structured Confounding: How Much Do Observational Outcomes Help?*

Each condition is run by its own script, `<setting>/<condition>/run.R`. Results are written to the `output/` folder next to that script. No results are included in the repository.

## Requirements

```r
install.packages(c("Rcpp", "randomForest"))
```

Rcpp needs a C++ compiler (on macOS: `xcode-select --install`).

## Running a condition

The file `setup.R` at the repository root holds the settings shared by all conditions:

```r
replications <- 1        # number of seeds; the paper uses 50
start_seed <- 1001       # the paper uses seeds 1001, ..., 1050
cores <- 2               # parallel optimizer starts within one fit
methods <- c("WY", "Target", "Pooled", "Wu2020", "IP", "CC", "CC_DRGO")
output_folder <- "output"
```

Then, from the repository root,

```bash
Rscript setting1/baseline/run.R
```

or, in R, `source("setting1/baseline/run.R")`. Only the named setting and condition are run. Use `cores <- 1` in RStudio.

## Data-generating process

Covariates $X=(x_1,x_2)$ lie in $[-1,1]^2$ and $r=x_1^2+x_2^2$. Target covariates are uniform; RCT covariates have density proportional to $\exp(-a r)$. Independently of $X$, $U=\pm1$ with probability $1/2$ each. In the target sample $A=\mathbf 1\{U=1\}$; in the RCT $A\sim\mathrm{Bernoulli}(1/2)$. With $S=1$ for the RCT,

$$
Y=x_1+x_2+(A-1/2)\tau(X)+(1-S)\,U c(X)/2+\varepsilon,\qquad \varepsilon\sim N\{0,(1/3)^2\},
$$

$$
\tau(x)=K\,(r-0.2)(r-0.65)(r-1.2)\,\{1+0.8\,T_3(r-1)\},\qquad T_3(t)=4t^3-3t,
$$

where $K=10.581$ sets the interquartile range of $\tau$ to 1 on a $601\times601$ grid. The factor in braces lies in $[0.2,1.8]$, so the optimal rule $\mathbf 1\{\tau>0\}$ is given by the three circles $r=0.2,0.65,1.2$, while $\tau$ is a polynomial of degree 12.

| Setting | $c(x)$ |
|---|---|
| `setting1` | $2$ |
| `setting2` | $2+x_1-x_2+x_1^2-x_2^2$ |

$B_j$ denotes the products of normalized Legendre polynomials of total degree at most $j$, with dimension $(j+1)(j+2)/2$. The policy basis is $b$, the treatment-effect basis is $b_\tau$, and the confounding basis is $b_c$ (`b`, `p`, and `z` in the code). The outcome regressions $\mu_s$ and $m_{s,a}$ use $b_\tau$.

## Conditions

The baseline is $(n_0,n_1)=(8000,1200)$, $a=0.75$, $b=B_6$, $b_\tau=B_{12}$, and $b_c=B_0$ (Setting 1) or $B_2$ (Setting 2), so $(d_{\mathcal D},d_\tau,d_c)=(28,91,1)$ or $(28,91,6)$. Every other condition changes one component.

| Condition | Change | Paper |
|---|---|---|
| `baseline` | none | Table 2 |
| `target_large` | $n_0=16000$ | Table 2 |
| `trial_large` | $n_1=2400$ | Table 2 |
| `no_shift` | $a=0$ | Table 2 |
| `strong_shift` | $a=2$ | Table 2 |
| `tau_underfit` | $b_\tau=B_6$, so $\tau\notin\mathrm{span}(b_\tau)$ | Table 2 |
| `c_full` | $b_c=B_6$ ($d_c=28$) | Table 2 |
| `policy_full` | $b=B_7$ ($d_{\mathcal D}=36$) | Table 2 |
| `tau_underfit_B4` | $b_\tau=B_4$ | Appendix A |
| `c_B1`, ..., `c_B4` | $b_c=B_1,\dots,B_4$; in Setting 2, $B_1$ does not contain $c$ | Appendix A |
| `trial_400`, `trial_800`, `trial_1600` | $n_1=400$, $800$, $1600$ | Appendix A |

`setting2/c_B2` is not included, because it equals the Setting 2 baseline.

## Methods

| Code | Learner |
|---|---|
| `WY` | RCT-only learner; the RCT signal is weighted by the density ratio to the target |
| `Target` | Target-only augmented signal, ignoring confounding |
| `Pooled` | Pooled RCT and target augmented signal, ignoring confounding |
| `Wu2020` | Random-forest features learned in the target sample, calibrated with RCT outcomes |
| `IP` | Integrative plug-in learner |
| `CC` | Confounding-corrected learner |
| `CC_DRGO` | CC-DR, the confounding-corrected learner with the doubly robust estimate of $\theta_c$ |

All learners use five-fold cross-fitting and the same difference-of-convex algorithm with 11 initial values (Section 5.1 of the paper).

## Output

`<setting>/<condition>/output/` contains

| File | Content |
|---|---|
| `summary.csv` | Mean regret and its Monte Carlo standard error for each method |
| `regret.csv` | Regret for each method and seed |
| `paired_comparisons.csv` | Mean and standard error of same-seed differences between methods |
| `decision_boundary.png` | Fitted rules for the first seed |
| `settings.csv`, `session.txt` | Condition settings and R session |

Regret is computed on $10^5$ independent target covariates,
$\widehat{\mathcal R}(\widehat d)=10^{-5}\sum_{i}|\tau(X_i)|\,\mathbf 1\{\widehat d(X_i)\neq\mathbf 1[\tau(X_i)>0]\}$.

Running the same condition again reuses completed fits stored in `output/checkpoint.rds`. Increasing `replications` adds the remaining seeds. If the code or settings change, the run stops instead of mixing results; choose a new `output_folder` in that case.

## Reproducing the paper

Set `replications <- 50` and run every `run.R`. With 50 seeds, each condition takes 350 fits. Numerical results can differ slightly across platforms (R version, compiler, linear algebra library).
