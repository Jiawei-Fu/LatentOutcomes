# Independent statistical and implementation review

Reviewed the new regression GMM helper independently of its implementation,
including its input path in `R/gmm.R`, SEM bridge construction, and the older
local regression implementations. This review addresses the new second-stage
regression feature; historical package validation remains separate.

## Estimand and moments

Let D contain the regressors selected by `mod`, including an intercept unless
removed. The target is beta = E[DD']^{-1} E[D eta]. Its equality to the
benchmark projection additionally requires E[D(Y1 - eta)] = 0. The bridge
condition alone does not establish that benchmark-to-latent link.

For each auxiliary, let u_j = Y1 - phi_j and choose the vector instrument
representer q_j satisfying E[P_j q_j'] = E[P_j D']. With valid conditional
bridge moments given W_j and all regressors measurable in W_j, the moments

```
g_0(beta) = D (Y1 - D' beta)
g_j(beta) = g_0(beta) + (q_j - D) u_j
```

are valid and locally insensitive to bridge coefficient estimation. For SEM
bridges the loading and intercept derivatives lie within the affine bridge
span, so the same balance accounts for their first-order estimation effect.
Cross-fitting, identification, moment existence, score consistency and the
bridge/representer product-rate conditions remain necessary. The formula
does not itself impose causal identification or turn every coefficient into
an average treatment effect.

## Efficient GMM and covariance

Writing delta_j = (q_j - D) u_j transforms the moment stack into a baseline
block and zero-derivative contrast blocks. Their efficient combination is

```
B = Cov(g_0, delta) Var(delta)^{-1}
beta_hat = Q_hat^{-1} mean(D Y1 - B delta)
```

after removing algebraically redundant contrast directions. This equals
full efficient stacked GMM in the regular case. The final influence uses
Q_hat^{-1} [D(Y1 - D' beta_hat) - B delta], which includes estimation of the
regressor Gram matrix. Simply taking the variance of fitted calibrated
outcomes multiplied by an estimated inverse Gram matrix would omit that
first-order contribution; the implementation does not do this.

The code forms HC0 covariance or covariance from cluster sums of the centered
full influence. CR1 multiplies by G/(G-1), and cluster intervals use t(G-1).
Identity weighting corresponds to equal weighting of the original outcome
moment blocks, rather than identity weighting after the contrast transform.

## Finding corrected during review

Repeated intercept moments are exactly redundant. More generally, saturated
finite instrument designs can make nonconstant representers exactly equal
to regressors. Solver roundoff initially left tiny nonzero contrasts, and
normalizing those contrasts could amplify numerical noise. The implementation
now screens numerical-zero contrasts against the corresponding regressor
residual scale before normalization. The saturated-instrument audit verifies
that the corrected implementation returns benchmark OLS and HC0 exactly up
to floating-point error.

Remaining contrast dependencies are compressed with reported rank and
tolerance diagnostics. The covariance of retained contrasts must pass the
ordinary positive-definiteness and conditioning checks; cluster-induced rank
failure is not silently treated as an algebraic identity.

## Review outcome and limits

The independently checked equations, control-variate representation, final
sandwich covariance, and cluster aggregation are consistent. Independent
algebra tests passed and all 240 prespecified Monte Carlo fits succeeded.
The bounded experiment supports reasonable treatment-coefficient behavior
for its correctly specified single-factor DGP, while showing conservative
intercept coverage in that run. It does not establish general finite-sample
coverage, nonlinear-sieve approximation rates, or scientific validity of the
measurement and conditioning assumptions. See `REPORT.md` for every
coefficient and Monte Carlo uncertainty.
