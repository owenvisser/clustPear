# clustPear

`clustPear` estimates marginal Pearson correlation for paired observations in clustered data with potentially informative cluster and subgroup sizes. It provides three weighting schemes and cluster-sandwich delta-method variance estimates that account for dependence among observations within clusters.

## Weighting methods

Let $(X_{ij},Y_{ij})$ denote observation $j$ in cluster $i$, and let $n_i$ be the observed cluster size. The available weighting schemes are:

| Method | Observation weight | Interpretation |
|:---|:---|:---|
| NW | $w_{ij}=1$ | Each observation receives equal weight. |
| CW | $w_{ij}=1/n_i$ | Each cluster receives equal total weight. |
| OPW | $w_{ij}=1/(N_{iP}n_{iP_{ij}})$ | Each cluster receives equal total weight, distributed equally among its occupied paired categories. |

For OPW, a cutpoint is selected for each of $X$ and $Y$, inducing four possible paired categories. Here, $P_{ij}$ denotes the category of observation $j$ in cluster $i$, $n_{iP_{ij}}$ is the size of that category, and $N_{iP}$ is the number of occupied categories in the cluster for that cutpoint pair.

For a given set of weights, the weighted Pearson correlation is

$$
\widehat{\rho}_w =
\frac{\sum_{i,j}w_{ij}(X_{ij}-\bar X_w)(Y_{ij}-\bar Y_w)}
{\sqrt{\sum_{i,j}w_{ij}(X_{ij}-\bar X_w)^2
\sum_{i,j}w_{ij}(Y_{ij}-\bar Y_w)^2}},
$$

where $\bar X_w$ and $\bar Y_w$ are the weighted means. OPW averages the correlations obtained across the selected cutpoint pairs, rather than averaging the weights before calculating correlation.

Two grid-averaging methods are available for OPW:

- **ER (empirical rank-grid averaging):** uses all $(D_X-1)(D_Y-1)$ paired dichotomizations, where $D_X$ and $D_Y$ are the numbers of distinct observed values.
- **EQ (empirical quantile-grid averaging):** uses a reduced grid selected from the ordered distinct values. With requested group counts `K_X` and `K_Y`, the number of paired dichotomizations is $(\min(K_X,D_X)-1)(\min(K_Y,D_Y)-1)$.

ER and EQ apply only to OPW. NW and CW do not require grid averaging.

## Example

The package includes `simulated_data`, a dataset of 116 paired observations from 20 clusters with informative retention.

```r
library(clustPear)
data(simulated_data)

fit <- clustPear(
  x = simulated_data$X,
  y = simulated_data$Y,
  id = simulated_data$cluster_id,
  weights = c("NW", "CW", "OPW"),
  method = c("ER", "EQ"),
  K_X = 10L,
  K_Y = 10L,
  max_ER = 20000L
)

fit$results
```

Expected output (rounded):

```text
                  NW       CW   OPW_ER   OPW_EQ
Correlation 0.252815 0.322422 0.354030 0.356752
Variance    0.032777 0.019709 0.015142 0.014044
SE          0.181046 0.140389 0.123052 0.118506
```

In this example, ER uses 13,225 paired dichotomizations, whereas EQ uses 81. Both return similar OPW correlation estimates, with considerably fewer computations required by EQ.

The `method` argument accepts `"ER"`, `"EQ"`, or both. If ER exceeds `max_ER` (10,000 by default), the function issues a warning and switches to EQ. Only the estimators actually calculated appear in the results matrix.

Inputs must contain finite paired numeric observations, nonmissing cluster identifiers, at least two clusters, and at least two observations per cluster. Both outcomes must have nonzero variability.

## Returned results

`clustPear()` returns a list with the following components:

| Component | Description |
|:---|:---|
| `results` | Numeric matrix of correlations, variances and standard errors, with one column per calculated estimator. |
| `options` | Computational settings, including the actual OPW method(s) and numbers of cuts used when OPW is requested. |
| `weights` | List of methodological weights (including sampling weights, if supplied). OPW weights are matrices with one column per paired dichotomization. |
| `correlation` | Named vector of correlation estimates. |
| `variance` | Named vector of variance estimates. |
| `se` | Named vector of standard errors. |

Individual results can be extracted directly:

```r
fit$results["Correlation", ]
fit$results["SE", ]
fit$results["Correlation", "OPW_ER"]
```

For compatibility, when only one OPW method is calculated, `weights`, `correlation`, `variance` and `se` use the name `OPW`. When both are calculated, they use `OPW_ER` and `OPW_EQ`. The `results` matrix always identifies the actual OPW method explicitly.

## Statistical inference and sampling weights

Variance estimates use the cluster-sandwich delta method, assuming independent clusters and treating the observed cutpoints as fixed. Standard errors are the square roots of the estimated variances.

Optional positive, observation-level sampling weights can be supplied through `survey_weights`. These are multiplied by the methodological weights before estimation. The variance estimator does not account for complex survey strata or primary sampling units; additional survey-design variance calculations are required for such designs.
