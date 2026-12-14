# clustPear

`clustPear` estimates marginal Pearson correlation for paired observations in clustered data with potentially informative cluster and subgroup sizes. It provides three weighting schemes and cluster-sandwich delta-method variance estimates that account for dependence among observations within clusters.

## Notation and weighting methods

Let $i=1,\ldots,M$ index clusters and $j=1,\ldots,n_i$ index observations within cluster $i$, where $M$ is the number of observed clusters and $n_i$ is the observed size of cluster $i$. Let $(X_{ij},Y_{ij})$ denote the paired outcomes and $w_{ij}$ the weight assigned to that pair.

| Method | Observation weight | Interpretation |
|:---|:---|:---|
| NW (non-weighted) | $w_{ij}=1$ | Every observation receives equal weight. |
| CW (cluster-weighted) | $w_{ij}=1/n_i$ | Every cluster receives equal total weight. |
| OPW (observation-pair-weighted) | $w_{ij}=1/(N_{iP}n_{iP_{ij}})$ | Every cluster receives equal total weight, divided equally among its occupied paired subgroups. |

Under NW, larger clusters contribute more to estimation. When cluster size is associated with the outcomes (informative cluster size), this can produce a different marginal association from one in which clusters are equally represented. CW addresses this by assigning each cluster a total weight of one. However, under CW, larger subgroups within a cluster still contribute more than smaller subgroups.

### Observation-pair weighting (OPW)

For a pair of cutpoints $(a,b)$, dichotomize $X$ at $a$ and $Y$ at $b$. This assigns each observation pair to one of four possible subgroups:

$$
P_{ij}=\bigl(\mathbf{1}\{X_{ij}>a\},\mathbf{1}\{Y_{ij}>b\}\bigr),
$$

where $\mathbf{1}\{\cdot\}$ is the indicator function, equal to one when its condition is true and zero otherwise. The subgroup labels are $(0,0)$, $(0,1)$, $(1,0)$ and $(1,1)$.

For this cutpoint pair, define

- $P_{ij}$: the paired subgroup containing observation $j$ in cluster $i$;
- $n_{ip}$: the number of observations in subgroup $p$ of cluster $i$;
- $N_{iP}$: the number of occupied (nonempty) paired subgroups in cluster $i$.

The OPW weight is

$$
w_{ij}^{\mathrm{OPW}}(a,b)=\frac{1}{N_{iP}\,n_{iP_{ij}}}.
$$

Before any optional sampling weights are applied, the factor $1/n_{iP_{ij}}$ prevents larger subgroups from dominating within a cluster, while $1/N_{iP}$ ensures that clusters with more occupied subgroups do not dominate across clusters. In particular, for every occupied subgroup $p$,

$$
\sum_{j:P_{ij}=p} w_{ij}^{\mathrm{OPW}}=\frac{1}{N_{iP}},
\qquad
\sum_{j=1}^{n_i}w_{ij}^{\mathrm{OPW}}=1.
$$

This is equivalent to selecting a cluster uniformly, selecting one of its occupied subgroups uniformly, and then selecting an observation uniformly from that subgroup. Empty subgroups receive no weight.

For example, consider a cluster with 10 observations distributed across three occupied subgroups:

| Subgroup size | Total CW weight | OPW weight per observation | Total OPW weight |
|---:|---:|---:|---:|
| 6 | $0.6$ | $1/18$ | $1/3$ |
| 3 | $0.3$ | $1/9$ | $1/3$ |
| 1 | $0.1$ | $1/3$ | $1/3$ |

OPW therefore balances both cluster and occupied subgroup representation. This is useful when subgroup sizes themselves are associated with outcomes, even when cluster sizes are equal. It defines a differently weighted marginal association, not a general guarantee of recovering the ordinary complete-data Pearson correlation.

### Weighted Pearson correlation

For any given weights, define $W=\sum_{i=1}^M\sum_{j=1}^{n_i}w_{ij}$ and the weighted means

$$
\bar X_w=\frac{1}{W}\sum_{i,j}w_{ij}X_{ij},
\qquad
\bar Y_w=\frac{1}{W}\sum_{i,j}w_{ij}Y_{ij},
$$

where $\sum_{i,j}$ sums over all observed pairs. The weighted Pearson correlation is

$$
\widehat{\rho}_w=
\frac{\sum_{i,j}w_{ij}(X_{ij}-\bar X_w)(Y_{ij}-\bar Y_w)}
{\sqrt{\sum_{i,j}w_{ij}(X_{ij}-\bar X_w)^2
\sum_{i,j}w_{ij}(Y_{ij}-\bar Y_w)^2}}.
$$

NW and CW require only one correlation calculation each. For OPW, the weights depend on the chosen cutpoints. To avoid relying on a single arbitrary dichotomization, `clustPear` calculates the weighted correlation using the original outcome values for each selected cutpoint pair and then averages those correlations.

## OPW grid averaging: ER and EQ

Let $x_{(1)}<\cdots<x_{(D_X)}$ and $y_{(1)}<\cdots<y_{(D_Y)}$ be the ordered distinct observed values of $X$ and $Y$, respectively. Here, $D_X$ and $D_Y$ are the numbers of distinct values. Candidate cutpoints are the midpoints between adjacent distinct values:

$$
a_r=\frac{x_{(r)}+x_{(r+1)}}{2},\quad r=1,\ldots,D_X-1,
$$

$$
b_s=\frac{y_{(s)}+y_{(s+1)}}{2},\quad s=1,\ldots,D_Y-1.
$$

Let $\widehat\rho_{\mathrm{OPW}}(a_r,b_s)$ denote the weighted Pearson correlation using the OPW weights induced by these two cutpoints.

### Empirical rank-grid averaging (ER)

ER uses every combination of candidate cutpoints:

$$
\widehat\rho_{\mathrm{ER}}=
\frac{1}{(D_X-1)(D_Y-1)}
\sum_{r=1}^{D_X-1}\sum_{s=1}^{D_Y-1}
\widehat\rho_{\mathrm{OPW}}(a_r,b_s).
$$

ER is exhaustive but can become computationally expensive when both outcomes have many distinct values.

### Empirical quantile-grid averaging (EQ)

EQ approximates ER by selecting a smaller grid of cutpoints. Let $K_X$ and $K_Y$ be the requested numbers of groups for $X$ and $Y$, and define the effective group counts $k_X=\min(K_X,D_X)$ and $k_Y=\min(K_Y,D_Y)$. The selected cut indices are

$$
r_h=\left\lceil\frac{h(D_X-1)}{k_X}\right\rceil,
\quad h=1,\ldots,k_X-1,
$$

$$
s_\ell=\left\lceil\frac{\ell(D_Y-1)}{k_Y}\right\rceil,
\quad \ell=1,\ldots,k_Y-1,
$$

where $\lceil\cdot\rceil$ rounds up to the next integer. These indices are based on the ordered distinct values, not quantiles weighted by the frequencies of tied observations. EQ then computes

$$
\widehat\rho_{\mathrm{EQ}}=
\frac{1}{(k_X-1)(k_Y-1)}
\sum_{h=1}^{k_X-1}\sum_{\ell=1}^{k_Y-1}
\widehat\rho_{\mathrm{OPW}}(a_{r_h},b_{s_\ell}).
$$

EQ requires only $(k_X-1)(k_Y-1)$ paired dichotomizations. When $K_X\ge D_X$ and $K_Y\ge D_Y$, EQ uses all candidate cutpoints and recovers ER. ER and EQ average correlations, not weights, and apply only to OPW.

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
