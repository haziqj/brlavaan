# brlavaan

<!-- badges: start -->
[![Lifecycle: superseded](https://img.shields.io/badge/lifecycle-superseded-blue.svg)](https://lifecycle.r-lib.org/articles/stages.html#superseded)
<!-- badges: end -->

> [!WARNING]
> **This package is superseded and no longer maintained. Please do not use it.**

Reduced-bias M-estimation (RBM) for structural equation models is now built
into [lavaan](https://lavaan.org) itself (version 0.7-3 and later). Install
lavaan from CRAN and set `estimator = "RBM"` in any of the fitting functions:

``` r
install.packages("lavaan")
library(lavaan)

fit <- sem(model, data = mydata, estimator = "RBM")   # implicit RBM (default)
fit <- sem(model, data = mydata, estimator = "RBM",
           estimator.args = list(rbm_method = "explicit"))  # explicit RBM
```

See the [RBM tutorial](https://lavaan.org/resources/rbm.html) on lavaan.org
for a short introduction and worked examples.

## Reference

Jamil, H., Rosseel, Y., Kemp, O., & Kosmidis, I. (2026). Bias-reduced
estimation of structural equation models. *Structural Equation Modeling: A
Multidisciplinary Journal*, 33(3), 376–392.
<https://doi.org/10.1080/10705511.2025.2610462>
