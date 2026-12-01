# PAGFL 1.2.1

* Fixed undefined behaviour in the *ADMM* convergence check of `pagfl()` and `fuse_time()`.
* Fixed undefined behaviour in the split-panel jackknife bias correction

# PAGFL 1.2.0

* Added an optional O'Sullivan smoothness penalty to `grouped_tv_plm()` and `fuse_time()` via the new `lambda_smooth` argument. The penalty shrinks the coefficient functions towards linear functions of time as `lambda_smooth` grows. The returned objects additionally report group-specific effective degrees of freedom (`edf`).
* Added `global_coef` and `ind_coef` to `fuse_time()`, `pagfl()`, `grouped_plm()` and `grouped_tv_plm()`, declaring explanatory variables whose coefficient is common or individual to all cross-sectional units instead of group-specific. In `pagfl()` and `grouped_plm()`, `global_coef` requires `method = "PLS"`.
* Multi-core lambda-grid search: when `parallel = TRUE` and `lambda` contains more than two values, `pagfl()` and `fuse_time()` now dispatch the search over the penalty grid in parallel.
* `pagfl()` and `fuse_time()` now return a table of the IC, MSE and implied total number of groups for each supplied `lambda` tuning parameter value under `$IC$lambda_grid`.
* Bugfix such that the *ADMM* dual variable `v` is now reset between successive lambda values inside the routine. Numerical results from `pagfl()` and `fuse_time()` may therefore differ marginally from previous versions when `lambda` is supplied as a grid.
* The adaptive penalty weights in `pagfl()` and `fuse_time()` are now guarded against numerically identical preliminary estimates (e.g., duplicated cross-sectional units, or heavy smoothing under `lambda_smooth`), which could produce infinite weights and could yield `NaN` results when `lambda = 0` was part of the tuning grid.
* Bugfix in `grouped_plm()`, which passed the raw `groups` vector to the backend instead of its factor index. Character group labels gave errors and non-consecutive numeric labels (e.g. `c(1, 1, 3, 3)`) produced a coefficient matrix with more rows than there are groups. `grouped_plm()` now accepts any labelling of a given partition, as documented, and returns identical results for all of them.
* Bugfix in `coef()` for `gplm` and `tv_gplm` objects, which indexed the coefficients by the user's group labels and therefore failed with `subscript out of bounds` for character or non-consecutive labels. `coef()` for `pagfl` and `gplm` objects also no longer give errors when the model has a single regressor.
* `grouped_plm()` and `grouped_tv_plm()` now reject a `groups` vector containing `NA`, which previously reached the backend as an `NA` index and crashed the R session.
* Added `RhpcBLASctl` to Imports to avoid nested parallel oversubscription.
* Bugfix in backend sparse matrix handling and other small speed optimizations
* General computational and memory efficiency improvements
* Docu typos

# PAGFL 1.1.4 (stable version)

* Added references to new arXiv submission
* Renamed `tv_pagfl` to `fuse_time`
* Updated documentation
* Slight cosmetic changes to figures
* Added icon
* Observations with NAs of irrelevant variables are no longer removed
* Extended unit tests
* Added R >= 3.5.0 dependency

# PAGFL 1.1.3

* Added a progress bar displaying the percentage of convergence to `pagfl` and `tv_pagfl` if `verbose` is selected
* Slight changes in the formatting of the `print` method for `summary` of `pagfl` and `grouped_plm` objects
* Fix of missing regressor name in the output of `pagfl` and `grouped_plm` when having a single regressor and passing an empty formula
* Deprecation of `DGP` argument in `sim_tv_DGP`
* Bugfix when passing a prescribed coefficient matrix and selecting `dynamic = TRUE` in `sim_DGP`
* Bugfix to preclude explosive processes when selecting `dynamic = TRUE` in `sim_tv_DGP`
* Added seeds to all function examples
* Support for RcppArmadillo 14.4.0

# PAGFL 1.1.2

* Fixed backwards compatibility issue with the generic functions `fitted` and `resid`
* Bugfix when passing index variables and an empty formula `y ~ .` for `tv_pagfl` and `grouped_tv_plm`
* Improved documentation
* Changed x-axis label in the plot produced by calling `summary()` of a `tvpagfl` object
* Bugfix in the plot produced by calling `fitted()` and passing a character time-index variable
* Added the current algorithm iteration and tuning parameter as a progress counter to the console for `pagfl` and `tv_pagfl` if option `verbose` is selected
* Changed the IC selecting the best-fitting tuning parameter for the `tv_pagfl` and `grouped_tv_plm` procedures to include the logarithmic mean squared error as the fitness term

# PAGFL 1.1.1

* Introduction of `grouped_plm` and `grouped_tv_plm` to estimate grouped (time-varying) panel data models given an exogenous group structure
* Remove warm-starts when iterating across different tuning parameters
* Small efficiency upgrades
* More extensive unit testing
* Improved documentation
* Small updates to generic methods

# PAGFL 1.1.0

* Introduction of the time-varying *PAGFL* `tv_pagfl`
* Introduction of s3 methods (`summary()`, `coef()`, `fitted()`, `resid()`) for the output of `pagfl` and `tv_pagfl`
* Change of the user interface to formula objects
* Implementation of unit testing
* Renamed functions to be consistently snake case
* Support for unordered and/or unbalanced panel data sets via `index`
* Possibility to estimate a mix of time-constant and time-varying coefficients in the same panel data model (`const_coef`)
* Added row and column names to the estimation output
* Maximum within-group heterogeneity `group_tol` set to a machine inaccuracy value
* Improved documentation, checks, and error/warning messages
* Enabled 64bit C++ compiler to support large datasets
* Improvements to efficiency and numerical stability
* Bugfixes

# PAGFL 1.0.1

* Patch to fix freak bug in the M1Mac build

# PAGFL 1.0.0

* Initial CRAN submission.
