# gmsvar 0.5.2

* `plot()` gains `node_col`, `edge_col`, `lag_col` and `text_col`: one colour, or one per series (named or in series order); a
  colour per series for the edges colours each arrow by the series it comes from.
* New `plot_irf()`: impulse responses to one-standard-deviation structural shocks in a grid of panels, with optional
  pointwise bands from a moving-block bootstrap of the window rows with the graph held fixed (give the data `X`), selection
  of shocks and responses, cumulative responses and colours per shock. `svar_irf()` is unchanged.
* `plot(fit, lagged = TRUE)` draws the whole structural VAR: one column per time point from t - p to t, the lagged links as grey
  arrows into the current variables and the contemporaneous links in the column of t, with compelled arrows solid and reversible edges
  dashed; edges are curved where a straight line would cross a node. `plot(fit)` is unchanged.
* `svar_roots()` gives the moduli of the companion roots of a fit or a model; `summary()` notes a fitted root of modulus above 0.97,
  since the methods assume a stable VAR.
* `gmsvar(..., trend = TRUE)` removes a linear trend from each series, for series that are stationary around a trend;
  `gmsvar_boot()` respects it.
* `svar_compare()` reports the overlap of the contemporaneous skeletons and of the lagged links of two fits (Jaccard index) and the
  share of jointly compelled edges with the same direction, for comparing sub-samples, lag orders or detrended and raw fits.
* The message printed by `gmsvar_boot()` and its documentation now say that bootstrap frequencies may
  substantially understate the reliability of an orientation, instead of stating it as a general property.
  No change to any result.
* `cig_stats()` and the test-based screens (`cig_select()`, the `screen` argument of `gmsvar()`) now use the
  residual degrees of freedom N - m of the regression on the other m - 1 window variables and an intercept;
  0.5.1 and earlier used N - (m - 1). The t-statistics shrink by the factor sqrt((N - m) / (N - m + 1)) and
  the t-test p-values change slightly, so a screen can keep a slightly different set of pairs. The ranking of
  the pairs, the Fisher-z statistics, SIN and every unscreened fit are unchanged.

# gmsvar 0.5.1

* Documentation only, prepared for CRAN: every exported function has a runnable example, `dag_heuristic()` and
  `plot.gmsvar()` document their return values, and the package description is rewritten. Results are those
  of 0.5.0.

# gmsvar 0.5.0

* `gmsvar_boot()` gains `resample`. The default, `"windows"`, resamples blocks of rows of the window matrix, so every resampled row is an observed window; `"series"` is the behaviour of earlier versions, in which blocks of the raw series are concatenated before the windows are formed and about p / block of the windows contain a join between unrelated blocks. Bootstrap frequencies therefore differ from those of 0.4.2 unless `resample = "series"` is given, which reproduces them exactly.
* `gmsvar_boot()` returns an object of class `gmsvar_boot` with a print method and a new element `edges` (the contemporaneous links of the fit with the frequency of the adjacency, of the fitted arrow and of the reversed arrow). The documentation and the printed output state that the frequencies measure stability and understate the reliability of an orientation: on series simulated from a fitted model the fit oriented each arrow correctly in about nine cases in ten, while the bootstrap kept it in 57 to 83 per cent of the resamples.
* `svar_edges()` gains the column `identified_by`: an arrow is compelled either by the contemporaneous graph alone or only through lag exclusions, that is, because some lagged links are absent from the estimate. `summary()` reports the two counts, and `gmsvar()` returns `compelled_contemporaneous`. Arrows identified through lag exclusions are only as reliable as those exclusions: with dense lag matrices the search drops weak lagged links and reports arrows that the data do not identify.
* `search = "full"` replaces `search = "exact"` in `gmsvar()`, and `dag_full()` is the new name of `dag_exact()`; the search runs over all orderings but is not an exact minimiser of the score. `"exact"` and `dag_exact()` are still accepted. Fitted objects now carry `search = "full"`.
* Documentation: `restarts = 0` is not recommended in large systems.
* The search and the estimates are unchanged: `gmsvar()` returns the graphs, scores and coefficients of 0.4.2. Note on earlier versions: the full search over orderings has returned the same graphs since 0.2.0, but the local search with random restarts (more than ten variables) can return a different graph from 0.2.0 in a small share of fits.

# gmsvar 0.4.2

* `gmsvar()` with a k by k `cig` and no `p` now chooses the lag order by `ic`; previously it fitted a model without lags.
* `p` is checked to be a positive integer; a `cig` with missing values is rejected; `gmsvar_boot()` checks `block`.
* Functions that use a private random stream no longer leave a `.Random.seed` behind when none existed.
* `dag_compare()` works for p = 0, and the extended-BIC penalty is defined when the window has one variable.
* `cig_stats()` documents its degrees-of-freedom convention; `dag_exact()` and `dag_heuristic()` note that their default is the BIC.
* No change to the search or the estimates: results are those of 0.4.1.

# gmsvar 0.4.1

* `svar_estimate()` centres the window columns, so the reported coefficients come from the same regressions as the search (least squares with an intercept; standard errors with one degree of freedom for the mean). The change is in the fourth decimal for the application of the paper.
* The reference node routine `best_parents()`, a fallback of the fast routine, now uses the extended-BIC penalty when one is set.
* No change to the search: graphs, scores and timings are those of 0.4.0.

# gmsvar 0.4.0

* The default score of `gmsvar()` is now the extended BIC (`ebic_gamma = 0.5`, penalty per parent `log(N) + 2 * gamma * log(m - 1)`) and no screen (`screen = "none"`). In the accompanying simulations the BIC overfitted from about 15 variables, and the extended BIC was as accurate as, or more accurate than, the BIC with or without a screen at every size up to 50 variables. `ebic_gamma = 0` restores the BIC; `screen = "auto"` restores the screening rule of 0.3.0.
* `search = "auto"` now uses the full search over orderings (`dag_exact()`) up to 10 current variables (previously 7): with the faster node routine it takes about 1 s at k = 10 with two lags and 8 s with six, and it returned the same graph as the heuristic in 59 of 60 test fits at k = 8 to 10.
* `dag_exact()` and `dag_heuristic()` gain `ebic_gamma`; `gmsvar()` gains `restarts`; `dag_heuristic()` gains `restart = "perturb"` (iterated local search).
* The full search uses the O(q^3) backward-elimination node routine (identical parent sets to the previous routine, about 37 times faster); the heuristic search memoises node problems on the sorted predecessor set (about 4 times faster).
* When a variable has at least N - 1 candidate parents the node step switches to forward selection.
* Input checks: missing values, non-numeric data, constant or linearly dependent columns, invalid `ic`/`search`; an informative error when a partial-correlation screen is requested with more window variables than observations, and a warning when the unscreened search is run in that regime.
* Documentation: `dag_exact()` is described as a full search over orderings with backward-elimination parent selection, not an exact minimiser of the score.
* `gmsvar_boot()` carries the penalty and the number of restarts of the fit; `summary()` reports the criterion used.

# gmsvar 0.3.0

* Two-stage interface: `screen = "auto"` (no screen up to 20 variables, adaptive node-wise lasso above), `cig_estimate()`.

# gmsvar 0.2.0

* First public version: data-first `gmsvar()` pipeline, exact and heuristic BIC search over orderings, equivalence class under the time ordering, CIG tests and penalised screens, PC-ts, simulation tools, bootstrap, impulse responses.
