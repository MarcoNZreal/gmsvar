## Update

This is an update of gmsvar (0.5.1 -> 0.5.2). It corrects the residual degrees of freedom of the
partial-correlation t-tests (N - m instead of N - m + 1), adds a plot of the whole structural VAR
(plot(fit, lagged = TRUE)), colour options for the graphs, plot_irf(), svar_roots(),
svar_compare() and a trend option, and rewords a message
of gmsvar_boot(). See NEWS.md.

## Test environments

* local: Ubuntu 24.04, R 4.3.3
<!-- add the platforms below once their checks have come back clean:
* win-builder: R-devel and R-release
* macOS builder: R-release -->

## R CMD check results

0 errors | 0 warnings | 0 notes

## Reverse dependencies

There are no reverse dependencies.
