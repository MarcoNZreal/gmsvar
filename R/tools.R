# tools.R -- roots of a fitted or specified SVAR and comparison of two fits.

#' Roots of an estimated or specified structural VAR
#'
#' Moduli of the eigenvalues of the companion matrix of the reduced form \eqn{X_t = \sum_l A_0^{-1}A_l X_{t-l} + A_0^{-1}\epsilon_t},
#' that is, the reciprocals of the moduli of the roots of \eqn{\det(A_0 - A_1 z - \dots - A_p z^p)}. All moduli below one mean a stable
#' (stationary) VAR, which the methods of this package assume; a modulus close to one means that the fitted VAR is close to non-stationarity.
#' @param x a \code{gmsvar} object, or an SVAR list with \code{A0} and \code{A} (as from \code{svar_example}).
#' @return numeric vector of moduli, in decreasing order (length k p).
#' @examples
#' svar_roots(svar_example())
#' set.seed(1)
#' svar_roots(gmsvar(simulate_svar(svar_example(), 300), p = 2))
#' @export
svar_roots <- function(x) {
  s <- if (inherits(x, "gmsvar")) x$svar else x
  if (is.null(s$A0) || is.null(s$A)) stop("x must be a gmsvar object or a list with A0 and A")
  sort(Mod(eigen(companion(lapply(s$A, function(a) solve(s$A0, a))), only.values = TRUE)$values), decreasing = TRUE)
}

#' Compare two fitted graphs
#'
#' Overlap of the contemporaneous skeletons (Jaccard index: shared edges over edges in either fit), overlap of the lagged links, and, among the
#' contemporaneous edges that are compelled in both fits, the share with the same direction. Useful for comparing sub-samples, lag orders or
#' detrended and raw fits; the size of such differences should be judged against sampling noise, for example by refitting series simulated
#' from one of the fits.
#' @param fit1,fit2 \code{gmsvar} objects on the same series (matched by name).
#' @return list with \code{skeleton} (Jaccard index of the contemporaneous skeletons), \code{lagged} (Jaccard index of the lagged links, matched
#'   by series and lag), \code{direction} (share of jointly compelled edges with the same direction; \code{NA} if there are none),
#'   \code{n_compelled_both}, and \code{edges1}, \code{edges2} (numbers of contemporaneous edges).
#' @examples
#' set.seed(1)
#' X <- simulate_svar(svar_example(), 600)
#' svar_compare(gmsvar(X[1:300, ], p = 2), gmsvar(X[301:600, ], p = 2))
#' @export
svar_compare <- function(fit1, fit2) {
  if (!inherits(fit1, "gmsvar") || !inherits(fit2, "gmsvar")) stop("fit1 and fit2 must be gmsvar objects")
  if (!setequal(fit1$names, fit2$names)) stop("the two fits must have the same series names")
  e1 <- svar_edges(fit1); e2 <- svar_edges(fit2)
  key_u <- function(e) { e <- e[e$lag == 0, , drop = FALSE]; if (!nrow(e)) character() else apply(cbind(pmin(e$from, e$to), pmax(e$from, e$to)), 1, paste, collapse = "--") }
  key_l <- function(e) { e <- e[e$lag > 0, , drop = FALSE]; paste(e$from, e$to, e$lag) }
  jac <- function(a, b) if (!length(union(a, b))) NA_real_ else length(intersect(a, b)) / length(union(a, b))
  c1 <- e1[e1$lag == 0 & e1$status == "compelled", , drop = FALSE]; c2 <- e2[e2$lag == 0 & e2$status == "compelled", , drop = FALSE]
  u1 <- key_u(c1); u2 <- key_u(c2); both <- intersect(u1, u2)
  same <- vapply(both, function(k) { a <- c1[match(k, u1), ]; b <- c2[match(k, u2), ]; a$from == b$from }, logical(1))
  list(skeleton = jac(key_u(e1), key_u(e2)), lagged = jac(key_l(e1), key_l(e2)), direction = if (length(both)) mean(same) else NA_real_,
       n_compelled_both = length(both), edges1 = sum(e1$lag == 0), edges2 = sum(e2$lag == 0))
}

