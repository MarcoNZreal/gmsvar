.wname <- function(j, k, nm) if (j <= k) nm[j] else sprintf("%s(t-%d)", nm[(j - 1) %% k + 1], (j - 1) %/% k)

#' Estimate the structural VAR implied by a set of parents
#'
#' Least-squares estimate of \eqn{X_t = B_0 X_t + A_1 X_{t-1} + \dots + A_p X_{t-p} + \epsilon_t}, equation by equation, where the
#' regressors of equation i are its parents in the window (contemporaneous parents form an acyclic \eqn{B_0}).
#' @param X n by k matrix; the columns of the window are centred internally, as in the search.
#' @param p lag order.
#' @param parents list of parent sets in window indices (as returned by \code{dag_full}).
#' @param names optional series names.
#' @return a list with \code{B0} (k by k; entry [i, j] is the coefficient of \eqn{X_j(t)} in equation i), \code{A} (list of p k by k matrices),
#'   standard errors \code{B0_se} and \code{A_se}, innovation variances \code{sig2} (maximum likelihood), \code{A0} = I - B0 (so that
#'   \eqn{A_0 X_t = \sum A_l X_{t-l} + \epsilon_t}), \code{n}, \code{names}.
#' @examples
#' set.seed(1)
#' X <- simulate_svar(svar_example(), 300)
#' s <- svar_estimate(X, 2, true_parent_sets(svar_example()))
#' round(s$B0, 2)
#' @export
svar_estimate <- function(X, p, parents, names = NULL) {
  X <- as.matrix(X); k <- ncol(X)
  svar_estimate_window(window_mat(X, p), k, p, parents, if (is.null(names)) paste0("X", seq_len(k)) else names)
}

# least squares from a window matrix (rows = window observations), used by svar_estimate and the bootstrap of plot_irf
svar_estimate_window <- function(G, k, p, parents, nm) {
  G <- scale(G, scale = FALSE); n <- nrow(G)   # window columns centred, as in the search covariance
  B0 <- matrix(0, k, k, dimnames = list(nm, nm)); B0se <- B0; A <- A_se <- vector("list", p)
  for (l in seq_len(p)) A[[l]] <- A_se[[l]] <- matrix(0, k, k, dimnames = list(nm, nm))
  sig2 <- numeric(k)
  for (i in seq_len(k)) {
    P <- sort(parents[[i]]); y <- G[, i]
    if (!length(P)) { sig2[i] <- mean(y^2); next }
    Z <- G[, P, drop = FALSE]; ZtZi <- solve(crossprod(Z)); b <- ZtZi %*% crossprod(Z, y); r <- y - Z %*% b
    sig2[i] <- mean(r^2); se <- sqrt(diag(ZtZi) * sum(r^2) / (n - length(P) - 1))   # one degree of freedom for the mean
    for (q in seq_along(P)) { j <- P[q]; col <- (j - 1) %% k + 1; lg <- (j - 1) %/% k
      if (lg == 0) { B0[i, col] <- b[q]; B0se[i, col] <- se[q] } else { A[[lg]][i, col] <- b[q]; A_se[[lg]][i, col] <- se[q] } }
  }
  list(B0 = B0, A = A, B0_se = B0se, A_se = A_se, sig2 = sig2, A0 = diag(k) - B0, n = n, names = nm, p = p)
}

#' Edge table of an estimated structural VAR
#' @param fit a \code{gmsvar} object.
#' @return data frame with columns \code{from}, \code{to}, \code{lag}, \code{coef}, \code{se}, \code{t}, \code{status}
#'   (\code{"compelled"} or \code{"reversible"} for contemporaneous edges, i.e. whether the orientation is common to the whole
#'   Markov equivalence class given the time ordering; \code{"lagged"} for lagged links, whose direction is known) and
#'   \code{identified_by}, which says what the orientation rests on: \code{"contemporaneous graph"} if the arrow is already compelled by the
#'   contemporaneous graph alone, \code{"lag exclusions"} if it is compelled only because some lagged links are absent from the estimate,
#'   \code{"none"} for reversible edges and \code{"time order"} for lagged links.
#' @details An arrow identified through lag exclusions is only as reliable as those exclusions. In simulations with dense lag matrices the
#'   search dropped weak lagged links, and the resulting arrows were reported as compelled although the data did not identify them;
#'   a spurious lagged link has the same effect. Arrows identified by the contemporaneous graph do not depend on the lagged links.
#' @examples
#' set.seed(1)
#' X <- simulate_svar(svar_example(), 300)
#' fit <- gmsvar(X, p = 2)
#' svar_edges(fit)
#' @export
svar_edges <- function(fit) {
  k <- fit$k; nm <- fit$names; s <- fit$svar; rows <- list()
  ccomp <- cpdag_cc(lapply(fit$parents, function(P) P[P <= k]), k, k)   # arrows compelled by the contemporaneous graph alone
  for (i in seq_len(k)) for (j in sort(fit$parents[[i]])) {
    lg <- (j - 1) %/% k; col <- (j - 1) %% k + 1
    cf <- if (lg == 0) s$B0[i, col] else s$A[[lg]][i, col]; se <- if (lg == 0) s$B0_se[i, col] else s$A_se[[lg]][i, col]
    st <- if (lg > 0) "lagged" else if (fit$compelled[col, i]) "compelled" else "reversible"
    by <- if (lg > 0) "time order" else if (!fit$compelled[col, i]) "none" else if (ccomp[col, i]) "contemporaneous graph" else "lag exclusions"
    rows[[length(rows) + 1]] <- data.frame(from = nm[col], to = nm[i], lag = lg, coef = cf, se = se, t = cf / se, status = st, identified_by = by)
  }
  if (!length(rows)) return(data.frame(from = character(), to = character(), lag = integer(), coef = numeric(), se = numeric(), t = numeric(), status = character(), identified_by = character()))
  do.call(rbind, rows)
}

#' @export
coef.gmsvar <- function(object, ...) object$svar[c("B0", "A", "sig2")]

#' @export
print.gmsvar <- function(x, ...) {
  cat(sprintf("gmsvar: k = %d series, lag order p = %d, initial CIG = %s, search = %s\n", x$k, x$p, x$screen, if (identical(x$search, "exact")) "full" else x$search))
  for (i in seq_len(x$k)) cat(sprintf("  %s(t) <- %s\n", x$names[i], if (length(x$parents[[i]])) paste(vapply(x$parents[[i]], .wname, "", k = x$k, nm = x$names), collapse = ", ") else "(none)"))
  invisible(x)
}

#' @export
summary.gmsvar <- function(object, ...) {
  e <- svar_edges(object); cc <- e[e$lag == 0, ]
  structure(list(fit = object, edges = e, n_contemporaneous = nrow(cc), n_compelled = sum(cc$status == "compelled"),
                 n_compelled_contemporaneous = sum(cc$identified_by == "contemporaneous graph"), n_compelled_lags = sum(cc$identified_by == "lag exclusions"),
                 n_lagged = sum(e$lag > 0), max_root = svar_roots(object)[1]), class = "summary.gmsvar")
}

#' @export
print.summary.gmsvar <- function(x, digits = 3, ...) {
  f <- x$fit
  crit <- if (is.null(f$ebic_gamma) || f$ebic_gamma == 0) "a BIC" else sprintf("an extended-BIC (gamma = %g)", f$ebic_gamma)
  cat(sprintf("Structural VAR(%d) identified by %s search over contemporaneous orderings (%s)\n", f$p, crit, if (identical(f$search, "exact")) "full" else f$search))
  cat(sprintf("n = %d, k = %d; initial CIG: %s; score %.2f\n", f$svar$n, f$k, if (is.null(f$cig)) "none (all pairs allowed)" else f$screen, f$score))
  cat(sprintf("%d contemporaneous edges (%d with orientation common to the equivalence class: %d from the contemporaneous graph alone, %d only through lag exclusions), %d lagged links\n\n",
              x$n_contemporaneous, x$n_compelled, x$n_compelled_contemporaneous, x$n_compelled_lags, x$n_lagged))
  e <- x$edges; e$coef <- round(e$coef, digits); e$se <- round(e$se, digits); e$t <- round(e$t, 2); print(e, row.names = FALSE)
  cat("\nInnovation standard deviations:\n"); print(round(setNames(sqrt(f$svar$sig2), f$names), digits))
  if (any(e$status == "reversible")) cat("\nNote: orientations marked 'reversible' are not identified by the data; the reported DAG is one member of the class.\n")
  if (x$n_compelled_lags > 0) cat("\nNote: orientations identified by 'lag exclusions' hold only if the lagged links absent from the estimate are truly absent.\n")
  if (!is.null(x$max_root) && x$max_root > 0.97) cat(sprintf("\nNote: the fitted VAR has a root of modulus %.3f, close to the unit circle; the methods of this package assume a stable (stationary) VAR.\n", x$max_root))
  invisible(x)
}

#' Impulse responses of the estimated SVAR
#'
#' Responses of each series to a one-standard-deviation structural shock, from the estimated \eqn{A_0}, lag matrices and shock variances.
#' Responses to shocks whose contemporaneous links are \code{"reversible"} in \code{svar_edges} depend on the member of the equivalence class chosen.
#' @param fit a \code{gmsvar} object.
#' @param h largest horizon.
#' @return array [response, shock, horizon 0..h].
#' @examples
#' set.seed(1)
#' X <- simulate_svar(svar_example(), 300)
#' fit <- gmsvar(X, p = 2)
#' round(svar_irf(fit, 4)[, , 1], 3)
#' @export
svar_irf <- function(fit, h = 12) irf_core(fit$svar, h)

irf_core <- function(s, h) {
  k <- nrow(s$A0); p <- s$p; P0 <- solve(s$A0); Phi <- lapply(s$A, function(a) P0 %*% a)
  Th <- vector("list", h + 1); Th[[1]] <- diag(k)
  for (t in seq_len(h)) { acc <- matrix(0, k, k); for (l in seq_len(min(t, p))) acc <- acc + Phi[[l]] %*% Th[[t - l + 1]]; Th[[t + 1]] <- acc }
  out <- array(0, c(k, k, h + 1), dimnames = list(response = s$names, shock = s$names, horizon = 0:h))
  for (t in 0:h) out[, , t + 1] <- Th[[t + 1]] %*% P0 %*% diag(sqrt(s$sig2), k)
  out
}

#' Plot impulse responses of the estimated SVAR
#'
#' Draws the responses of each series to one-standard-deviation structural shocks (\code{svar_irf}) in a grid, one panel per shock and
#' response, with optional pointwise bootstrap bands.
#'
#' The bands, drawn when the data \code{X} are supplied, come from a moving-block bootstrap of the rows of the window matrix
#' (as in \code{gmsvar_boot(..., resample = "windows")}): the coefficients are re-estimated on each resample with the graph of \code{fit}
#' held fixed, so the bands reflect the uncertainty of the coefficients given the graph, not the uncertainty of the graph itself.
#' Responses to shocks of series whose contemporaneous edges are \code{"reversible"} depend on the member of the equivalence class
#' that the search returned; a message says so.
#' @param fit a \code{gmsvar} object.
#' @param h largest horizon.
#' @param X optional: the data used for \code{fit}; if given, bootstrap bands are drawn.
#' @param B number of bootstrap resamples.
#' @param level coverage of the pointwise percentile bands.
#' @param block block length of the moving-block bootstrap.
#' @param seed seed of the bootstrap (the caller's random stream is preserved).
#' @param shocks,responses series to show (names or indices); default all.
#' @param cumulative logical; plot cumulative responses (for example, the response of the level when the series are differences).
#' @param col line colour: one colour, or one per series, in which case each panel takes the colour of its shock.
#' @param band_col colour of the bands; default \code{col} made transparent.
#' @param ... passed to \code{plot} in every panel.
#' @return invisibly, a list with \code{irf} (array [response, shock, horizon]) and, with bands, \code{lower} and \code{upper}.
#' @seealso \code{svar_irf}.
#' @examples
#' set.seed(1)
#' X <- simulate_svar(svar_example(), 300)
#' fit <- gmsvar(X, p = 2)
#' plot_irf(fit, h = 10)
#' plot_irf(fit, h = 10, X = X, B = 50, col = c("#1b9e77", "#d95f02", "#7570b3"))
#' @export
plot_irf <- function(fit, h = 12, X = NULL, B = 200, level = 0.9, block = 8, seed = 1, shocks = NULL, responses = NULL,
                     cumulative = FALSE, col = "black", band_col = NULL, ...) {
  if (!inherits(fit, "gmsvar")) stop("fit must be a gmsvar object")
  k <- fit$k; p <- fit$p; nm <- fit$names
  pick <- function(v, what) { if (is.null(v)) return(seq_len(k)); i <- if (is.character(v)) match(v, nm) else as.integer(v)
    if (anyNA(i) || any(i < 1 | i > k)) stop(sprintf("unknown %s", what)); i }
  sh <- pick(shocks, "shocks"); rs <- pick(responses, "responses")
  col <- series_cols(col, nm, "col"); band <- if (is.null(band_col)) grDevices::adjustcolor(col, alpha.f = 0.25) else series_cols(band_col, nm, "band_col")
  acc <- function(a) { if (!cumulative) return(a); b <- aperm(apply(a, c(1, 2), cumsum), c(2, 3, 1)); dimnames(b) <- dimnames(a); b }
  irf <- acc(svar_irf(fit, h)); out <- list(irf = irf)
  if (!is.null(X)) {
    X <- as.matrix(X); G0 <- window_mat(if (isTRUE(fit$trend)) detrend_cols(X) else scale(X, scale = FALSE), p); len <- nrow(G0)
    if (block < 1 || block > len) stop(sprintf("block must be between 1 and the number of window observations (%d)", len))
    old <- if (exists(".Random.seed", envir = globalenv())) get(".Random.seed", envir = globalenv()) else NULL
    on.exit(if (!is.null(old)) assign(".Random.seed", old, envir = globalenv()) else if (exists(".Random.seed", envir = globalenv())) rm(".Random.seed", envir = globalenv()))
    set.seed(seed); draws <- array(NA_real_, c(k, k, h + 1, B))
    for (b in seq_len(B)) {
      st <- sample.int(len - block + 1, ceiling(len / block), replace = TRUE); idx <- unlist(lapply(st, function(s) s:(s + block - 1)))[seq_len(len)]
      draws[, , , b] <- acc(irf_core(svar_estimate_window(G0[idx, , drop = FALSE], k, p, fit$parents, nm), h))
    }
    a <- (1 - level) / 2
    out$lower <- apply(draws, 1:3, stats::quantile, probs = a, names = FALSE); out$upper <- apply(draws, 1:3, stats::quantile, probs = 1 - a, names = FALSE)
    dimnames(out$lower) <- dimnames(out$upper) <- dimnames(irf)
  }
  e <- svar_edges(fit); rev <- unique(unlist(e[e$lag == 0 & e$status == "reversible", c("from", "to")]))
  if (length(intersect(nm[sh], rev))) message("Some contemporaneous edges are reversible: responses to shocks of ", paste(intersect(nm[sh], rev), collapse = ", "),
                                                " depend on the member of the equivalence class returned by the search.")
  op <- graphics::par(mfrow = c(length(rs), length(sh)), mar = c(2.6, 2.6, 1.8, 0.6), mgp = c(1.5, 0.45, 0), tcl = -0.25, cex = 0.75)
  on.exit(graphics::par(op), add = TRUE)
  hz <- 0:h
  for (r in rs) for (j in sh) {
    y <- irf[r, j, ]; rng <- range(c(0, y, if (!is.null(X)) c(out$lower[r, j, ], out$upper[r, j, ])))
    graphics::plot(hz, y, type = "n", ylim = rng, xlab = "horizon", ylab = "", main = sprintf("%s shock -> %s", nm[j], nm[r]), font.main = 1, ...)
    graphics::abline(h = 0, col = "grey60", lty = 3)
    if (!is.null(X)) graphics::polygon(c(hz, rev(hz)), c(out$lower[r, j, ], rev(out$upper[r, j, ])), col = band[j], border = NA)
    graphics::lines(hz, y, col = col[j], lwd = 1.6)
  }
  invisible(out)
}

#' Plot the estimated structural VAR
#'
#' With \code{lagged = FALSE} (the default) the contemporaneous DAG is drawn in a circular layout. With \code{lagged = TRUE} the whole
#' structural VAR is drawn: one column per time point, from \eqn{t-p} on the left to \eqn{t} on the right, one row per series, the lagged
#' links as grey arrows into the current variables and the contemporaneous links in the column of \eqn{t}. In both layouts solid arrows show
#' orientations common to the whole equivalence class under the time ordering and dashed lines show reversible edges; lagged variables
#' without a link are drawn in grey. Edges are curved where a straight line would cross another node.
#' @param x a \code{gmsvar} object.
#' @param labels logical; print the estimated coefficients on the edges (default \code{TRUE} for the contemporaneous plot and \code{FALSE}
#'   with \code{lagged = TRUE}).
#' @param lagged logical; draw the lagged variables and links as well.
#' @param node_col fill colour of the nodes: one colour, or one per series (unnamed in the order of the series, or named by series).
#' @param edge_col colour of the contemporaneous edges: one colour, or one per series, in which case each edge takes the colour of the
#'   series it comes from.
#' @param lag_col colour of the lagged links (\code{lagged = TRUE}): one colour, or one per series, by the series the link comes from.
#' @param text_col colour of the node labels: one colour or one per series.
#' @param ... passed to \code{plot}.
#' @return the \code{gmsvar} object, invisibly; called for its side effect, the plot.
#' @seealso \code{svar_dot} for a Graphviz description of the same graph.
#' @examples
#' set.seed(1)
#' X <- simulate_svar(svar_example(), 300)
#' fit <- gmsvar(X, p = 2)
#' plot(fit)
#' plot(fit, lagged = TRUE)
#' # colour by series: nodes, and arrows by the series they come from
#' cols <- c(X1 = "#1b9e77", X2 = "#d95f02", X3 = "#7570b3")
#' plot(fit, lagged = TRUE, node_col = grDevices::adjustcolor(cols, 0.3),
#'      edge_col = cols, lag_col = cols)
#' @export
plot.gmsvar <- function(x, labels = !lagged, lagged = FALSE, node_col = "white", edge_col = "black", lag_col = "grey45", text_col = "black", ...) {
  node_col <- series_cols(node_col, x$names, "node_col"); edge_col <- series_cols(edge_col, x$names, "edge_col")
  lag_col <- series_cols(lag_col, x$names, "lag_col"); text_col <- series_cols(text_col, x$names, "text_col")
  if (lagged) return(invisible(plot_lagged(x, labels, node_col, edge_col, lag_col, text_col, ...)))
  k <- x$k; ang <- 2 * pi * (seq_len(k) - 1) / k + pi / 2; xy <- cbind(cos(ang), sin(ang))
  graphics::plot(NULL, xlim = c(-1.3, 1.3), ylim = c(-1.25, 1.25), asp = 1, axes = FALSE, xlab = "", ylab = "", ...)
  e <- svar_edges(x); e <- e[e$lag == 0, ]
  for (r in seq_len(nrow(e))) {
    a <- match(e$from[r], x$names); b <- match(e$to[r], x$names); d <- xy[b, ] - xy[a, ]; u <- d / sqrt(sum(d^2))
    p0 <- xy[a, ] + 0.16 * u; p1 <- xy[b, ] - 0.16 * u
    if (e$status[r] == "compelled") graphics::arrows(p0[1], p0[2], p1[1], p1[2], length = 0.1, lwd = 1.5, col = edge_col[a]) else graphics::segments(p0[1], p0[2], p1[1], p1[2], lty = 2, lwd = 1.5, col = edge_col[a])
    if (labels) edge_label(p0[1] + 0.35 * (p1[1] - p0[1]), p0[2] + 0.35 * (p1[2] - p0[2]), e$coef[r], 0.65)
  }
  for (v in seq_len(k)) graphics::symbols(xy[v, 1], xy[v, 2], circles = 0.15, inches = FALSE, add = TRUE, bg = node_col[v])
  graphics::text(xy[, 1], xy[, 2], x$names, cex = 0.7, col = text_col)
  invisible(x)
}

# one colour per series from a single colour, an unnamed vector of length k or a vector named by series
series_cols <- function(col, nm, what) {
  if (length(col) == 1) return(rep(col, length(nm)))
  if (!is.null(names(col))) { if (!all(nm %in% names(col))) stop(sprintf("%s is named but does not name every series", what)); return(unname(col[nm])) }
  if (length(col) != length(nm)) stop(sprintf("%s must have length 1 or one colour per series (%d)", what, length(nm)))
  col
}

edge_label <- function(lx, ly, v, cex) {
  txt <- sprintf("%.2f", v); w <- graphics::strwidth(txt, cex = cex) / 2 + 0.01; h <- graphics::strheight(txt, cex = cex) / 2 + 0.015
  graphics::rect(lx - w, ly - h, lx + w, ly + h, col = "white", border = NA)
  graphics::text(lx, ly, txt, cex = cex, col = "grey25")
}

# quadratic Bezier from P0 to P1 bent by 'off' perpendicular to the chord (positive = to the left of P0 -> P1)
bezier_path <- function(P0, P1, off, n = 60) {
  d <- P1 - P0; nrm <- c(-d[2], d[1]) / sqrt(sum(d^2)); C <- (P0 + P1) / 2 + off * nrm; s <- seq(0, 1, length.out = n)
  cbind((1 - s)^2 * P0[1] + 2 * s * (1 - s) * C[1] + s^2 * P1[1], (1 - s)^2 * P0[2] + 2 * s * (1 - s) * C[2] + s^2 * P1[2])
}

# the whole SVAR: columns t-p, ..., t (left to right), one row per series
plot_lagged <- function(x, labels, node_col, edge_col, lag_col, text_col, ...) {
  k <- x$k; p <- x$p; nm <- x$names; e <- svar_edges(x); rad <- 0.24
  pos <- function(v, lag) c(p - lag, k - v + 1)                                      # node centre of series v at lag 'lag'
  nodes <- do.call(rbind, lapply(0:p, function(l) t(sapply(seq_len(k), function(v) pos(v, l)))))
  used <- matrix(FALSE, k, p + 1); used[, 1] <- TRUE
  for (r in seq_len(nrow(e))) used[match(e$from[r], nm), e$lag[r] + 1] <- TRUE
  op <- graphics::par(mar = c(0.5, 0.5, 0.5, 0.5)); on.exit(graphics::par(op))
  graphics::plot(NULL, xlim = c(-0.4, p + 0.4 + 0.12 * k), ylim = c(0.6, k + 0.8), asp = 1, axes = FALSE, xlab = "", ylab = "", ...)
  graphics::text(0:p, k + 0.6, c(sprintf("t-%d", p:1), "t"), cex = 0.75, font = 3)
  clear <- function(path, P0, P1) { d <- sqrt(outer(path[, 1], nodes[, 1], "-")^2 + outer(path[, 2], nodes[, 2], "-")^2)
    end <- sqrt((nodes[, 1] - P0[1])^2 + (nodes[, 2] - P0[2])^2) < 1e-9 | sqrt((nodes[, 1] - P1[1])^2 + (nodes[, 2] - P1[2])^2) < 1e-9
    all(d[, !end, drop = FALSE] > rad + 0.06) }
  for (r in seq_len(nrow(e))) {
    lg <- e$lag[r]; P0 <- pos(match(e$from[r], nm), lg); P1 <- pos(match(e$to[r], nm), 0)
    offs <- if (lg == 0) { span <- abs(P1[2] - P0[2]); sign(P0[2] - P1[2]) * c(0, 0.3 * span + c(0.3, 0.55, 0.8, 1.05)) }   # contemporaneous arcs bend to the right of the t column
            else c(0, 0.6, -0.6, 0.9, -0.9, 1.2, -1.2)
    path <- NULL; for (o in offs) { cand <- bezier_path(P0, P1, o); if (clear(cand, P0, P1)) { path <- cand; break } }
    if (is.null(path)) path <- bezier_path(P0, P1, offs[2])
    keep <- sqrt((path[, 1] - P0[1])^2 + (path[, 2] - P0[2])^2) > rad & sqrt((path[, 1] - P1[1])^2 + (path[, 2] - P1[2])^2) > rad + 0.02
    q <- path[keep, , drop = FALSE]; if (nrow(q) < 2) next; nq <- nrow(q)
    src <- match(e$from[r], nm); col <- if (lg > 0) lag_col[src] else edge_col[src]
    if (e$status[r] == "reversible") graphics::lines(q, lty = 2, lwd = 1.5, col = col) else {
      graphics::lines(q, lwd = if (lg > 0) 1 else 1.5, col = col)
      graphics::arrows(q[nq - 1, 1], q[nq - 1, 2], q[nq, 1], q[nq, 2], length = 0.08, lwd = if (lg > 0) 1 else 1.5, col = col) }
    if (labels) { il <- max(1, round(0.4 * nq)); edge_label(q[il, 1], q[il, 2], e$coef[r], 0.55) }
  }
  for (l in 0:p) for (v in seq_len(k)) { P <- pos(v, l)
    graphics::symbols(P[1], P[2], circles = rad, inches = FALSE, add = TRUE, bg = if (used[v, l + 1]) node_col[v] else "white", fg = if (used[v, l + 1]) "black" else "grey75")
    graphics::text(P[1], P[2], nm[v], cex = if (l == 0) 0.7 else 0.6, col = if (used[v, l + 1]) text_col[v] else "grey65") }
  x
}

#' Graphviz (DOT) description of the estimated structural VAR
#' @param fit a \code{gmsvar} object.
#' @param lagged include lagged links.
#' @return a character string.
#' @examples
#' set.seed(1)
#' X <- simulate_svar(svar_example(), 300)
#' fit <- gmsvar(X, p = 2)
#' cat(svar_dot(fit))
#' @export
svar_dot <- function(fit, lagged = FALSE) {
  e <- svar_edges(fit); L <- c("digraph SVAR {", "  rankdir=LR;")
  for (r in seq_len(nrow(e))) {
    if (e$lag[r] > 0 && !lagged) next
    src <- if (e$lag[r] == 0) e$from[r] else sprintf("%s_lag%d", e$from[r], e$lag[r])
    att <- if (e$status[r] == "reversible") "dir=none, style=dashed" else if (e$lag[r] > 0) "color=grey" else ""
    L <- c(L, sprintf("  \"%s\" -> \"%s\" [label=\"%.2f\"%s];", src, e$to[r], e$coef[r], if (nzchar(att)) paste0(", ", att) else ""))
  }
  paste(c(L, "}"), collapse = "\n")
}

#' Moving-block bootstrap stability of the identified graph
#'
#' Refits the graph on moving-block bootstrap resamples (lag order fixed at that of \code{fit}; a supplied \code{cig} is held fixed, a screen is recomputed)
#' and records how often each contemporaneous adjacency, each orientation and each lagged link appears.
#'
#' With \code{resample = "windows"} (the default) blocks of consecutive rows of the window matrix \eqn{(X_t, X_{t-1}, \dots, X_{t-p})} are resampled,
#' so every resampled row is a window that was actually observed. With \code{resample = "series"}, the behaviour up to version 0.4.2, blocks of
#' the raw series are concatenated and the windows are formed afterwards, so that about p / block of the windows contain a join between unrelated blocks.
#'
#' The frequencies measure stability, not the probability that a link or an arrow is correct. In simulations from a fitted model the fit
#' oriented each arrow correctly in about nine series in ten, while the bootstrap of those same series kept the arrow in only 57 to 83 per cent
#' of the resamples: in that calibration bootstrap frequencies substantially understated the reliability of an orientation, and a frequency well below one
#' is not by itself evidence against an arrow.
#' @param fit a \code{gmsvar} object.
#' @param X the data used for \code{fit}.
#' @param B number of resamples.
#' @param block block length.
#' @param seed seed (the caller's random stream is preserved).
#' @param resample \code{"windows"} (default) or \code{"series"}; see Details.
#' @return an object of class \code{gmsvar_boot}, a list with \code{adjacency} (k by k frequencies of a contemporaneous adjacency), \code{direction} (entry [a, b] = frequency with which a -> b is a \emph{compelled} arrow, i.e. identified by the data; the rest of the adjacency frequency is reversible),
#'   \code{lagged} (list over lags of k by k frequencies, entry [i, j] for X_j(t-l) -> X_i(t)), \code{edges} (the contemporaneous links of \code{fit} with the frequency of the adjacency,
#'   of the fitted arrow and of the reversed arrow), \code{B}, \code{block} and \code{resample}.
#' @examples
#' set.seed(1)
#' X <- simulate_svar(svar_example(), 300)
#' fit <- gmsvar(X, p = 2)
#' gmsvar_boot(fit, X, B = 20)
#' @export
gmsvar_boot <- function(fit, X, B = 200, block = 8, seed = 1, resample = c("windows", "series")) {
  resample <- match.arg(resample)
  X <- as.matrix(X); n <- nrow(X); k <- fit$k; p <- fit$p; m <- k * (p + 1); trend <- isTRUE(fit$trend)
  G0 <- if (resample == "windows") window_mat(if (trend) detrend_cols(X) else scale(X, scale = FALSE), p) else NULL
  len <- if (resample == "windows") nrow(G0) else n
  if (block < 1 || block > len) stop(sprintf("block must be between 1 and the number of %s (%d)", if (resample == "windows") "window observations" else "observations", len))
  search <- if (identical(fit$search, "exact")) "full" else fit$search                     # "exact": name used up to 0.4.2
  gam <- if (is.null(fit$ebic_gamma)) 0 else fit$ebic_gamma; rst <- if (is.null(fit$restarts)) 3 else fit$restarts
  old <- if (exists(".Random.seed", envir = globalenv())) get(".Random.seed", envir = globalenv()) else NULL
  on.exit(if (!is.null(old)) assign(".Random.seed", old, envir = globalenv()) else if (exists(".Random.seed", envir = globalenv())) rm(".Random.seed", envir = globalenv()))
  set.seed(seed); dirm <- matrix(0, k, k); adjm <- matrix(0, k, k); adjsum <- matrix(0, k, k); lagm <- replicate(p, matrix(0, k, k), simplify = FALSE)
  for (b in seq_len(B)) {
    st <- sample.int(len - block + 1, ceiling(len / block), replace = TRUE); idx <- unlist(lapply(st, function(s) s:(s + block - 1)))[seq_len(len)]
    if (resample == "series") {
      fb <- gmsvar(X[idx, , drop = FALSE], p = p, trend = trend, cig = if (fit$cig_user) fit$cig else NULL, screen = if (fit$cig_user) "none" else fit$screen, alpha = fit$alpha, search = search, ebic_gamma = gam, restarts = rst)
      par <- fb$parents; comp <- fb$compelled
    } else {
      Gb <- G0[idx, , drop = FALSE]
      E <- if (fit$cig_user) fit$cig else if (fit$screen %in% c("AGL", "ANW", "NW")) screen_graph(NULL, p, k, fit$screen, G = Gb)
           else if (fit$screen != "none") { S <- select_edges(cigts_stats(NULL, p, G = Gb), k, p, fit$screen, fit$alpha); S | t(S) } else NULL
      fb <- if (search == "full") learn_dag(NULL, p, k, E, ebic_gamma = gam, G = Gb) else learn_dag_heur(NULL, p, k, E, rst, ebic_gamma = gam, G = Gb)
      par <- fb$parents; comp <- cpdag_cc(par, k, m)
    }
    for (i in seq_len(k)) for (j in par[[i]]) { lg <- (j - 1) %/% k; col <- (j - 1) %% k + 1
      if (lg == 0) adjm[col, i] <- adjm[i, col] <- 1 else lagm[[lg]][i, col] <- lagm[[lg]][i, col] + 1 }
    adjsum <- adjsum + adjm; adjm[] <- 0; dirm <- dirm + comp
  }
  dimnames(dirm) <- list(fit$names, fit$names); dimnames(adjsum) <- list(fit$names, fit$names)
  adj <- adjsum / B; dir <- dirm / B; e <- svar_edges(fit); e <- e[e$lag == 0, , drop = FALSE]
  ia <- match(e$from, fit$names); ib <- match(e$to, fit$names)
  edges <- data.frame(from = e$from, to = e$to, status = e$status, identified_by = e$identified_by, adjacency = adj[cbind(ia, ib)], arrow = dir[cbind(ia, ib)], reversed = dir[cbind(ib, ia)], row.names = NULL)
  structure(list(adjacency = adj, direction = dir, lagged = lapply(lagm, function(a) { dimnames(a) <- list(fit$names, fit$names); a / B }), edges = edges, B = B, block = block, resample = resample),
            class = "gmsvar_boot")
}

#' @export
print.gmsvar_boot <- function(x, digits = 2, ...) {
  cat(sprintf("Moving-block bootstrap of the graph: %d resamples of %s, blocks of %d\n", x$B, if (identical(x$resample, "series")) "the series" else "window rows", x$block))
  if (nrow(x$edges)) { cat("\nContemporaneous links of the fit (frequency of the adjacency, of the fitted arrow as a compelled arrow, and of the reversed arrow):\n")
    e <- x$edges; for (v in c("adjacency", "arrow", "reversed")) e[[v]] <- round(e[[v]], digits); print(e, row.names = FALSE) } else cat("\nThe fit has no contemporaneous links.\n")
  cat("\nFrequencies measure stability, not the probability that a link is correct; in finite samples they may substantially understate the reliability of an orientation (see ?gmsvar_boot).\n")
  invisible(x)
}
