# The interpolation methods of Nicholas J. Cox's Stata command mipolate
# (1.2.0), which is the core of Stata's xtmipolateu: a missing value of y is
# computed from the nonmissing values of y in the same group, ordered by x.
# Rows with the same x share one value of y, the mean of its nonmissing
# values. See README.md for differences from the Stata command and for
# numerical limitations when extrapolating on absolute clock scales.

.pm_methods <- c("linear", "cubic", "spline", "pchip", "idw", "forward",
                 "backward", "nearest", "groupwise")
.pm_ties    <- c("after", "before", "min", "max")

.pm_error <- function(message, code) {
  stop(structure(class = c("panelmipolate_error", "error", "condition"),
                 list(message = message, call = NULL, code = code)))
}

.pm_check <- function(method, epolate, power, ties) {
  if (!is.character(method) || length(method) != 1L ||
      !tolower(method) %in% .pm_methods)
    .pm_error(paste0("'method' must be one of ",
                     paste(.pm_methods, collapse = ", ")), 198)
  method <- tolower(method)
  if (!is.logical(epolate) || length(epolate) != 1L || is.na(epolate))
    .pm_error("'epolate' must be TRUE or FALSE", 198)
  if (!is.null(ties)) {
    if (method != "nearest")
      .pm_error("'ties' may only be used with the nearest method", 198)
    if (!is.character(ties) || length(ties) != 1L || !ties %in% .pm_ties)
      .pm_error(paste0("'ties' must be one of ",
                       paste(.pm_ties, collapse = ", ")), 198)
  }
  if (!is.null(power) && (!is.numeric(power) || length(power) != 1L ||
                          is.na(power) || power < 0))
    .pm_error("'power' must be a number of 0 or more", 198)
  method
}

# natural cubic spline through (x, y) at u; missing outside x
.pm_spline <- function(x, y, u) {
  n <- length(x)
  z <- rep(NA_real_, length(u))
  if (n < 2L) return(z)
  h <- diff(x)
  s <- numeric(n)                            # second derivatives
  if (n > 2L) {
    a <- h[1:(n - 2)] / 6                    # below the diagonal
    b <- (h[1:(n - 2)] + h[2:(n - 1)]) / 3   # the diagonal
    c <- h[2:(n - 1)] / 6                    # above the diagonal
    r <- diff(y[2:n]) / h[2:(n - 1)] - diff(y[1:(n - 1)]) / h[1:(n - 2)]
    if (n > 3L) for (i in 2:(n - 2)) {       # tridiagonal elimination
      w    <- a[i] / b[i - 1L]
      b[i] <- b[i] - w * c[i - 1L]
      r[i] <- r[i] - w * r[i - 1L]
    }
    m <- numeric(n - 2L)
    m[n - 2L] <- r[n - 2L] / b[n - 2L]
    if (n > 3L) for (i in (n - 3):1)
      m[i] <- (r[i] - c[i] * m[i + 1L]) / b[i]
    s[2:(n - 1)] <- m
  }
  inside <- u >= x[1L] & u <= x[n]
  k  <- pmin(pmax(findInterval(u[inside], x), 1L), n - 1L)
  t  <- u[inside] - x[k]
  hk <- h[k]
  z[inside] <- (s[k] * (hk - t)^3 + s[k + 1L] * t^3) / (6 * hk) +
               (y[k] / hk - s[k] * hk / 6) * (hk - t) +
               (y[k + 1L] / hk - s[k + 1L] * hk / 6) * t
  z
}

.pm_pchip_end <- function(h1, h2, del1, del2) {
  d <- ((2 * h1 + h2) * del1 - h1 * del2) / (h1 + h2)
  if (sign(d) != sign(del1)) {
    d <- 0
  } else if (sign(del1) != sign(del2) && abs(d) > abs(3 * del1)) {
    d <- 3 * del1
  }
  d
}

# piecewise cubic Hermite interpolation of mipolate (extrapolates)
.pm_pchip <- function(x, y, u) {
  n     <- length(x)
  h     <- diff(x)
  delta <- diff(y) / h
  d     <- numeric(n)
  for (k in 2:(n - 1)) {
    if (sign(delta[k - 1L]) * sign(delta[k]) > 0) {
      w1   <- 2 * h[k] + h[k - 1L]
      w2   <- h[k] + 2 * h[k - 1L]
      d[k] <- (w1 + w2) / (w1 / delta[k - 1L] + w2 / delta[k])
    }
  }
  d[1L] <- .pm_pchip_end(h[1L], h[2L], delta[1L], delta[2L])
  d[n]  <- .pm_pchip_end(h[n - 1L], h[n - 2L], delta[n - 1L], delta[n - 2L])
  c <- (3 * delta - 2 * d[-n] - d[-1L]) / h
  b <- (d[-n] - 2 * delta + d[-1L]) / h^2
  k <- pmin(pmax(findInterval(u, x[2:(n - 1)]) + 1L, 1L), n - 1L)
  s <- u - x[k]
  y[k] + s * (d[k] + s * (c[k] + s * b[k]))
}

# carry the last nonmissing value forward
.pm_carry <- function(v) {
  idx <- cummax(ifelse(is.na(v), 0L, seq_along(v)))
  out <- v[pmax(idx, 1L)]
  out[idx == 0L] <- NA
  out
}

# extend z linearly at both ends from the first and the last valid pair
.pm_epolate <- function(x, z) {
  m  <- diff(z) / diff(x)
  ok <- which(!is.na(m))
  if (!length(ok)) return(z)
  obs  <- which(!is.na(z))
  n    <- length(z)
  i    <- ok[1L]
  head <- seq_len(obs[1L] - 1L)
  z[head] <- m[i] * x[head] + (z[i] - m[i] * x[i])
  i    <- ok[length(ok)]
  last <- obs[length(obs)]
  if (last < n) {
    tail    <- (last + 1L):n
    z[tail] <- m[i] * x[tail] + (z[i] - m[i] * x[i])
  }
  z
}

# Lagrange cubic through the two observed rows before and the two after
.pm_cubic <- function(ux, uy, cnt) {
  obs <- !is.na(uy)
  ox  <- rep(ux[obs], cnt[obs])              # observed rows, by x
  oy  <- rep(uy[obs], cnt[obs])
  z   <- uy
  for (j in which(!obs)) {
    lo <- sum(ox < ux[j])                    # rows before
    if (lo < 2L || length(ox) - lo < 2L) next
    xs <- ox[(lo - 1L):(lo + 2L)]
    ys <- oy[(lo - 1L):(lo + 2L)]
    v  <- 0
    for (a in 1:4) {
      o <- setdiff(1:4, a)
      v <- v + ys[a] * prod(ux[j] - xs[o]) / prod(xs[a] - xs[o])
    }
    z[j] <- if (is.finite(v)) v else NA_real_
  }
  z
}

# fill the missing values of one group, given on its distinct x
.pm_group <- function(ux, uy, cnt, method, epolate, power, ties) {
  obs <- !is.na(uy)
  mis <- !obs
  z   <- uy
  if ((!any(obs) || !any(mis)) && (method == "spline" || !any(obs)))
    return(z)
  i <- seq_along(uy)
  if (method == "linear") {
    prev <- .pm_carry(ifelse(obs, i, NA))
    nxt  <- rev(.pm_carry(rev(ifelse(obs, i, NA))))
    j    <- mis & !is.na(prev) & !is.na(nxt)
    lo   <- prev[j]
    hi   <- nxt[j]
    m    <- (uy[hi] - uy[lo]) / (ux[hi] - ux[lo])
    z[j] <- m * ux[j] + (uy[lo] - m * ux[lo])
  } else if (method == "cubic") {
    z <- .pm_cubic(ux, uy, cnt)
  } else if (method == "nearest") {
    prev <- .pm_carry(ifelse(obs, i, NA))
    nxt  <- rev(.pm_carry(rev(ifelse(obs, i, NA))))
    for (j in which(mis)) {
      p <- prev[j]
      q <- nxt[j]
      if (is.na(p) && is.na(q)) next
      if (is.na(p) || is.na(q)) {
        z[j] <- uy[if (is.na(p)) q else p]
        next
      }
      dp <- ux[j] - ux[p]
      dq <- ux[q] - ux[j]
      z[j] <- if (dq < dp) uy[q] else if (dp < dq) uy[p] else
              if (is.null(ties)) (uy[p] + uy[q]) / 2 else
              switch(ties, after = uy[q], before = uy[p],
                     min = min(uy[p], uy[q]), max = max(uy[p], uy[q]))
    }
  } else if (method == "forward") {
    z <- .pm_carry(uy)
  } else if (method == "backward") {
    z <- rev(.pm_carry(rev(uy)))
  } else if (method == "groupwise") {
    v <- unique(uy[obs])
    if (length(v) > 1L)
      .pm_error("different nonmissing values of y within groups", 498)
    z[mis] <- v[1L]
  } else if (method == "spline") {
    if (sum(mis) > 1L)                       # as mipolate: two or more
      z[mis] <- .pm_spline(ux[obs], uy[obs], ux[mis])
  } else if (method == "pchip") {
    if (sum(obs) > 2L)
      z[mis] <- .pm_pchip(ux[obs], uy[obs], ux[mis])
  } else if (method == "idw") {
    p <- if (is.null(power)) 2 else power
    w <- abs(outer(ux[mis], ux[obs], "-"))^(-p)
    z[mis] <- drop(w %*% uy[obs]) / rowSums(w)
  }
  if (epolate && method %in% c("linear", "cubic", "spline"))
    z <- .pm_epolate(ux, z)
  z
}

#' Interpolate and Extrapolate Missing Values like Stata's mipolate
#'
#' Fills the missing values of \code{y} from its nonmissing values in the
#' same group, ordered by \code{x}, with the methods of Nicholas J. Cox's
#' Stata command \code{mipolate} (1.2.0). Rows with the same \code{x} in a
#' group share one value, the mean of their nonmissing values of \code{y}.
#'
#' @param y numeric vector
#'   The values, with missing values as \code{NA}.
#'
#' @param x numeric vector
#'   The positions (e.g. time); rows with a missing \code{x} are not used and
#'   get a missing result. Dates are used as numbers.
#'
#' @param by vector, list of vectors or \code{NULL}, default = \code{NULL}
#'   Group identifiers; every group is interpolated on its own.
#'
#' @param method character scalar, default = \code{"linear"}
#'   One of \code{"linear"}, \code{"cubic"}, \code{"spline"},
#'   \code{"pchip"}, \code{"idw"}, \code{"forward"}, \code{"backward"},
#'   \code{"nearest"} and \code{"groupwise"}; see \code{\link{panelmipolate}}.
#'
#' @param epolate logical scalar, default = \code{FALSE}
#'   Extrapolate linearly at both ends (linear, cubic and spline only).
#'
#' @param power numeric scalar or \code{NULL}, default = \code{NULL}
#'   The power of the inverse distance weights of \code{"idw"} (default 2).
#'
#' @param ties character scalar or \code{NULL}, default = \code{NULL}
#'   With \code{"nearest"}: \code{"after"}, \code{"before"}, \code{"min"}
#'   or \code{"max"} (default: the mean of the two nearest values).
#'
#' @return A numeric vector: the nonmissing values of \code{y} (the mean of
#'   \code{y} for rows with the same \code{x}) and the interpolated values.
#'   To keep each observed value at a repeated time, use
#'   \code{\link{panelmipolate}()} instead.
#'
#' @examples
#' mipolate(c(1, 4, NA, 2, 7, NA, NA), 1:7, method = "spline",
#'          epolate = TRUE)
#'
#' # the methods on one series
#' y <- c(1, 4, NA, 2, 7, NA, NA)
#' sapply(c("linear", "cubic", "pchip", "idw", "forward", "nearest"),
#'        function(m) mipolate(y, 1:7, method = m))
#'
#' # ties of the nearest values, inverse distance weights, groups
#' mipolate(c(10, NA, 20, NA, NA, 40), 1:6, method = "nearest",
#'          ties = "after")
#' mipolate(c(10, NA, 20, NA, 40), 1:5, method = "idw", power = 3)
#' mipolate(c(1, NA, 3, 10, NA, 30), c(1, 2, 3, 1, 2, 3),
#'          by = c(1, 1, 1, 2, 2, 2))
#'
#' @export
mipolate <- function(y, x, by = NULL, method = "linear", epolate = FALSE,
                     power = NULL, ties = NULL) {
  method <- .pm_check(method, epolate, power, ties)
  y <- suppressWarnings(as.numeric(y))
  x <- suppressWarnings(as.numeric(x))
  if (length(x) != length(y))
    .pm_error("'y' and 'x' must have the same length", 198)
  g <- if (is.null(by)) rep(1L, length(y)) else {
    keys <- if (is.list(by)) by else list(by)
    k    <- do.call(paste, c(lapply(keys, function(v) paste0(is.na(v), v)),
                             sep = "\r"))
    match(k, unique(k))
  }
  use <- !is.na(x)
  if (!any(use)) .pm_error("no observations", 2000)
  z <- rep(NA_real_, length(y))
  for (k in unique(g[use])) {
    rows <- which(use & g == k)
    ux   <- sort(unique(x[rows]))
    inv  <- match(x[rows], ux)
    cnt  <- tabulate(inv, length(ux))
    yv   <- y[rows]
    ok   <- !is.na(yv)
    s    <- vapply(split(ifelse(ok, yv, 0), factor(inv, seq_along(ux))),
                   sum, 0)
    c    <- tabulate(inv[ok], length(ux))
    uy   <- ifelse(c > 0, s / c, NA_real_)
    z[rows] <- .pm_group(ux, uy, cnt, method, epolate, power, ties)[inv]
  }
  z
}
