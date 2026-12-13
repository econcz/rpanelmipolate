#' Interpolate and Extrapolate Missing Values in Time Series and
#' Multidimensional Panels
#'
#' Fills the missing values of selected variables along the last dimension of
#' a data frame, separately within every combination of the preceding
#' dimensions (the panels), with the methods of Nicholas J. Cox's Stata
#' command \code{mipolate}. Observed values are never changed. The function
#' is the R version of Stata's \code{xtmipolateu} (2.0.2) and corresponds to
#' the Python package \pkg{pypanelmipolate} and the Julia package
#' \pkg{PanelMipolate.jl}.
#'
#' Within every panel, the values are ordered by the time variable; where
#' several rows share one time, their nonmissing values are averaged. A
#' missing value is then filled as follows:
#' \describe{
#'   \item{\code{"linear"}}{the line through the nearest observed values
#'     before and after (none beyond the first and last observation);}
#'   \item{\code{"cubic"}}{the cubic through the two observed values before
#'     and the two after;}
#'   \item{\code{"spline"}}{the natural cubic spline through all observed
#'     values, within their range and only if a panel has more than one
#'     missing time (as in \code{mipolate});}
#'   \item{\code{"pchip"}}{the shape-preserving piecewise cubic Hermite
#'     interpolation, extrapolated by its end polynomials (panels with at
#'     least three observed times);}
#'   \item{\code{"idw"}}{the mean of all observed values weighted by their
#'     distance to the power \code{-power};}
#'   \item{\code{"forward"}, \code{"backward"}}{the last observed value
#'     before (after);}
#'   \item{\code{"nearest"}}{the nearest observed value, \code{ties}
#'     deciding between two equally near values;}
#'   \item{\code{"groupwise"}}{the only nonmissing value of the panel.}
#' }
#' With \code{epolate = TRUE}, linear, cubic and spline results are
#' extrapolated linearly from the first and the last two completed values.
#'
#' Panels are sorted by the panel variables. Factors follow their levels;
#' text follows UTF-8 byte order. A missing ID forms a panel of its own
#' and sorts last. An empty string sorts first. Rows with a missing time
#' or outside \code{rows} are neither used nor changed.
#'
#' On a fine time grid, extrapolating a spline on a large absolute clock
#' scale can lose precision. Use numeric offsets from a nearby origin.
#'
#' @param data data frame
#'   The data; a completed copy is returned.
#'
#' @param vars character vector
#'   The numeric variables to complete.
#'
#' @param dimensions character vector
#'   The panel variables followed by the time variable (numeric, \code{Date},
#'   \code{POSIXt} or \code{difftime}); with one name, the data form a single
#'   series. Date-times use local clock readings in the variable's time zone
#'   (the system time zone if unspecified). Repeated clock readings count as
#'   one time. For elapsed time, set the time zone to UTC first.
#'
#' @param method character scalar, default = \code{"linear"}
#'   \code{"linear"}, \code{"cubic"}, \code{"spline"}, \code{"pchip"},
#'   \code{"idw"}, \code{"forward"}, \code{"backward"}, \code{"nearest"} or
#'   \code{"groupwise"}.
#'
#' @param epolate logical scalar, default = \code{FALSE}
#'   Extrapolate linear, cubic and spline results linearly.
#'
#' @param power numeric scalar or \code{NULL}, default = \code{NULL}
#'   The power of \code{"idw"} (default 2; Stata's \code{idw2(#)}).
#'
#' @param ties character scalar or \code{NULL}, default = \code{NULL}
#'   \code{"after"}, \code{"before"}, \code{"min"} or \code{"max"}; only
#'   with \code{"nearest"} (default: the mean of the two values).
#'
#' @param generate character scalar or \code{NULL}, default = \code{NULL}
#'   A prefix: the completed series are stored in new variables and the
#'   original variables are kept.
#'
#' @param flag character scalar or \code{NULL}, default = \code{NULL}
#'   A prefix: new 0/1 variables mark the filled values (\code{NA} in
#'   the rows that are not used, as in Stata).
#'
#' @param rows logical vector, expression or \code{NULL}, default =
#'   \code{NULL}
#'   The rows to use, the equivalent of Stata's \code{if} and \code{in}: a
#'   logical vector with one element per row or an expression evaluated in
#'   \code{data} (for example \code{year >= 2000}); missing values count as
#'   \code{FALSE}. The other rows are neither used nor changed.
#'
#' @param on_error character scalar, default = \code{"stop"}
#'   What happens when a variable cannot be completed (e.g.
#'   \code{"groupwise"} with different values in a panel): \code{"stop"}
#'   signals an error, \code{"warn"} warns and continues, \code{"skip"}
#'   continues silently; the summary records the error code in \code{rc}.
#'
#' @return An object of class \code{"panelmipolate"}, a list with
#' \describe{
#'   \item{\code{data}}{the completed data;}
#'   \item{\code{summary}}{per variable \code{N} (rows used),
#'     \code{missing}, \code{filled}, \code{remaining}, \code{share}
#'     (filled / missing) and \code{rc};}
#'   \item{\code{missing}, \code{filled}}{the panel variables and the
#'     number of missing and filled values per panel and variable (Stata's
#'     \code{r(missing)} and \code{r(filled)});}
#'   \item{\code{stats}}{per variable and panel \code{N}, \code{mean},
#'     \code{sd}, \code{min}, \code{max} of the original series, the same of
#'     the completed series (\code{_hat}) and the number of filled values
#'     (the table of Stata's \code{export()});}
#'   \item{\code{info}}{the method, its options, the variables, the panel
#'     and time variables, the number of panels and of rows used.}
#' }
#' Errors are conditions of class \code{"panelmipolate_error"} with the
#' code of the corresponding Stata error in \code{code}.
#'
#' @examples
#' # A clock-time midpoint across the spring daylight-saving change
#' t <- as.POSIXct(paste("2020-03-29", c("00:30", "03:30", "06:30")),
#'                 tz = "Europe/Prague")
#' a <- data.frame(t = t, y = c(10, NA, 30))
#' local_time <- panelmipolate(a, "y", "t", method = "nearest")
#' attr(a$t, "tzone") <- "UTC"
#' elapsed <- panelmipolate(a, "y", "t", method = "nearest")
#' stopifnot(local_time$data$y[2] == 20, elapsed$data$y[2] == 10)
#'
#' # Daily observations for several people
#' d <- read.csv(system.file("extdata", "xtline1.csv",
#'                           package = "rpanelmipolate"))
#' d$day <- as.Date(d$day)
#' r <- panelmipolate(d, "calories", c("person", "day"))
#' r
#' r$filled
#' r <- panelmipolate(d, "calories", c("person", "day"), method = "spline",
#'                    epolate = TRUE, generate = "c_", flag = "f_")
#' head(r$data)
#' panelmipolate(d, "calories", c("person", "day"), method = "nearest")$stats
#'
#' # a subset of rows and two panel dimensions
#' r <- panelmipolate(d, "calories", c("person", "day"),
#'                    rows = day <= as.Date("2002-06-30"))
#' r$summary
#' d$half <- as.integer(d$day > as.Date("2002-06-30"))
#' panelmipolate(d, "calories", c("person", "half", "day"),
#'               method = "pchip")$missing
#'
#' # constants of a panel; a variable that cannot be completed is reported
#' g <- data.frame(country = rep(c("CZ", "SK"), each = 4),
#'                 year = rep(2020:2023, 2),
#'                 region = c(1, NA, 1, NA, NA, 2, NA, 2),
#'                 eu = c(1, 1, NA, 1, NA, 1, 1, 0))
#' r <- panelmipolate(g, c("region", "eu"), c("country", "year"),
#'                    method = "groupwise", on_error = "skip")
#' r$summary
#'
#' @references
#' Cox, N. J. (2015). MIPOLATE: Stata module to interpolate values.
#' Statistical Software Components, Boston College Department of Economics.
#'
#' Fritsch, F. N., & Carlson, R. E. (1980). Monotone piecewise cubic
#' interpolation. \emph{SIAM Journal on Numerical Analysis}, 17(2), 238--246.
#'
#' @seealso \code{\link{mipolate}}; the Stata command \code{xtmipolateu}
#' (\url{https://github.com/econcz/stata-xtmipolateu}), the Python package
#' \code{pypanelmipolate} (\url{https://github.com/econcz/pypanelmipolate})
#' and the Julia package \code{PanelMipolate.jl}
#' (\url{https://github.com/econcz/PanelMipolate.jl}).
#' @export
panelmipolate <- function(data, vars, dimensions, method = "linear",
                          epolate = FALSE, power = NULL, ties = NULL,
                          generate = NULL, flag = NULL, rows = NULL,
                          on_error = "stop") {
  if (!is.data.frame(data)) .pm_error("'data' must be a data frame", 198)
  rows <- .pm_rows(data, substitute(rows), parent.frame())
  data <- as.data.frame(data)
  vars <- as.character(vars)
  dims <- as.character(dimensions)
  if (!length(vars) || !length(dims))
    .pm_error("'vars' and 'dimensions' are required", 198)
  miss <- setdiff(c(vars, dims), names(data))
  if (length(miss)) .pm_error(paste("variable", miss[1L], "not found"), 111)
  t   <- dims[length(dims)]
  ids <- dims[-length(dims)]
  if (length(intersect(vars, dims)) || anyDuplicated(dims))
    .pm_error(paste("a variable may not be a dimension, and the dimensions",
                    "must differ"), 198)
  if (!is.character(on_error) || length(on_error) != 1L ||
      !on_error %in% c("stop", "warn", "skip"))
    .pm_error("'on_error' must be \"stop\", \"warn\" or \"skip\"", 198)
  method <- .pm_check(method, epolate, power, ties)
  for (v in c(vars, t)) {
    x <- data[[v]]
    if (!(is.numeric(x) || (is.logical(x) && all(is.na(x))) ||
          (v == t && inherits(x, c("Date", "POSIXt", "difftime")))))
      .pm_error(paste(v, "must be numeric"), 109)
  }
  for (pre in list(generate, flag)) {
    if (!is.null(pre)) {
      taken <- intersect(paste0(pre, vars), names(data))
      if (length(taken))
        .pm_error(paste("variable", taken[1L], "already defined"), 110)
    }
  }
  if (inherits(data[[t]], "POSIXt")) {
    # Stata's %tc counts local clock milliseconds since 1 January 1960.
    lt  <- as.POSIXlt(data[[t]])
    day <- as.numeric(as.Date(lt)) + 3653
    x   <- day * 86400000 + (lt$hour * 60 + lt$min) * 60000 +
           round(lt$sec * 1000)
  } else {
    x <- as.numeric(data[[t]])
    if (inherits(data[[t]], "Date")) x <- x + 3653 # days since 1960, as %td
  }
  use <- rows & !is.na(x)
  if (!any(use)) .pm_error("no observations", 2000)
  n   <- nrow(data)
  if (length(ids)) {
    iv  <- lapply(data[ids], function(v)       # text in UTF-8: radix sort
                  if (is.character(v)) enc2utf8(v) else v)
    o   <- do.call(order, c(unname(iv), list(na.last = TRUE,
                                             method  = "radix")))
    key <- do.call(paste, c(lapply(iv, function(v)
                                   paste0(is.na(v), "\r", v)), sep = "\n"))
    g   <- match(key, unique(key[o]))
  } else {
    g <- rep(1L, n)
  }
  panels <- sort(unique(g[use]))
  index  <- if (length(ids)) {
    p <- data[match(panels, g), ids, drop = FALSE]
    rownames(p) <- NULL
    p
  } else data.frame(panel = 1L)
  label <- paste0(method, if (epolate && method %in% c("linear", "cubic",
                                                       "spline")) " epolate")
  out   <- data
  summ  <- data.frame(variable = vars, N = sum(use), missing = 0L,
                      filled = 0L, remaining = 0L, share = NA_real_, rc = 0L)
  nmis  <- nfil <- index
  stats <- list()
  for (k in seq_along(vars)) {
    v  <- vars[k]
    y  <- as.numeric(data[[v]])
    rc <- 0L
    z  <- tryCatch(
      mipolate(ifelse(use, y, NA), ifelse(use, x, NA), by = g,
               method = method, epolate = epolate, power = power,
               ties = ties),
      panelmipolate_error = function(e) {
        if (on_error == "stop")
          .pm_error(paste0(v, ": ", conditionMessage(e)), e$code)
        if (on_error == "warn")
          warning(paste0(v, ": mipolate failed (", conditionMessage(e), ")"),
                  call. = FALSE)
        rc <<- as.integer(e$code)
        rep(NA_real_, n)
      })
    m0 <- use & is.na(y)
    f0 <- m0 & !is.na(z)
    cv <- ifelse(f0, z, y)
    out[[if (is.null(generate)) v else paste0(generate, v)]] <- cv
    if (!is.null(flag))                      # missing outside the rows
      out[[paste0(flag, v)]] <- ifelse(use, as.integer(f0), NA_integer_)
    n0 <- sum(m0)
    n1 <- sum(f0)
    summ[k, -1L] <- list(sum(use), n0, n1, n0 - n1,
                         if (n0) n1 / n0 else NA_real_, rc)
    nmis[[v]] <- vapply(panels, function(p) sum(m0 & g == p), 0L)
    nfil[[v]] <- vapply(panels, function(p) sum(f0 & g == p), 0L)
    for (j in seq_along(panels)) {
      s <- use & g == panels[j]
      stats[[length(stats) + 1L]] <- data.frame(
        variable = v, index[j, , drop = FALSE],
        .pm_st(y[s], ""), .pm_st(cv[s], "_hat"),
        filled = sum(f0[s]), check.names = FALSE)
    }
  }
  stats <- do.call(rbind, stats)
  rownames(stats) <- NULL
  info <- list(method = label, epolate = epolate, power = power,
               ties = ties, vars = vars, panelvars = ids, timevar = t,
               N_groups = length(panels), rows = sum(use))
  structure(list(data = out, summary = summ, missing = nmis,
                 filled = nfil, stats = stats, info = info),
            class = "panelmipolate")
}

.pm_rows <- function(data, expr, env) {
  n <- nrow(data)
  if (is.null(expr)) return(rep(TRUE, n))
  r <- eval(expr, data, env)
  if (is.null(r)) return(rep(TRUE, n))
  if (!is.logical(r) || length(r) != n)
    .pm_error(paste("'rows' must be NULL, a logical vector with one value",
                    "per row or an expression evaluated in 'data'"), 198)
  r & !is.na(r)
}

.pm_st <- function(a, suffix) {
  a <- a[!is.na(a)]
  s <- if (!length(a)) list(0L, NA_real_, NA_real_, NA_real_, NA_real_) else
       list(length(a), mean(a), if (length(a) > 1L) stats::sd(a) else
            NA_real_, min(a), max(a))
  names(s) <- paste0(c("N", "mean", "sd", "min", "max"), suffix)
  as.data.frame(s)
}

#' @export
print.panelmipolate <- function(x, ...) {
  i <- x$info
  cat(sprintf("panelmipolate: %s on %d variable(s) in %d panel(s)\n",
              i$method, length(i$vars), i$N_groups))
  print(x$summary, row.names = FALSE, ...)
  invisible(x)
}
