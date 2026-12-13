# reference results of Stata 19 with mipolate 1.2.0 (Cox) and xtmipolateu
# 2.0.0: mipolate_stata.csv holds the results of every method on 42 groups
# of mipolate_data.csv (z1-z18), panel_stata*.csv, stats_stata*.csv and
# summary/missing/filled_stata*.csv the results of three xtmipolateu calls
# on panel_data.csv

rd <- function(f) read.csv(test_path("data", f))

methods <- c("linear", "linear epolate", "cubic", "cubic epolate", "spline",
             "spline epolate", "pchip", "idw", "idw2(1)", "idw2(3)",
             "forward", "backward", "nearest", "nearest ties(after)",
             "nearest ties(before)", "nearest ties(min)",
             "nearest ties(max)")
calls <- list(list(c("c"), "spline", TRUE),
              list(c("c", "reg"), "linear", FALSE),
              list(c("reg", "c"), "pchip", FALSE))
statn <- c("N", "mean", "sd", "min", "max", "N_hat", "mean_hat", "sd_hat",
           "min_hat", "max_hat", "filled")

expect_close <- function(a, b, tol = 1e-9)
  expect_equal(as.numeric(unlist(a)), as.numeric(unlist(b)),
               tolerance = tol)

test_that("mipolate() agrees with Stata's mipolate for every method", {
  d <- rd("mipolate_data.csv")
  o <- rd("mipolate_stata.csv")
  o <- o[match(d$id, o$id), ]
  for (k in seq_along(methods)) {
    if (!paste0("z", k) %in% names(o)) next   # cubic epolate fails in Stata
    w      <- strsplit(methods[k], " ")[[1]]
    method <- w[1]
    power  <- NULL
    ties   <- NULL
    if (startsWith(method, "idw2")) {
      power  <- as.numeric(substr(method, 6, nchar(method) - 1))
      method <- "idw"
    }
    if (length(w) > 1 && startsWith(w[2], "ties"))
      ties <- substr(w[2], 6, nchar(w[2]) - 1)
    z <- mipolate(d$y, d$x, by = d$g, method = method,
                  epolate = "epolate" %in% w, power = power, ties = ties)
    s <- o[[paste0("z", k)]]
    keep <- if (method == "nearest") d$g != 41 else TRUE  # Stata fills an
    expect_close(z[keep], s[keep])                        # empty group
  }
  expect_close(mipolate(d$w, d$x, by = d$g, method = "groupwise"), o$z18)
})

test_that("panelmipolate() agrees with Stata's xtmipolateu", {
  d <- rd("panel_data.csv")
  for (k in 1:3) {
    cl <- calls[[k]]
    r  <- panelmipolate(d, c("y", "z"), c(cl[[1]], "t"), method = cl[[2]],
                        epolate = cl[[3]], generate = "h_", flag = "f_",
                        on_error = "skip")
    o  <- rd(sprintf("panel_stata%d.csv", k))
    o  <- o[match(r$data$id, o$id), ]
    vs <- if (k == 3) "y" else c("y", "z")   # pchip of z fails in Stata
    for (v in vs) {
      expect_close(r$data[[paste0("h_", v)]], o[[paste0("h_", v)]])
      expect_close(r$data[[paste0("f_", v)]], o[[paste0("f_", v)]])
    }
    s <- rd(sprintf("stats_stata%d.csv", k))
    s <- s[s$variable %in% vs, ]
    q <- r$stats[r$stats$variable %in% vs, ]
    expect_equal(as.character(unlist(q[cl[[1]]])),
                 as.character(unlist(s[cl[[1]]])))
    expect_close(q[statn], s[statn])
    n <- length(vs)
    expect_close(r$summary[1:n, 2:6],
                 rd(sprintf("summary_stata%d.csv", k))[1:n, 1:5], 1e-6)
    expect_close(r$missing[vs], rd(sprintf("missing_stata%d.csv", k))[, 1:n])
    expect_close(r$filled[vs], rd(sprintf("filled_stata%d.csv", k))[, 1:n])
  }
})

test_that("observed values stay and rows limit use and change", {
  d <- rd("panel_data.csv")
  r <- panelmipolate(d, "y", c("c", "t"), method = "pchip")
  o <- !is.na(d$y)
  expect_equal(r$data$y[o], d$y[o])
  expect_equal(sum(is.na(r$data$y)), r$summary$remaining)
  r <- panelmipolate(d, "y", c("c", "t"), rows = t >= 2005)
  expect_equal(r$data$y[d$t < 2005], d$y[d$t < 2005])
  expect_equal(r$info$rows, sum(d$t >= 2005))
})

test_that("a single series and the examples of Stata's help file", {
  d <- data.frame(t = 1:7, y = c(1, 4, NA, 2, 7, NA, NA))
  r <- panelmipolate(d, "y", "t", method = "linear", epolate = TRUE)
  expect_equal(r$data$y, c(1, 4, 3, 2, 7, 12, 17))
  expect_equal(r$info$N_groups, 1L)
  expect_equal(mipolate(d$y, d$t, method = "pchip"), c(1, 4, 3, 2, 7, 10, -7))
  expect_equal(mipolate(d$y, d$t, method = "spline")[3], 2.625)
  x <- read.csv(system.file("extdata", "xtline1.csv",
                            package = "rpanelmipolate"))
  x$day <- as.Date(x$day)
  r <- panelmipolate(x, "calories", c("person", "day"))
  expect_equal(unlist(r$summary[c("missing", "filled", "remaining")],
                      use.names = FALSE), c(282, 278, 4))
  expect_equal(r$filled$calories[match(c("Tess", "Sam", "Arnold"),
                                       r$filled$person)], c(92, 93, 93))
  r <- panelmipolate(x, "calories", c("person", "day"), method = "spline",
                     epolate = TRUE)
  expect_equal(r$summary$filled, 282)
})

test_that("errors carry Stata's codes", {
  d <- rd("panel_data.csv")
  code <- function(expr) tryCatch(expr, panelmipolate_error = function(e)
    e$code)
  expect_equal(code(panelmipolate(d, "y", c("c", "t"), method = "nearest",
                                  ties = "up")), 198)
  expect_equal(code(panelmipolate(d, "y", c("c", "t"), ties = "min")), 198)
  expect_equal(code(panelmipolate(d, "nope", c("c", "t"))), 111)
  expect_equal(code(panelmipolate(d, "reg", c("c", "t"))), 109)
  expect_equal(code(panelmipolate(d, "y", c("c", "t"), generate = "")), 110)
  d$w <- as.numeric(d$c)
  d$w[1] <- 99
  expect_equal(code(panelmipolate(d, "w", c("c", "t"),
                                  method = "groupwise")), 498)
  w <- character()
  r <- withCallingHandlers(
    panelmipolate(d, c("w", "y"), c("c", "t"), method = "groupwise",
                  on_error = "warn"),
    warning = function(e) {
      w <<- c(w, conditionMessage(e))
      invokeRestart("muffleWarning")
    })
  expect_length(w, 2L)                     # y differs within panels too
  expect_true(all(r$summary$rc == 498))
})

test_that("text IDs read in the native encoding are accepted", {
  f <- tempfile(fileext = ".csv")
  writeLines(c("q,t,y", "Čáslav,1,1", "Čáslav,2,",
               "Čáslav,3,3", "Brno,1,2", "Brno,2,", "Brno,3,6"),
             f, useBytes = TRUE)
  d <- read.csv(f)
  unlink(f)
  r <- panelmipolate(d, "y", c("q", "t"))
  expect_equal(r$data$y, c(1, 2, 3, 2, 4, 6))
  expect_equal(r$missing$q, c("Brno", "Čáslav"))
  d$q <- enc2utf8(d$q)
  expect_equal(panelmipolate(d, "y", c("q", "t"))$data$y, c(1, 2, 3, 2, 4, 6))
})

test_that("composite panels with missing IDs follow Stata's order", {
  d <- data.frame(p = rep(c(1, NA, 0), each = 3),
                  q = rep(c("B", "A", "A"), each = 3), t = rep(1:3, 3),
                  y = c(10, NA, 30, 40, NA, NA, 1, 2, 3))
  for (o in list(seq_len(9), c(7:9, 1:3, 4:6), c(5, 9, 1, 3, 8, 2, 6, 4, 7))) {
    r <- panelmipolate(d[o, ], "y", c("p", "q", "t"))
    expect_equal(r$missing$y, c(0, 1, 2))
    expect_equal(r$filled$y, c(0, 1, 0))
  }
})

test_that("date-times are measured in milliseconds, as Stata's %tc", {
  t <- as.POSIXct("2026-01-01", tz = "UTC") + c(0, 3600, 7200)
  d <- data.frame(t = t, y = c(10, NA, 30))
  expect_equal(panelmipolate(d, "y", "t", method = "nearest")$data$y,
               c(10, 20, 30))
})

test_that("date-times follow the clock across daylight-saving changes", {
  for (day in c("2020-03-29", "2020-10-25")) {
    stamp <- c(paste(day, c("00:30", "03:30", "06:30")), NA)
    t <- as.POSIXct(stamp, format = "%Y-%m-%d %H:%M", tz = "Europe/Prague")
    d <- data.frame(t = t, y = c(10, NA, 30, 99))
    for (m in c("nearest", "linear")) {
      r <- panelmipolate(d, "y", "t", method = m, flag = "f_")
      expect_equal(r$data$y, c(10, 20, 30, 99))
      expect_equal(r$data$f_y, c(0, 1, 0, NA))
      expect_identical(r$data$t, t)
    }
    attr(d$t, "tzone") <- "UTC"
    expected <- if (day == "2020-03-29") 10 else 30
    expect_equal(panelmipolate(d, "y", "t", method = "nearest")$data$y[2],
                 expected)
  }
})

test_that("the repeated hour has duplicate clock times, down to milliseconds", {
  t <- as.POSIXct("2020-10-25 00:30:00", tz = "UTC") +
       c(0, 3600, 3600.001, 3600.002, NA)
  attr(t, "tzone") <- "Europe/Prague"
  d <- data.frame(t = t, y = c(10, 30, NA, 40, NA))
  r <- panelmipolate(d, "y", "t", method = "nearest")
  expect_equal(r$data$y, c(10, 30, 30, 40, NA))
})
