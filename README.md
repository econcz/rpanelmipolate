# rpanelmipolate — Interpolate and Extrapolate Missing Values in Time Series and Panels

**rpanelmipolate** fills the missing values of selected variables along the time dimension within every panel of a data set, with the methods of Nicholas J. Cox's Stata command `mipolate` 1.2.0: **linear**, **cubic**, natural cubic **spline**, shape-preserving piecewise cubic Hermite (**pchip**), inverse distance weighting (**idw**), **forward**, **backward**, **nearest** and **groupwise**, with optional linear **extrapolation** of linear, cubic and spline results. The methods are implemented in base R and tested against Stata/MP 19. Observed values are never changed. The completed series replace the variables or are stored in new variables with a prefix; optional 0/1 variables mark the filled values. The result reports how many values were missing and filled — in total and per panel — and the statistics of the original and the completed series per panel.

Version 2.0.2 corresponds to Stata's [`xtmipolateu`](https://github.com/econcz/stata-xtmipolateu) 2.0.2, to the Python package [pypanelmipolate](https://github.com/econcz/pypanelmipolate) 2.0.2 and to the Julia package [PanelMipolate.jl](https://github.com/econcz/PanelMipolate.jl) 2.0.2; it complements [rpanelauto](https://github.com/econcz/rpanelauto) (Stata: [`xtarimau`](https://github.com/econcz/stata-xtarimau) and [`xtetsu`](https://github.com/econcz/stata-xtetsu)) and [rpanelrev](https://github.com/econcz/rpanelrev) (Stata: [`xtrevu`](https://github.com/econcz/stata-xtrevu)). Changes between versions are listed in [NEWS.md](https://github.com/econcz/rpanelmipolate/blob/main/NEWS.md).

## Contents

- [Installation](#installation)
- [Quick Start](#quick-start)
- [How rpanelmipolate Works](#how-rpanelmipolate-works): [In Plain Terms](#in-plain-terms), [Notation](#notation), [Repeated Times](#repeated-times), [The Methods](#the-methods), [Extrapolation](#extrapolation), [Panels and Rows](#panels-and-rows), [The Results](#the-results)
- [Examples](#examples):
  [1. A Panel with Gaps](#1-a-panel-with-gaps),
  [2. The Methods on One Series](#2-the-methods-on-one-series),
  [3. Spline with Extrapolation, New Variables and Flags](#3-spline-with-extrapolation-new-variables-and-flags),
  [4. Nearest Values and Ties](#4-nearest-values-and-ties),
  [5. Inverse Distance Weights](#5-inverse-distance-weights),
  [6. Carrying Values Forward and Backward](#6-carrying-values-forward-and-backward),
  [7. Constants of a Panel and Failing Variables](#7-constants-of-a-panel-and-failing-variables),
  [8. Statistics of the Original and the Completed Series](#8-statistics-of-the-original-and-the-completed-series),
  [9. A Subset of Rows](#9-a-subset-of-rows),
  [10. Repeated Times](#10-repeated-times),
  [11. Several Panel Dimensions](#11-several-panel-dimensions),
  [12. Vectors and Groups: `mipolate()`](#12-vectors-and-groups-mipolate),
  [13. The Examples of Stata's `xtmipolateu`](#13-the-examples-of-statas-xtmipolateu)
- [User Reference](#user-reference)
- [Warnings and Troubleshooting](#warnings-and-troubleshooting)
- [Correspondence with Python, Julia and Stata](#correspondence-with-python-julia-and-stata)
- [Limitations](#limitations)
- [What's New in 2.0.2](#whats-new-in-202)
- [What's New in 2.0.1](#whats-new-in-201)
- [Citing](#citing) · [Acknowledgments](#acknowledgments) · [Bibliography](#bibliography) · [License](#license)

## Installation

```r
# install.packages("remotes")
remotes::install_github("econcz/rpanelmipolate@v2.0.2")
```

or, from the conda channel `ilyabolotov`,

```bash
conda install -c ilyabolotov r-rpanelmipolate=2.0.2
```

The package requires R ≥ 4.3 and no other packages. The tests use testthat.

## Quick Start

```r
library(rpanelmipolate)

mipolate(c(1, 4, NA, 2, 7, NA, NA), 1:7, method = "spline", epolate = TRUE)
# [1]  1.000  4.000  2.625  2.000  7.000 12.000 17.000
```

`mipolate()` completes one series (or several groups of it); `panelmipolate()` completes the variables of a data frame panel by panel and reports what it did.

## How rpanelmipolate Works

### In Plain Terms

Economic and statistical series often have gaps: a year without a survey, a country that did not report, a product that was not sold. Many methods need complete series, and the gaps have to be filled from the neighboring values of the same series. `panelmipolate()` does this for every series of a panel at once — every country, firm or person separately — and tells you exactly how many values it filled and how the series changed. It is the R version of Stata's `xtmipolateu`, which runs Cox's `mipolate` by panel.

### Notation

Within one panel, let x₁ < x₂ < … < xₙ be the distinct times (positions) of the rows used and yᵢ the value at xᵢ. A time is *observed* if yᵢ is not missing and *missing* otherwise. For a missing time x, let (x₋, y₋) be the nearest observed time before x and (x₊, y₊) the nearest observed time after x; x₋₂ and x₊₂ are the second nearest ones.

### Repeated Times

Where several rows of a panel share one time, their nonmissing values are averaged, and the average is the value of that time; all these rows receive the same completed value. This is what `mipolate` does, and it makes panels with duplicate times usable without aggregating them first (see [Example 10](#10-repeated-times)).

### The Methods

A missing time x is filled as follows:

| Method | The value at a missing `x` | Before the first and after the last observed time |
|---|---|---|
| `linear` (default) | y₋ + (x − x₋)(y₊ − y₋)/(x₊ − x₋) | missing |
| `cubic` | the Lagrange cubic through (x₋₂, y₋₂), (x₋, y₋), (x₊, y₊), (x₊₂, y₊₂) | missing |
| `spline` | the natural cubic spline through all observed times (only if a panel has more than one missing time) | missing |
| `pchip` | the piecewise cubic Hermite interpolation through all observed times (at least three) | extrapolated by the end polynomials |
| `idw` | Σ wᵢyᵢ / Σ wᵢ with wᵢ = \|x − xᵢ\|^(−p) over all observed times; p = `power` (default 2) | extrapolated |
| `forward` | y₋ | after the last observed time only |
| `backward` | y₊ | before the first observed time only |
| `nearest` | the value of the nearest observed time; between two equally near, `ties` decides (`after` = y₊, `before` = y₋, `min`, `max`; default their mean) | extrapolated |
| `groupwise` | the only nonmissing value of the panel (an error if there are several) | extrapolated |

**Cubic.** The interpolating cubic is evaluated in Lagrange form; if one of the four points is absent (near the ends of a series), the value stays missing.

**Spline.** The natural cubic spline has second derivatives zero at the first and last observed times; it is computed with the tridiagonal system of Stata's `spline3()` and evaluated only within the observed range. As in `mipolate`, a panel in which only one time is missing is not filled by `spline`.

**Pchip.** The slopes dᵢ at the observed times are the weighted harmonic means of the neighboring secant slopes δᵢ₋₁ and δᵢ when these have the same sign, and zero otherwise (Fritsch and Carlson, 1980; Fritsch and Butland, 1984); the end slopes use the three-point formula with the shape-preserving corrections of Moler (2004). The Hermite polynomial of the interval containing x — the first or the last one beyond the ends — gives the value. The method preserves monotonicity and does not overshoot within the observed range.

**Nearest.** Distances are measured in x; a missing time beyond the ends takes the value of the first or last observed time.

### Extrapolation

With `epolate = TRUE`, linear, cubic and spline results are extrapolated linearly: the values before the first completed time lie on the line through the first two consecutive completed values, those after the last on the line through the last two. The other methods ignore `epolate`, as in Stata: pchip, idw, nearest and groupwise extrapolate by themselves, and forward and backward fill only in their direction.

### Panels and Rows

The `dimensions` name the panel variables followed by the time variable; with one name, the data form a single series. The time variable may be numeric, a `Date` or a date-time (`POSIXct`, measured in milliseconds since January 1, 1960, as Stata's `%tc`). Panels are sorted by the panel variables. A missing ID forms a panel of its own and sorts last. The empty string sorts first. Stata represents a missing string by the empty string, so use the same representation when comparing panel order. Factors follow their levels, so compare them with Stata's numeric codes, not its value labels. Character IDs are sorted in UTF-8 byte order. Rows with a missing time are neither used nor changed, nor are rows outside `rows`.

Date-times are read as shown on the clock in the variable's time zone (the system time zone if unspecified). For example, in Prague on March 29 and October 25, 2020, 03:30 is halfway between 00:30 and 06:30 by the clock. With values 10, `NA`, 30, both `nearest` and `linear` give 20 on both dates. When the clock goes back, two occurrences of the same clock reading count as one time. To measure elapsed time instead, set the display zone of the `POSIXct` variable to UTC first (`attr(d$t, "tzone") <- "UTC"`).

### The Results

For every variable, `panelmipolate()` counts the rows used (`N`), the missing values among them (`missing`), the filled values (`filled`), the values that remain missing (`remaining`), the share filled (`filled / missing`) and the error code (`rc`, 0 if the variable was completed). The same counts per panel are in `missing` and `filled`. The table `stats` gives, per variable and panel, the number of observations, the mean, the standard deviation, the minimum and the maximum of the original series and of the completed one, and the number of filled values — the table that Stata's `export()` option writes.

## Examples

Examples 1, 3, 8, 9 and 11 use Stata's `xtline1` data (calories consumed by three persons on the 365 days of 2002) with every fifth and every fourteenth value removed, as in the help file of Stata's `xtmipolateu`; the file is installed with the package. Each example is self-contained after the lines

```r
library(rpanelmipolate)

d <- read.csv(system.file("extdata", "xtline1.csv", package = "rpanelmipolate"))
d$day <- as.Date(d$day)
```

and the output shown was produced by running it with rpanelmipolate 2.0.2.

### 1. A Panel with Gaps

```r
r <- panelmipolate(d, "calories", c("person", "day"))
r
r$filled
```

```
panelmipolate: linear on 1 variable(s) in 3 panel(s)
 variable    N missing filled remaining     share rc
 calories 1095     282    278         4 0.9858156  0
  person calories
1 Arnold       93
2    Sam       93
3   Tess       92
```

Four values remain missing: they lie after the last observed day of a person, where linear interpolation has no neighbor.

### 2. The Methods on One Series

```r
x <- 1:7
y <- c(1, 4, NA, 2, 7, NA, NA)
m <- c("linear", "cubic", "spline", "pchip", "idw", "forward", "backward",
       "nearest")
t <- t(sapply(m, function(k) mipolate(y, x, method = k)))
t <- rbind(t, "spline, epolate" = mipolate(y, x, method = "spline",
                                           epolate = TRUE))
colnames(t) <- x
round(t, 3)
```

```
                1 2     3 4 5     6      7
linear          1 4 3.000 2 7    NA     NA
cubic           1 4 2.667 2 7    NA     NA
spline          1 4 2.625 2 7    NA     NA
pchip           1 4 3.000 2 7 10.00 -7.000
idw             1 4 3.200 2 7  5.76  5.036
forward         1 4 4.000 2 7  7.00  7.000
backward        1 4 2.000 2 7    NA     NA
nearest         1 4 3.000 2 7  7.00  7.000
spline, epolate 1 4 2.625 2 7 12.00 17.000
```

At time 3, the nearest values 4 and 2 are equally near, so `nearest` takes their mean. The pchip extrapolation shows why values beyond the ends should be checked: the end polynomial turns down after time 6.

### 3. Spline with Extrapolation, New Variables and Flags

```r
r <- panelmipolate(d, "calories", c("person", "day"), method = "spline",
                   epolate = TRUE, generate = "c_", flag = "f_")
print(r$summary, row.names = FALSE)
head(r$data)
table(r$data$f_calories)
```

```
 variable    N missing filled remaining share rc
 calories 1095     282    282         0     1  0
  person        day calories c_calories f_calories
1   Tess 2002-01-01   3700.0   3700.000          0
2   Tess 2002-01-02   3700.0   3700.000          0
3   Tess 2002-01-03   3718.0   3718.000          0
4   Tess 2002-01-04   3702.4   3702.400          0
5   Tess 2002-01-05       NA   3676.815          1
6   Tess 2002-01-06   3655.8   3655.800          0

  0   1
813 282
```

The original variable is kept; `c_calories` holds the completed series and `f_calories` marks the 282 filled values.

### 4. Nearest Values and Ties

```r
x <- 1:6
y <- c(10, NA, 20, NA, NA, 40)
t <- rbind(nearest = mipolate(y, x, method = "nearest"),
           t(sapply(c("after", "before", "min", "max"),
                    function(s) mipolate(y, x, method = "nearest", ties = s))))
colnames(t) <- x
t
```

```
         1  2  3  4  5  6
nearest 10 15 20 20 40 40
after   10 20 20 20 40 40
before  10 10 20 20 40 40
min     10 10 20 20 40 40
max     10 20 20 20 40 40
```

Only time 2 is a tie (10 and 20 are both one step away); times 4 and 5 have a unique nearest value.

### 5. Inverse Distance Weights

```r
x <- 1:5
y <- c(10, NA, 20, NA, 40)
t <- t(sapply(1:3, function(p) mipolate(y, x, method = "idw", power = p)))
dimnames(t) <- list(1:3, x)
round(t, 3)
```

```
   1      2  3      4  5
1 10 18.571 20 27.143 40
2 10 16.316 20 28.947 40
3 10 15.455 20 29.636 40
```

All observed values contribute; a higher `power` gives the nearest values more weight.

### 6. Carrying Values Forward and Backward

```r
s <- data.frame(firm = rep(c("A", "B"), each = 5), year = rep(2001:2005, 2),
                staff = c(NA, 12, NA, NA, 15, 30, NA, NA, 28, NA))
s$forward  <- panelmipolate(s, "staff", c("firm", "year"),
                            method = "forward")$data$staff
s$backward <- panelmipolate(s, "staff", c("firm", "year"),
                            method = "backward")$data$staff
s
```

```
   firm year staff forward backward
1     A 2001    NA      NA       12
2     A 2002    12      12       12
3     A 2003    NA      12       15
4     A 2004    NA      12       15
5     A 2005    15      15       15
6     B 2001    30      30       30
7     B 2002    NA      30       28
8     B 2003    NA      30       28
9     B 2004    28      28       28
10    B 2005    NA      28       NA
```

Values are never carried from one firm to the other.

### 7. Constants of a Panel and Failing Variables

`groupwise` fills a panel with its only nonmissing value. With `on_error = "warn"`, a variable that cannot be completed is reported and left as it is:

```r
g <- data.frame(country = rep(c("CZ", "SK"), each = 4),
                year = rep(2020:2023, 2),
                region = c(1, NA, 1, NA, NA, 2, NA, 2),
                eu = c(1, 1, NA, 1, NA, 1, 1, 0))
r <- panelmipolate(g, c("region", "eu"), c("country", "year"),
                   method = "groupwise", on_error = "warn")
r$data
print(r$summary, row.names = FALSE)
```

```
Warning message:
eu: mipolate failed (different nonmissing values of y within groups)
  country year region eu
1      CZ 2020      1  1
2      CZ 2021      1  1
3      CZ 2022      1 NA
4      CZ 2023      1  1
5      SK 2020      2 NA
6      SK 2021      2  1
7      SK 2022      2  1
8      SK 2023      2  0
 variable N missing filled remaining share  rc
   region 8       4      4         0     1   0
       eu 8       2      0         2     0 498
```

With the default `on_error = "stop"`, the same call signals an error of class `"panelmipolate_error"` with the message *eu: different nonmissing values of y within groups* and `e$code` 498:

```r
e <- tryCatch(panelmipolate(g, "eu", c("country", "year"),
                            method = "groupwise"), error = function(e) e)
e$code
# [1] 498
```

### 8. Statistics of the Original and the Completed Series

```r
r <- panelmipolate(d, "calories", c("person", "day"), method = "nearest")
s <- r$stats
s[sapply(s, is.numeric)] <- round(s[sapply(s, is.numeric)], 1)
print(s, row.names = FALSE)
```

```
 variable person   N   mean    sd    min    max N_hat mean_hat sd_hat min_hat max_hat filled
 calories Arnold 271 4097.8 156.6 3943.2 5069.8   365   4099.3  155.6  3943.2  5069.8     94
 calories    Sam 271 3823.3  76.0 3746.4 4407.6   365   3823.5   74.4  3746.4  4407.6     94
 calories   Tess 271 3655.9  20.2 3617.6 3728.8   365   3655.9   19.9  3617.6  3728.8     94
```

`r$stats` is the table that Stata's `export()` option writes; save it with `write.csv(r$stats, "stats.csv", row.names = FALSE)`.

### 9. A Subset of Rows

```r
r <- panelmipolate(d, "calories", c("person", "day"),
                   rows = day <= as.Date("2002-06-30"))
print(r$summary, row.names = FALSE)
r$data[179:184, ]
```

```
 variable   N missing filled remaining     share rc
 calories 543     139    137         2 0.9856115  0
    person        day calories
179   Tess 2002-06-28   3660.8
180   Tess 2002-06-29   3650.2
181   Tess 2002-06-30   3639.6
182   Tess 2002-07-01       NA
183   Tess 2002-07-02   3635.4
184   Tess 2002-07-03   3622.2
```

Only the first half of the year is used and completed; July 1 stays missing. `rows` is evaluated in `data`, like the argument `subset` of `subset()`; a logical vector works as well.

### 10. Repeated Times

```r
dd <- data.frame(t = c(1, 2, 2, 3, 4), y = c(1, 3, 5, NA, 10))
panelmipolate(dd, "y", "t")$data
```

```
  t  y
1 1  1
2 2  3
3 2  5
4 3  7
5 4 10
```

The two rows at time 2 count as one value, their mean 4, so time 3 lies halfway between 4 and 10. Observed values are kept as they are.

### 11. Several Panel Dimensions

```r
d$half <- as.integer(d$day > as.Date("2002-06-30"))
r <- panelmipolate(d, "calories", c("person", "half", "day"),
                   method = "pchip")
r$missing
r$info$N_groups
```

```
  person half calories
1 Arnold    0       46
2 Arnold    1       48
3    Sam    0       47
4    Sam    1       47
5   Tess    0       46
6   Tess    1       48
[1] 6
```

### 12. Vectors and Groups: `mipolate()`

```r
mipolate(c(1, NA, 3, 10, NA, 30), c(1, 2, 3, 1, 2, 3),
         by = c(1, 1, 1, 2, 2, 2))
# [1]  1  2  3 10 20 30
```

`by` is one vector of group identifiers or a list of several vectors.

### 13. The Examples of Stata's `xtmipolateu`

| Stata | rpanelmipolate |
|---|---|
| `xtset person day` and `xtmipolateu calories` | `panelmipolate(d, "calories", c("person", "day"))` (Example 1) |
| `xtmipolateu calories, i(person) t(day) spline epolate gen(c_) flag(f_)` | `panelmipolate(d, "calories", c("person", "day"), method = "spline", epolate = TRUE, generate = "c_", flag = "f_")` (Example 3) |
| `matrix list r(filled)` | `r$filled` |
| `xtmipolateu calories, i(person) t(day) nearest export(delimited using stats.csv, replace)` | `r <- panelmipolate(d, "calories", c("person", "day"), method = "nearest")`, `write.csv(r$stats, "stats.csv", row.names = FALSE)` (Example 8) |
| `xtmipolateu calories, i(person half) t(day) pchip` | `panelmipolate(d, "calories", c("person", "half", "day"), method = "pchip")` (Example 11) |
| `xtmipolateu calories if day <= td(30jun2002), i(person) t(day)` | `rows = day <= as.Date("2002-06-30")` (Example 9) |
| `mipolate calories day, by(person) gen(c) idw2(3)` | `mipolate(d$calories, d$day, by = d$person, method = "idw", power = 3)` |

## User Reference

### Panels: `panelmipolate()`

```r
panelmipolate(data, vars, dimensions, method = "linear", epolate = FALSE,
              power = NULL, ties = NULL, generate = NULL, flag = NULL,
              rows = NULL, on_error = "stop")
```

- `data`: a data frame; it is not changed, a completed copy is returned.
- `vars`: character vector, the numeric variables to complete.
- `dimensions`: character vector, the panel variables followed by the time variable (numeric, `Date`, `POSIXt` or `difftime`; date-times are measured in local clock milliseconds, as Stata's `%tc`). One name: a single series.
- `method`: `"linear"` (default), `"cubic"`, `"spline"`, `"pchip"`, `"idw"`, `"forward"`, `"backward"`, `"nearest"` or `"groupwise"` (case-insensitive).
- `epolate`: logical, extrapolate linear, cubic and spline results linearly (ignored by the other methods, as in Stata).
- `power`: the power of `"idw"` (default 2; Stata's `idw2(#)`); must be nonnegative.
- `ties`: `"after"`, `"before"`, `"min"` or `"max"`; only with `"nearest"`.
- `generate`: a prefix; the completed series are stored in new variables and the original variables are kept.
- `flag`: a prefix; new 0/1 variables mark the filled values (`NA` in the rows that are not used, as in Stata).
- `rows`: the rows to use, a logical vector or an expression evaluated in `data`, e.g. `year >= 2000`; `NA` counts as `FALSE`. The other rows are neither used nor changed.
- `on_error`: `"stop"` (default) signals an error when a variable cannot be completed, `"warn"` warns and continues, `"skip"` continues silently; the summary records the error code in `rc`.

### Results of `panelmipolate()`

A list of class `"panelmipolate"` (printed as a short summary):

- `data`: the completed data frame (variables completed in place, or the new `generate` and `flag` variables added). Integer variables that receive filled values become doubles.
- `summary`: a data frame with, per variable, `N` (rows used), `missing`, `filled`, `remaining`, `share` (filled / missing; `NA` if nothing was missing) and `rc` (Stata's `r(summary)`).
- `missing`, `filled`: data frames with the panel variables and the number of missing and filled values per panel and variable (Stata's `r(missing)` and `r(filled)`).
- `stats`: a data frame with, per variable and panel, `N`, `mean`, `sd`, `min`, `max` of the original series, `N_hat`, `mean_hat`, `sd_hat`, `min_hat`, `max_hat` of the completed series and `filled`.
- `info`: a list with `method` (with `epolate`, e.g. `"spline epolate"`), `epolate`, `power`, `ties`, `vars`, `panelvars`, `timevar`, `N_groups` and `rows` (the number of rows used).

### One Series: `mipolate()`

```r
mipolate(y, x, by = NULL, method = "linear", epolate = FALSE, power = NULL,
         ties = NULL)
```

- `y`: numeric vector, the values (`NA` for missing).
- `x`: numeric vector, the times or positions; rows with a missing `x` are not used and get `NA`.
- `by`: a vector or a list of vectors of group identifiers; every group is completed on its own.
- `method`, `epolate`, `power`, `ties`: as in `panelmipolate()`.

Returns a numeric vector: the value of every row's time (the mean of `y` over rows with the same `x` and group), the interpolated value where it was missing, and `NA` where `x` is missing or nothing could be computed. The help pages are `?panelmipolate` and `?mipolate`.

## Warnings and Troubleshooting

### Warnings

| Message | Meaning |
|---|---|
| *v: mipolate failed (…)* | `on_error = "warn"`: variable `v` could not be completed; it is left as it is, and `rc` in the summary holds the error code. |

### Errors (*panelmipolate_error*)

Errors are conditions of class `"panelmipolate_error"`; `e$code` holds the code of the corresponding Stata error:

| Code | Cause and remedy |
|---|---|
| 198 | an invalid option: an unknown method, `ties` without `method = "nearest"`, an unknown `ties`, a negative `power`, an unknown `on_error`, a variable listed among the `dimensions`, a `rows` vector of the wrong length, `y` and `x` of different lengths. |
| 111 | a variable or dimension is not in the data. |
| 109 | a variable or the time dimension is not numeric (`Date` and `POSIXct` are accepted as time). |
| 110 | `generate` or `flag` would create a variable that exists already; choose another prefix. |
| 498 | `"groupwise"` found different nonmissing values within a panel. |
| 2000 | no row has a nonmissing time (within `rows`). |

### Values that Remain Missing

Values remain missing where a method has nothing to work with: at the ends of a series with `linear`, `cubic` or `spline` without `epolate`; before the first observed time with `forward` and after the last with `backward`; in panels without observed values; in panels with fewer than three observed times with `pchip`; within two observed times of the ends with `cubic`; and with `spline` in panels where only one time is missing (as in `mipolate`). The summary reports them as `remaining`.

## Correspondence with Python, Julia and Stata

| | R | Python | Julia | Stata |
|---|---|---|---|---|
| Package | rpanelmipolate | pypanelmipolate | PanelMipolate.jl | xtmipolateu (+ mipolate) |
| Main function | `panelmipolate()` | `panelmipolate()` | `panelmipolate()` | `xtmipolateu` |
| One series | `mipolate()` | `mipolate()` | `mipolate()` | `mipolate` |
| Panels and time | `dimensions` | `dimensions` | `dimensions` | `i()`, `t()` or `xtset` |
| New variables, flags | `generate`, `flag` | `generate`, `flag` | `generate`, `flag` | `generate()`, `flag()` |
| Subset | `rows` | `rows` | `rows` | `if`, `in` |
| Errors | `on_error` | `on_error` | `on_error` | `onerror()` |
| Counts | `summary`, `missing`, `filled` | `summary`, `missing`, `filled` | `summary`, `missing`, `filled` | `r(summary)`, `r(missing)`, `r(filled)` |
| Statistics | `stats` | `stats` | `stats` | `export()`, `put()` |

The tests compare values, fill indicators, counts, panel order, and descriptive statistics with Stata/MP 19. For numeric results, the cross-language comparison uses an absolute tolerance of `1e-9 × (1 + |Stata value|)`. A nearest-neighbor decision must agree exactly.

- `panelmipolate()` returns a copy. Stata changes the data in memory unless `generate()` is specified. The ports return tables rather than creating Stata report documents.
- At repeated times, `mipolate()` returns the mean of the observed values at that time. `panelmipolate()` uses the same mean for interpolation but keeps each observed value.
- A panel with no observations stays empty under `nearest` in the reference tests. The Stata wrapper `xtmipolateu` handles complete and single-gap `pchip` panels and single-time `idw` panels. Calling the underlying `mipolate` 1.2.0 directly can fail on these inputs.
- With `cubic epolate`, the ports can compute results where Stata's `mipolate` 1.2.0 returns `r(110)`. Inspect the return code before comparing estimates.
- On one-second grids far from the clock origin, spline extrapolation can lose significant digits. Five tested endpoints differed from Stata by up to about `1.53e-5`. Use offsets from a nearby origin, for example `d$seconds <- as.numeric(difftime(d$t, min(d$t, na.rm = TRUE), units = "secs"))` for UTC readings, then use `seconds` as the time variable. This preserves spacing and reduces cancellation.

## Limitations

- The methods interpolate within series; they do not model the data. Long gaps filled by `spline` or `pchip`, and especially extrapolated values, should be checked.
- Report documents (Stata's `put()`) and graphs are not produced; the statistics are returned as a data frame.
- `data.table`, `tibble` and other data frames are returned as plain data frames.

## What's New in 2.0.2

- Date-times now follow the local clock across daylight-saving changes, as in Stata's `clock()`. Previously, the distances were measured in elapsed time. Set the time zone to UTC to obtain the previous results.
- Date-times (`POSIXct`) are measured in whole milliseconds since January 1, 1960, as Stata's `%tc`, so that equal distances stay equal; before, they were fractional days, and a tie of `method = "nearest"` (e.g. hourly 10, `NA`, 30) could take one neighbor instead of the mean of both.

## What's New in 2.0.1

- Text IDs read in the native encoding (e.g. `Čáslav` from `read.csv()`) no longer stop `panelmipolate()` with "Character encoding must be UTF-8, Latin-1 or bytes".

## What's New in 2.0.0

The first release:

- `mipolate()`: Cox's `mipolate` 1.2.0 with all its methods and options in R.
- `panelmipolate()`: Stata's `xtmipolateu` 2.0.0 — completion by panel, new variables, flags, rows, error handling, counts per variable and panel, statistics of the original and completed series.

See [NEWS.md](https://github.com/econcz/rpanelmipolate/blob/main/NEWS.md).

## Citing

Bolotov, I. (2026). *rpanelmipolate: Interpolate and Extrapolate Missing Values in Time Series and Multidimensional Panels*. R package version 2.0.2. <https://github.com/econcz/rpanelmipolate>

```bibtex
@software{rpanelmipolate,
  author  = {Bolotov, Ilya},
  title   = {rpanelmipolate: Interpolate and Extrapolate Missing Values in Time Series and Multidimensional Panels},
  version = {2.0.2},
  year    = {2026},
  url     = {https://github.com/econcz/rpanelmipolate}
}
```

Please also cite `mipolate`: Cox, N. J. (2015). MIPOLATE: Stata module to interpolate values. Statistical Software Components, Boston College Department of Economics.

## Acknowledgments

The port of Stata's `xtmipolateu` and `mipolate` — code, tests and documentation — was prepared with the assistance of Claude (Anthropic), an AI assistant. OpenAI's ChatGPT assisted with regression testing and documentation for version 2.0.2.

## Bibliography

- Cox, N. J. (2015). MIPOLATE: Stata module to interpolate values. Statistical Software Components, Boston College Department of Economics.
- Fritsch, F. N., & Butland, J. (1984). A method for constructing local monotone piecewise cubic interpolants. *SIAM Journal on Scientific and Statistical Computing*, 5(2), 300–304.
- Fritsch, F. N., & Carlson, R. E. (1980). Monotone piecewise cubic interpolation. *SIAM Journal on Numerical Analysis*, 17(2), 238–246.
- Moler, C. (2004). *Numerical Computing with MATLAB*. SIAM.
- Shepard, D. (1968). A two-dimensional interpolation function for irregularly-spaced data. *Proceedings of the 1968 ACM National Conference*, 517–524.

## License

MIT © Ilya Bolotov. See [LICENSE](https://github.com/econcz/rpanelmipolate/blob/main/LICENSE).
