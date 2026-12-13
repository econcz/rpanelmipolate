# rpanelmipolate 2.0.3

## Fixed
* `panelmipolate()`: date-times now use clock readings in the variable's
  time zone, as in Stata's `clock()`. Across a daylight-saving change,
  this can change the filled values. To use elapsed time as before, set
  the time zone of the `POSIXct` variable to UTC first.

# rpanelmipolate 2.0.2

## Fixed
* `panelmipolate()`: date-times (`POSIXct`) are measured in whole
  milliseconds since 1 January 1960, as Stata's `%tc`, so that equal distances
  stay equal; before, they were fractional days, and a tie of
  `method = "nearest"` (e.g. hourly 10, `NA`, 30) could take one neighbor
  instead of the mean of both.

# rpanelmipolate 2.0.1

## Fixed
* `panelmipolate()`: text IDs read in the native encoding (e.g. from
  `read.csv()` with non-ASCII names such as `Čáslav`) no longer stop with
  "Character encoding must be UTF-8, Latin-1 or bytes"; they are sorted in
  UTF-8 byte order, as by Stata.

# rpanelmipolate 2.0.0

The first release: the R version of Stata's `xtmipolateu` 2.0.0 and of
Nicholas J. Cox's `mipolate` 1.2.0, which is its core. The preparation of
version 2.0.0 — code, tests and documentation — was assisted by Claude
(Anthropic), an AI assistant.

## Added
* `panelmipolate()`: interpolates (and optionally extrapolates) the missing
  values of several variables along the time dimension within every panel,
  never changes observed values, and returns the completed data with a
  summary, the number of missing and filled values per panel, and the
  statistics of the original and the completed series per panel.
* `mipolate()`: the methods of Stata's `mipolate` — linear, cubic, natural
  cubic spline, pchip, inverse distance weighting, forward, backward, nearest
  (with `ties`), groupwise — and linear extrapolation (`epolate`) for linear,
  cubic and spline results.
* Arguments `generate` and `flag` (prefixes for completed copies and 0/1
  markers of filled values), `rows` (a subset of the observations) and
  `on_error` (`"stop"`, `"warn"`, `"skip"`).
* Dates and date-times as the time dimension.
* Tests against reference results of Stata 19 (`mipolate` and
  `xtmipolateu`).

## Differences from Stata's mipolate
* An empty panel stays empty with `nearest` (Stata fills it from another
  panel).
* `pchip` also works on panels with none or exactly one missing value (Stata
  stops with r(3200) or r(3201)).
* `cubic` with `epolate` works (Stata stops with r(110)).
