# plot.ana_timing

S3 method for class 'ana_timing'. Plots the monitoring curve as a
function of calendar time s: the ratio of the target value to the
current value for tools 1 and 2 (V0/V(s)), or the ratio of the current
to the target number of events for tool 3 (Y(s)/Y0). The curve is drawn
only up to a monitoring cap on calendar time determined from the
enrollment status (see Details).

## Usage

``` r
# S3 method for class 'ana_timing'
plot(x, xlab=NULL, ylab=NULL, main=NULL,
xlim=NULL, ylim=NULL, col="black", lwd=2,
show_ref=TRUE, ref_col="gray40", ref_lty=2, ref_lwd=1,
show_planned_tot_time=TRUE, tot_col="gray40", tot_lty=4, tot_lwd=1, ...)
```

## Arguments

- x:

  Object of class 'ana_timing' to be plotted.

- xlab:

  Label for the x-axis. If `NULL`, `"Calendar time (days)"` is used.
  Default is `NULL`.

- ylab:

  Label for the y-axis. If `NULL`, a tool-specific default is used
  (`"Ratio V0 / V(s)"` for tools 1 and 2, `"Ratio Y(s) / Y0"` for tool
  3). Default is `NULL`.

- main:

  Main title. Default is `NULL` (no title is drawn). The monitoring tool
  label is available as `x$monitoring_tool_label` if a title is wanted.

- xlim:

  Range of the x-axis. Default is `NULL`.

- ylim:

  Range of the y-axis. If `NULL`, `c(0, 1.2)` is used. Default is
  `NULL`.

- col:

  Color of the monitoring curve. Default is `"black"`.

- lwd:

  Line width of the monitoring curve. Default is `2`.

- show_ref:

  Logical; if `TRUE`, a horizontal reference line is drawn at the target
  value of 1. Default is `TRUE`.

- ref_col:

  Color of the horizontal reference line. Default is `"gray40"`.

- ref_lty:

  Line type of the horizontal reference line. Default is `2` (dashed).

- ref_lwd:

  Line width of the horizontal reference line. Default is `1`.

- show_planned_tot_time:

  Logical; if `TRUE`, a vertical reference line marking the originally
  planned analysis timing (the design-stage total study time,
  `x$planned_tot_time`) is drawn. Default is `TRUE`.

- tot_col:

  Color of the vertical originally-planned-analysis-timing line. Default
  is `"gray40"`.

- tot_lty:

  Line type of the vertical originally-planned-analysis-timing line.
  Default is `4` (dot-dash).

- tot_lwd:

  Line width of the vertical originally-planned-analysis-timing line.
  Default is `1`.

- ...:

  Further graphical arguments passed to
  [`plot`](https://rdrr.io/r/graphics/plot.default.html).

## Value

returns a plot of the monitoring curve for class 'ana_timing'

## Details

The monitoring curve is drawn only up to a cap on calendar time,
determined from the enrollment status inferred from the present data.
Enrollment is considered complete once the number of subjects in the
present data has reached the planned sample size
(`x$enrollment_complete`). If enrollment is complete, the cap is the
calendar time of the last enrollment (`x$last_enrollment_time`) plus the
truncation time tau. If enrollment is still ongoing, the cap is the
planned accrual period plus tau, or the latest calendar time on the
monitoring curve if that is later.

The analysis timing is the first calendar time at which the monitoring
ratio reaches 1; if the ratio has not reached 1 by the cap, the analysis
is triggered at the cap.
