# Example Present Data for Monitoring the Timing of the Analysis

A simulated blinded interim dataset used to illustrate
[`ana_timing`](https://www.uno1lab.com/survAHtools/reference/ana_timing.md).

## Usage

``` r
data(example_present_data)
```

## Format

A data frame with 300 rows and 3 columns:

- enrollment_time:

  each subject's enrollment time, measured from study activation
  (time 0) (the time unit is day)

- study_time:

  the time from enrollment to either the event occurrence or censoring,
  including administrative censoring (the time unit is day)

- censoring_indicator:

  the censoring indicator (0=event observed, 1=censored)

## Source

Simulated data following the illustrative setting in Horiguchi M, Tian
L, Hattori S, Uno H. Design and Analysis of Randomized Clinical Trials
With Average Hazard: Practical Guidance and Tools for Implementation.
Statistics in Medicine. 2026;45:e70624.
[doi:10.1002/sim.70624](https://doi.org/10.1002/sim.70624)

## Details

This is a simulated dataset representing a blinded interim snapshot of a
hypothetical, ongoing randomized clinical trial. It consists of 300
subjects; the treatment assignment is masked, so no treatment-arm
variable is included. The data are used to demonstrate how
[`ana_timing`](https://www.uno1lab.com/survAHtools/reference/ana_timing.md)
assesses whether enough information has accumulated to trigger the final
analysis. All times are recorded in days.
