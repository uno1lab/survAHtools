# Identifying the Timing of the Analysis

Evaluates whether enough information has accumulated to trigger the
final analysis of an average hazard (AH)-based randomized clinical
trial. Using the original (design-stage) parameters together with the
current blinded trial data, it computes a monitoring curve as a function
of calendar time s (from s = (tau + 1) up to the present) for one of
three timing tools, and compares the current value against its target.

## Usage

``` r
ana_timing(present_data=NULL,
planned_acc_rate=NULL, planned_acc_period=NULL, planned_acc_number=NULL,
planned_tot_time=NULL, tau=NULL,
shape0=1, scale0=NULL,
shape1=1, scale1=NULL,
shapeC=1, scaleC=NULL,
p1=0.5,
one_sided_alpha=0.025,
monitoring_tool=1)
```

## Arguments

- present_data:

  A data frame with one record per subject containing the variables
  `enrollment_time`, `study_time`, and `censoring_indicator` (see
  [`example_present_data`](https://www.uno1lab.com/survAHtools/reference/example_present_data.md)).
  `enrollment_time` is the subject's enrollment time (day), with the
  study activation time set to 0; `study_time` is the time from
  enrollment to either the event occurrence or censoring, including
  administrative censoring (day); `censoring_indicator` is 0 if the
  event was observed and 1 if the observation was censored. Provide
  `enrollment_time` and `study_time` in **days**, since the monitoring
  curve advances in unit (one-day) steps. Default is `NULL`.

- planned_acc_rate:

  Accrual rate (the number of subjects enrolled per day) assumed at the
  design stage. Specify **exactly two** of the three planned accrual
  parameters `planned_acc_rate`, `planned_acc_period`, and
  `planned_acc_number`; the remaining one is derived automatically. The
  three valid combinations are: `planned_acc_rate` +
  `planned_acc_period` (derives `planned_acc_number`);
  `planned_acc_period` + `planned_acc_number` (derives
  `planned_acc_rate`); or `planned_acc_rate` + `planned_acc_number`
  (derives `planned_acc_period`). Default is `NULL`.

- planned_acc_period:

  Accrual period (in days) assumed at the design stage. One of the three
  planned accrual parameters; specify exactly two of `planned_acc_rate`,
  `planned_acc_period`, and `planned_acc_number` (see
  `planned_acc_rate`). Default is `NULL`.

- planned_acc_number:

  Total accrual number (sample size) assumed at the design stage. One of
  the three planned accrual parameters; specify exactly two of
  `planned_acc_rate`, `planned_acc_period`, and `planned_acc_number`
  (see `planned_acc_rate`). Default is `NULL`.

- planned_tot_time:

  Total study time (in days) assumed at the design stage. Default is
  `NULL`.

- tau:

  The truncation time (in days) used to calculate the average hazard, as
  specified at the design stage. Default is `NULL`.

- shape0:

  Shape parameter of the Weibull event-time distribution in the control
  group (Group 0), assumed at the design stage. `shape0 = 1` corresponds
  to an exponential distribution. Default is `1`.

- scale0:

  Scale parameter of the Weibull event-time distribution in the control
  group, assumed at the design stage. For an exponential distribution
  with rate lambda0, set `scale0 = 1/lambda0`. Default is `NULL`.

- shape1:

  Shape parameter of the Weibull event-time distribution in the
  treatment group (Group 1), assumed at the design stage. `shape1 = 1`
  corresponds to an exponential distribution. Default is `1`.

- scale1:

  Scale parameter of the Weibull event-time distribution in the
  treatment group, assumed at the design stage. For an exponential
  distribution with rate lambda1, set `scale1 = 1/lambda1`. Default is
  `NULL`.

- shapeC:

  Shape parameter of the Weibull distribution for random censoring,
  assumed at the design stage. `shapeC = 1` corresponds to exponential
  censoring. Default is `1`.

- scaleC:

  Scale parameter of the Weibull random censoring distribution, assumed
  at the design stage. For an exponential dropout with rate lambdaD, set
  `scaleC = 1/lambdaD`. Set `scaleC = NULL` (the default) to assume no
  random censoring (only administrative censoring is applied). Default
  is `NULL`.

- p1:

  Allocation rate (the proportion of subjects assigned to the treatment
  group (Group 1)), assumed at the design stage. Must be between 0 and
  1; `p1 = 0.5` gives balanced allocation. Default is `0.5`.

- one_sided_alpha:

  One-sided type I error rate, assumed at the design stage. Default is
  `0.025`.

- monitoring_tool:

  Integer selecting the timing tool: `1` for the variance monitoring
  approach xi1, `2` for the variance monitoring approach xi2, or `3` for
  the conventional event-count monitoring approach xi3. See Details for
  a description of each tool. Default is `1`.

## Value

an object of class `ana_timing`, a list containing:

- result:

  A matrix summarizing the target and current values and their ratio.
  For tools 1 and 2: the target variance V0, the current variance V(s),
  and the ratio V0/V(s). For tool 3: the target number of events Y0, the
  current number of events Y(s), and the ratio Y(s)/Y0.

- monitoring_tool, monitoring_tool_label:

  The selected timing tool and its descriptive label.

- planned_tot_time:

  The design-stage total study time (the originally planned analysis
  timing).

- planned_acc_period, tau:

  The planned accrual period and the truncation time, used by the `plot`
  method to determine the monitoring cap.

- actual_acc_period:

  The actual accrual period observed in the present data, i.e., the
  difference between the last and first enrollment times.

- enrollment_complete:

  Logical; `TRUE` if the number of subjects in the present data has
  reached the planned sample size, and `FALSE` otherwise.

- last_enrollment_time:

  The calendar time of the last enrollment in the present data.

- study_time:

  Vector of calendar times s at which the monitoring curve is evaluated,
  starting at s = tau + 1 (the average hazard over the window from 0 to
  tau cannot be evaluated until at least one subject has been followed
  through tau).

- vQ_target, vU_target, Y_target:

  Target variance (AH ratio), target variance (AH difference), and
  target number of events.

- vQ_present, vU_present, Y_present:

  The corresponding current values evaluated over `study_time`. For
  monitoring tools 1 and 2, values are reported only when the maximum
  observed follow-up exceeds tau; otherwise, `NA` is returned. For
  monitoring tool 2, `NA` is also returned when no event has been
  observed by tau.

## Details

`monitoring_tool` selects one of the three timing tools proposed in
Horiguchi et al. (2026). Each corresponds to a subsection of Section 3
("Practical Tools to Determine the Timing of Analysis for the AH
Comparison"):

- `monitoring_tool = 1`: Variance Monitoring Using Design-Stage Survival
  Specifications (Tool xi1; Section 3.1), which anchors the monitored
  information to the design-stage survival specifications.

- `monitoring_tool = 2`: Variance Monitoring Using Pooled Kaplan-Meier
  Estimates Under Blinding (Tool xi2; Section 3.2), which uses the
  pooled Kaplan-Meier estimator from the interim blinded data to adapt
  to the realized survival experience while preserving blinding.

- `monitoring_tool = 3`: Conventional Number of Events Monitoring
  Approach (Tool xi3; Section 3.3), which monitors the observed number
  of events.

For tools 1 and 2 the criterion is the ratio of the target variance V0
to the current variance V(s); for tool 3 it is the ratio of the observed
to the target number of events. A ratio reaching 1 indicates that the
data are ready for the final analysis. The analysis timing is the first
calendar time at which this ratio reaches 1, or a monitoring cap if it
has not reached 1 by then. Enrollment is considered complete once the
number of subjects in the present data has reached the planned sample
size. While enrollment is ongoing, the monitoring cap is the larger of
the planned accrual period plus tau and the latest calendar time on the
monitoring curve. Once enrollment is complete, the cap is the calendar
time of the last enrollment plus tau. A `plot` method is available to
display the monitoring curve. The design-stage parameters `tau`,
`shape0`, `scale0`, `shape1`, `scale1`, `shapeC`, `scaleC`, `p1`, and
`one_sided_alpha` have the same meaning as in
[`n2power`](https://www.uno1lab.com/survAHtools/reference/n2power.md),
although here the time-scaled quantities are expressed in days (see
below), whereas
[`n2power`](https://www.uno1lab.com/survAHtools/reference/n2power.md) is
unit-agnostic. See Horiguchi et al. (2026) for details of each tool.

**Time unit:** time-related inputs are assumed to be in **days**
(`enrollment_time`, `study_time`, `tau`, `planned_tot_time`,
`planned_acc_period`, and the Weibull scale parameters `scale0`,
`scale1`, and `scaleC`; with `planned_acc_rate` as subjects per day),
since the monitoring curve advances in unit (one-day) steps.

## References

Horiguchi M, Tian L, Hattori S, Uno H. (2026) Statistics in Medicine,
45:e70624. [doi:10.1002/sim.70624](https://doi.org/10.1002/sim.70624)

## Author

Hajime Uno, Miki Horiguchi

## Examples

``` r
# \donttest{
#======================================================
# Example present data and design-stage parameters
# (in this example, all time-related quantities such as
#  study_time, planned_tot_time, planned_acc_period, and
#  tau are expressed in days)
#======================================================
#--- Present data (blinded interim data)
present_data = example_present_data
head(present_data)
#>   enrollment_time study_time censoring_indicator
#> 1        1.238952  109.40035                   0
#> 2        3.121128  316.87887                   1
#> 3        3.710730  280.59549                   0
#> 4        4.880962   70.62258                   0
#> 5        5.262221  300.79004                   0
#> 6        5.743947  314.25605                   1
dim(present_data)
#> [1] 300   3

#--- Design-stage parameters
planned_acc_rate   = 1
planned_acc_period = 300
planned_acc_number = NULL
planned_tot_time   = 400
tau    = 200
shape0 = 1
scale0 = 240
shape1 = 1
scale1 = 400
shapeC = 1
scaleC = 1898.244
p1     = 0.5
one_sided_alpha = 0.025

#====================================================================
# Identifying analysis timing based on monitoring tool 1 (xi1).
#====================================================================
aa = ana_timing(present_data,
planned_acc_rate, planned_acc_period, planned_acc_number,
planned_tot_time, tau,
shape0, scale0, shape1, scale1, shapeC, scaleC,
p1=p1, one_sided_alpha=one_sided_alpha, monitoring_tool=1)
print(aa)
#> Monitoring tool 1: Variance Monitoring Using Design-Stage Survival
#> Specifications
#> 
#> 
#>                          Est.
#> Target variance [V0]    0.033
#> Current variance [V(s)] 0.035
#> Ratio [V0/V(s)]         0.944
plot(aa)


#====================================================================
# Identifying analysis timing based on monitoring tool 2 (xi2).
#====================================================================
bb = ana_timing(present_data,
planned_acc_rate, planned_acc_period, planned_acc_number,
planned_tot_time, tau,
shape0, scale0, shape1, scale1, shapeC, scaleC,
p1=p1, one_sided_alpha=one_sided_alpha, monitoring_tool=2)
print(bb)
#> Monitoring tool 2: Variance Monitoring Using Pooled Kaplan-Meier
#> Estimates Under Blinding
#> 
#> 
#>                          Est.
#> Target variance [V0]    0.032
#> Current variance [V(s)] 0.035
#> Ratio [V0/V(s)]         0.908
plot(bb)


#====================================================================
# Identifying analysis timing based on monitoring tool 3 (xi3).
#====================================================================
cc = ana_timing(present_data,
planned_acc_rate, planned_acc_period, planned_acc_number,
planned_tot_time, tau,
shape0, scale0, shape1, scale1, shapeC, scaleC,
p1=p1, one_sided_alpha=one_sided_alpha, monitoring_tool=3)
print(cc)
#> Monitoring tool 3: Conventional Number of Events Monitoring Approach
#> 
#> 
#>                                    Est.
#> Target number of events [Y0]    128.763
#> Current number of events [Y(s)] 123.000
#> Ratio [Y(s)/Y0]                   0.955
plot(cc)

# }
```
