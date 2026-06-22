# Power Calculation for an Average Hazard-Based Test

Calculates the statistical power of an average hazard (AH)-based test
for a two-arm randomized clinical trial, given the accrual and follow-up
configuration and the assumed Weibull event-time and censoring
distributions. Three input modes are supported by specifying exactly two
of `acc_rate`, `acc_period`, and `acc_number`: (i) accrual rate and
accrual period, (ii) accrual rate and sample size, or (iii) accrual
period and sample size. The remaining accrual quantity and the resulting
power are returned.

## Usage

``` r
n2power(acc_rate=NULL, acc_period=NULL, acc_number=NULL,
tot_time=NULL, tau=NULL, shape0=1, scale0=NULL, shape1=1, scale1=NULL,
shapeC=1, scaleC=NULL, p1=0.5, one_sided_alpha=0.025)
```

## Arguments

- acc_rate:

  Accrual rate (the number of subjects enrolled per unit of time).
  Specify **exactly two** of the three accrual parameters `acc_rate`,
  `acc_period`, and `acc_number`; the remaining one is derived
  automatically. The three valid combinations are: `acc_rate` +
  `acc_period` (derives `acc_number`); `acc_period` + `acc_number`
  (derives `acc_rate`); or `acc_rate` + `acc_number` (derives
  `acc_period`). Default is `NULL`.

- acc_period:

  Accrual period (the length of time over which subjects are enrolled),
  in the same time unit as `tot_time` and `tau`. One of the three
  accrual parameters; specify exactly two of `acc_rate`, `acc_period`,
  and `acc_number` (see `acc_rate`). Default is `NULL`.

- acc_number:

  Total accrual number (total sample size). One of the three accrual
  parameters; specify exactly two of `acc_rate`, `acc_period`, and
  `acc_number` (see `acc_rate`). Default is `NULL`.

- tot_time:

  Total study time, measured from study activation to the final
  analysis. Must be longer than `tau`. Default is `NULL`.

- tau:

  The truncation time used to calculate the average hazard. Must be
  shorter than `tot_time`. Default is `NULL`.

- shape0:

  Shape parameter of the Weibull event-time distribution in the control
  group (Group 0). `shape0 = 1` corresponds to an exponential
  distribution. Default is `1`.

- scale0:

  Scale parameter of the Weibull event-time distribution in the control
  group. For an exponential distribution with rate lambda0, set
  `scale0 = 1/lambda0`. Default is `NULL`.

- shape1:

  Shape parameter of the Weibull event-time distribution in the
  treatment group (Group 1). `shape1 = 1` corresponds to an exponential
  distribution. Default is `1`.

- scale1:

  Scale parameter of the Weibull event-time distribution in the
  treatment group. For an exponential distribution with rate lambda1,
  set `scale1 = 1/lambda1`. Default is `NULL`.

- shapeC:

  Shape parameter of the Weibull distribution for random censoring.
  `shapeC = 1` corresponds to exponential (constant-rate) censoring.
  Administrative censoring should not be included here. Default is `1`.

- scaleC:

  Scale parameter of the Weibull random censoring distribution. For an
  exponential dropout with rate lambdaD, set `scaleC = 1/lambdaD`. Set
  `scaleC = NULL` (the default) to assume no random censoring (only
  administrative censoring is applied). Default is `NULL`.

- p1:

  Allocation rate (the proportion of subjects assigned to the treatment
  group (Group 1)). Must be between 0 and 1; `p1 = 0.5` gives balanced
  allocation. Default is `0.5`.

- one_sided_alpha:

  One-sided type I error rate. Default is `0.025`.

## Value

an object of class `n2power`, a list containing:

- result1:

  A matrix reporting the sample size and the expected number of events,
  by total and by arm (Total, arm0, arm1).

- result2:

  A matrix reporting the power for the AH ratio and the AH difference.

- power_ratio, power_diff:

  Power for the AH ratio and the AH difference, respectively.

- acc_rate, acc_period, acc_number, tot_time, tau:

  The resulting or input accrual and time parameters; the derived
  accrual quantity is `acc_number` (mode 3), `acc_period` (mode 4), or
  `acc_rate` (mode 5).

## Details

The treatment effect is summarized by the difference or ratio of the two
groups' average hazards (AHs) over the time window from 0 to tau. The
function evaluates the AH in each arm under the specified Weibull
event-time distributions, accounts for the assumed random censoring and
accrual pattern, and computes the expected number of events and the
power for detecting a between-arm difference in AH on both the ratio and
the difference scales. The time units must be consistent across
`acc_period`, `tot_time`, and `tau`, and `tau` must be shorter than
`tot_time`.

`n2power()` implements the three input modes in which the power is
computed by specifying exactly two of the three accrual parameters:

- Mode 3: specifying accrual rate and accrual period to calculate the
  power.

- Mode 4: specifying accrual rate and sample size to calculate the
  power.

- Mode 5: specifying accrual period and sample size to calculate the
  power.

The two complementary modes, in which the power is specified to obtain
the accrual configuration and sample size, are handled by
[`power2n`](https://www.uno1lab.com/survAHtools/reference/power2n.md).

## References

Horiguchi M, Tian L, Hattori S, Uno H. Design and Analysis of Randomized
Clinical Trials With Average Hazard: Practical Guidance and Tools for
Implementation. Statistics in Medicine. 2026;45:e70624.
[doi:10.1002/sim.70624](https://doi.org/10.1002/sim.70624)

## See also

[`power2n`](https://www.uno1lab.com/survAHtools/reference/power2n.md)

## Author

Hajime Uno, Miki Horiguchi

## Examples

``` r
# \donttest{
# In this example, all time-related quantities (tot_time, tau, acc_period)
# are expressed in years.
tot_time        = 4
tau             = 3
shape0          = 1
scale0          = 1/0.34657
shape1          = 1
scale1          = 1/0.24260
shapeC          = 1
scaleC          = 1/0.03046
p1              = 0.5
one_sided_alpha = 0.025

#====================================================================
# Mode 3: specifying accrual rate and accrual period to calculate
# the power.
#====================================================================
acc_rate   = 200
acc_period = 3
acc_number = NULL

aa = n2power(acc_rate=acc_rate, acc_period=acc_period, acc_number=acc_number,
tot_time=tot_time, tau=tau,
shape0=shape0, scale0=scale0, shape1=shape1, scale1=scale1,
shapeC=shapeC, scaleC=scaleC, p1=p1, one_sided_alpha=one_sided_alpha)
print(aa)
#> Tau: 3 
#> 
#> 
#>                             Total    arm0    arm1
#> Sample size               600.000 300.000 300.000
#> Expected number of events 280.425 157.383 123.042
#> 
#> 
#>                  Power
#> Ratio of AH      0.803
#> Difference in AH 0.800

#====================================================================
# Mode 4: specifying accrual rate and sample size to calculate the
# power.
#====================================================================
acc_rate   = 200
acc_period = NULL
acc_number = 600

bb = n2power(acc_rate=acc_rate, acc_period=acc_period, acc_number=acc_number,
tot_time=tot_time, tau=tau,
shape0=shape0, scale0=scale0, shape1=shape1, scale1=scale1,
shapeC=shapeC, scaleC=scaleC, p1=p1, one_sided_alpha=one_sided_alpha)
print(bb)
#> Tau: 3 
#> 
#> 
#>                             Total    arm0    arm1
#> Sample size               600.000 300.000 300.000
#> Expected number of events 280.425 157.383 123.042
#> 
#> 
#>                  Power
#> Ratio of AH      0.803
#> Difference in AH 0.800

#====================================================================
# Mode 5: specifying accrual period and sample size to calculate the
# power.
#====================================================================
acc_rate   = NULL
acc_period = 3
acc_number = 600

cc = n2power(acc_rate=acc_rate, acc_period=acc_period, acc_number=acc_number,
tot_time=tot_time, tau=tau,
shape0=shape0, scale0=scale0, shape1=shape1, scale1=scale1,
shapeC=shapeC, scaleC=scaleC, p1=p1, one_sided_alpha=one_sided_alpha)
print(cc)
#> Tau: 3 
#> 
#> 
#>                             Total    arm0    arm1
#> Sample size               600.000 300.000 300.000
#> Expected number of events 280.425 157.383 123.042
#> 
#> 
#>                  Power
#> Ratio of AH      0.803
#> Difference in AH 0.800
# }
```
