# Sample Size Calculation for a Target Power of an Average Hazard-Based Test

Determines the accrual configuration and sample size required to achieve
a target power for an average hazard (AH)-based test in a two-arm
randomized clinical trial. Given the target `power` and exactly one of
the accrual rate or the accrual period, the function searches for or
calculates the other accrual quantity that attains the target power, and
then returns the resulting design. Two input modes are supported: (i)
specify `power` and `acc_rate` to obtain the accrual period and sample
size; or (ii) specify `power` and `acc_period` to obtain the accrual
rate and sample size.

## Usage

``` r
power2n(power=NULL, acc_rate=NULL, acc_period=NULL,
tot_time=NULL, tau=NULL, shape0=1, scale0=NULL, shape1=1, scale1=NULL,
shapeC=1, scaleC=NULL, p1=0.5, one_sided_alpha=0.025, measure="ratio")
```

## Arguments

- power:

  Target power, a value between 0 and 1. Default is `NULL`.

- acc_rate:

  Accrual rate (the number of subjects enrolled per unit of time).
  Specify `power` together with **exactly one** of `acc_rate` and
  `acc_period`; the other is derived. Supplying `acc_rate` derives
  `acc_period` (and the sample size). Default is `NULL`.

- acc_period:

  Accrual period (the length of time over which subjects are enrolled),
  in the same time unit as `tot_time` and `tau`. Supplying `acc_period`
  derives `acc_rate` (and the sample size). Default is `NULL`.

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

- measure:

  The summary measure on which the target power is defined: `"ratio"`
  (the AH ratio) or `"difference"` (the AH difference). Default is
  `"ratio"`.

## Value

an object of class `n2power` (see
[`n2power`](https://www.uno1lab.com/survAHtools/reference/n2power.md)),
evaluated at the solved accrual configuration, a list containing:

- result1:

  A matrix reporting the sample size and the expected number of events,
  by total and by arm (Total, arm0, arm1).

- result2:

  A matrix reporting the power for the AH ratio and the AH difference.

- power_ratio, power_diff:

  Power for the AH ratio and the AH difference, respectively.

- acc_rate, acc_period, acc_number, tot_time, tau:

  The resulting or input accrual and time parameters; the solved accrual
  quantity is `acc_period` (mode 1) or `acc_rate` (mode 2).

## Details

The achieved power is taken on the AH ratio scale (`measure = "ratio"`)
or the AH difference scale (`measure = "difference"`). The two modes are
solved differently:

- Mode 1 (specify `acc_rate`) has no closed form, because the
  per-subject information depends on the accrual period itself (through
  administrative censoring). It is therefore solved by a numerical
  search ([`optimize`](https://rdrr.io/r/stats/optimize.html)); this can
  take a few minutes.

- Mode 2 (specify `acc_period`) is solved in closed form and is fast:
  the required sample size is obtained directly by inverting
  [`n2power`](https://www.uno1lab.com/survAHtools/reference/n2power.md)'s
  power formula and the accrual rate follows.

The design-stage parameters `tot_time`, `tau`, `shape0`, `scale0`,
`shape1`, `scale1`, `shapeC`, `scaleC`, `p1`, and `one_sided_alpha` have
the same meaning as in
[`n2power`](https://www.uno1lab.com/survAHtools/reference/n2power.md).

## References

Horiguchi M, Tian L, Hattori S, Uno H. Design and Analysis of Randomized
Clinical Trials With Average Hazard: Practical Guidance and Tools for
Implementation. Statistics in Medicine. 2026;45:e70624.
[doi:10.1002/sim.70624](https://doi.org/10.1002/sim.70624)

## See also

[`n2power`](https://www.uno1lab.com/survAHtools/reference/n2power.md)

## Author

Hajime Uno, Miki Horiguchi

## Examples

``` r
# \donttest{
# In this example, all time-related quantities (tot_time, tau, acc_period)
# are expressed in years.
power           = 0.8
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
measure         = "ratio"

#====================================================================
# Mode 1: specifying target power and accrual rate to obtain the
# accrual period and sample size. This mode runs a numerical search
# and can take a few minutes.
#====================================================================
acc_rate   = 200
acc_period = NULL

aa = power2n(power=power, acc_rate=acc_rate, acc_period=acc_period,
tot_time=tot_time, tau=tau,
shape0=shape0, scale0=scale0, shape1=shape1, scale1=scale1,
shapeC=shapeC, scaleC=scaleC, p1=p1, one_sided_alpha=one_sided_alpha,
measure=measure)
print(aa)
#> Tau: 3 
#> 
#> 
#>                             Total    arm0    arm1
#> Sample size               583.000 291.000 292.000
#> Expected number of events 276.167 154.692 121.475
#> 
#> 
#>                  Power
#> Ratio of AH      0.800
#> Difference in AH 0.797
aa$acc_period
#> [1] 2.91

#====================================================================
# Mode 2: specifying target power and accrual period to obtain the
# accrual rate and sample size.
#====================================================================
acc_rate   = NULL
acc_period = 3

bb = power2n(power=power, acc_rate=acc_rate, acc_period=acc_period,
tot_time=tot_time, tau=tau,
shape0=shape0, scale0=scale0, shape1=shape1, scale1=scale1,
shapeC=shapeC, scaleC=scaleC, p1=p1, one_sided_alpha=one_sided_alpha,
measure=measure)
print(bb)
#> Tau: 3 
#> 
#> 
#>                             Total    arm0    arm1
#> Sample size               596.000 298.000 298.000
#> Expected number of events 278.555 156.333 122.222
#> 
#> 
#>                  Power
#> Ratio of AH      0.801
#> Difference in AH 0.798
bb$acc_rate
#>         [,1]
#> [1,] 198.383
# }
```
