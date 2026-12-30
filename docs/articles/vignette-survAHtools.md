# Vignette for survAHtools package

## 1 Introduction

In randomized clinical trials (RCTs) with time-to-event outcomes, the
log-rank test combined with Cox’s hazard ratio (HR) estimation has been
the standard framework for evaluating treatment effects for several
decades. While this framework offers several advantages, concerns have
been raised about the limitations of HR as a summary measure of the
magnitude of the treatment effect. In particular, HR does not directly
provide information on the absolute hazard in each group, which limits
its clinical interpretability (Uno et al. 2014). Moreover, when the
proportional hazards assumption is violated, the interpretation of HR
and the generalizability of study findings become challenging because
the estimated HR may depend on the study-specific censoring distribution
(Horiguchi et al. 2019).

To address these limitations, an alternative approach based on the
average hazard (AH) has been proposed. The AH over a time window \[0,
τ\] can be interpreted as the average incidence rate during that period.
AH can be estimated without relying on any strong model assumptions, and
the resulting estimate does not depend on the underlying study-specific
censoring distribution. By estimating AHs for the treatment and control
groups, treatment effects can be summarized on both absolute and
relative scales through their difference or ratio, thereby enhancing the
clinical interpretability of treatment effects on time-to-event outcomes
(Uno and Horiguchi 2023).

Building on this framework, Horiguchi et al. (2026) introduced practical
guidance for the use of AH-based methods in the primary analysis of
RCTs, together with the **survAHtools** package. This guidance focuses
on key aspects of implementing AH-based comparisons in RCTs, including
(1) design considerations when AH-based methods are used as the primary
analysis and (2) tools for determining the appropriate timing of the
analysis.

The **survAHtools** package provides tools for the design and analysis
of RCTs in which treatment effects are summarized by the difference or
ratio of AHs between treatment groups.

This vignette demonstrates two practical applications of the package,
following the illustrative case studies presented in Horiguchi et
al. (2026):

- **Sample size determination** at the design stage, using
  [`n2power()`](https://www.uno1lab.com/survAHtools/reference/n2power.md)
  and
  [`power2n()`](https://www.uno1lab.com/survAHtools/reference/power2n.md).
- **Identification of the timing of the analysis** during trial conduct,
  using
  [`ana_timing()`](https://www.uno1lab.com/survAHtools/reference/ana_timing.md).

## 2 Installation

The released version of **survAHtools** can be installed from CRAN:

``` r

install.packages("survAHtools")
```

To install the latest development version:

``` r

devtools::install_github("uno1lab/survAHtools")
```

Once installed, load the package:

``` r

library(survAHtools)
```

## 3 Sample Size Determination

We illustrate the design of a two-arm superiority trial in which the
primary analysis is based on the difference or ratio of the AHs from the
two groups, following the worked example in Section 5.1 of Horiguchi et
al. (2026).

### 3.1 Specify the survival function of the control group

The first step is to specify the event-time distribution in the control
group (Group 0), S0(t). The package supports the Weibull distribution
for the event time distribution, parameterized by a shape and a scale.
The exponential distribution is the special case with `shape0 = 1`; for
an exponential distribution with rate λ0, set the scale to
`scale0 = 1/λ0`.

When patient-level data from previous studies are available or can be
reconstructed from publications, one may estimate the Weibull parameters
for S0(t) from the data. Alternatively, a conventional approach may be
employed: one may use the median survival time information from previous
studies and translate it to the rate parameter of the exponential
distribution. In this case example, let us use the latter approach.
Suppose the median survival time in the control group is 2.0 years.
Assuming that the event time follows an exponential distribution, the
rate parameter is then calculated by λ0 = -log(0.5)/2.0 = 0.34657 events
per person-year, i.e., about 0.35 events per one-person-year
(`shape0 = 1`, `scale0 = 1/0.34657`).

### 3.2 Specify the time window (τ) and calculate AH in the control group

The time window τ over which the AH is calculated should be a clinically
meaningful value (i.e., the duration over which the treatment effect is
meaningful) and align with the study objective. In this example we let τ
be 3 years (`tau = 3`). Because we assume an exponential distribution,
the AH in the control group is λ0 = 0.34657 regardless of the choice of
τ.

### 3.3 Specify the difference in AH to be detected and the treatment-group survival

In this case example, the AH in the control group is 0.34657, which
means about 0.35 events per one-person-year. Suppose that a 30%
reduction of the AH is a clinically meaningful reduction; note that this
decision also typically involves discussion with the clinical team. The
AH in the treatment group (Group 1) is then determined as 0.34657 × 0.7
= 0.24260.

The package supports the Weibull distribution for the event time
distribution. Here, users choose a shape parameter and determine the
scale parameter, given the AH value and τ. In this example we choose 1
for the shape parameter, which means that we assume an exponential
distribution for the treatment group. In this simple scenario, the rate
parameter for the treatment group is λ1 = 0.24260 (`shape1 = 1`,
`scale1 = 1/0.24260`).

### 3.4 Specify the total study time

The total study time is the time from study activation to the final
analysis, and should be sufficiently longer than τ. Here we specify it
to be 4 years (`tot_time = 4`).

### 3.5 Specify the rate of random censoring

The package supports an exponential distribution for random censoring.
Assuming an annual dropout rate of 3% corresponds to a rate parameter of
λD = -log(0.97) = 0.03046 (`shapeC = 1`, `scaleC = 1/0.03046`).
Administrative censoring should not be included in the random censoring
rate.

### 3.6 Specify the allocation rate

We use the balanced allocation p1 = 0.5, which is commonly used in
practice (`p1 = 0.5`).

### 3.7 Specify the type I error rate

The type I error α is commonly set at 0.05 (two-sided). The package
supports the specification with a one-sided α
(`one_sided_alpha = 0.025`).

### 3.8 Power and sample size calculation

Using these parameters, power and sample size can be calculated. The
package supports calculations in five modes. The first two modes are
implemented by
[`power2n()`](https://www.uno1lab.com/survAHtools/reference/power2n.md):

1.  Specifying power and accrual rate to calculate the accrual period
    and sample size.
2.  Specifying power and accrual period to calculate the accrual rate
    and sample size.

The last three modes are implemented by
[`n2power()`](https://www.uno1lab.com/survAHtools/reference/n2power.md):

3.  Specifying accrual rate and accrual period to calculate the power.
4.  Specifying accrual rate and sample size to calculate the power.
5.  Specifying accrual period and sample size to calculate the power.

In this worked example, we use the third mode. Let the accrual rate be
200 per year (`acc_rate = 200`) and the accrual period be 3 years
(`acc_period = 3`). This configuration results in a total sample size of
600. Below is how these parameters are specified in
[`n2power()`](https://www.uno1lab.com/survAHtools/reference/n2power.md)
and its output:

``` r

power <- n2power(acc_rate = 200,
                 acc_period = 3,
                 tot_time = 4,
                 tau = 3,
                 shape0 = 1, scale0 = 1/0.34657,
                 shape1 = 1, scale1 = 1/0.24260,
                 shapeC = 1, scaleC = 1/0.03046,
                 p1 = 0.5,
                 one_sided_alpha = 0.025)
print(power)
#> Tau: 3 
#> 
#> 
#>                             Total    arm0    arm1
#> Sample size               600.000 300.000 300.000
#> Expected number of events 280.721 157.549 123.172
#> 
#> 
#>                  Power
#> Ratio of AH      0.803
#> Difference in AH 0.800
```

Alternatively, when the target power is fixed,
[`power2n()`](https://www.uno1lab.com/survAHtools/reference/power2n.md)
solves for the accrual configuration and the required sample size (the
first two modes), with `measure = "ratio"` so that the calculation is
based on the AH ratio (use `measure = "difference"` to base it on the AH
difference).

Mode (ii) — specifying the accrual period — is solved in closed form and
is fast. For example, to find the accrual rate and sample size that
achieve 80% power for an accrual period of 3 years:

``` r

power <- power2n(power = 0.8,
                 acc_period = 3,
                 tot_time = 4,
                 tau = 3,
                 shape0 = 1, scale0 = 1/0.34657,
                 shape1 = 1, scale1 = 1/0.24260,
                 shapeC = 1, scaleC = 1/0.03046,
                 p1 = 0.5,
                 one_sided_alpha = 0.025,
                 measure = "ratio")
print(power$acc_rate)
#>         [,1]
#> [1,] 198.383
print(power)
#> Tau: 3 
#> 
#> 
#>                            Total    arm0    arm1
#> Sample size               596.00 298.000 298.000
#> Expected number of events 278.85 156.499 122.351
#> 
#> 
#>                  Power
#> Ratio of AH      0.801
#> Difference in AH 0.798
```

Mode (i) — specifying the accrual rate instead, to obtain the accrual
period — has no closed form, because the per-subject information depends
on the accrual period itself (through administrative censoring). It is
therefore solved by a numerical search and **can take a few minutes**.
The call is shown below but is not run in this vignette; it returns
essentially the same design (sample size, expected number of events, and
power) as Mode (ii) above:

``` r

power <- power2n(power = 0.8,
                 acc_rate = 200,
                 tot_time = 4,
                 tau = 3,
                 shape0 = 1, scale0 = 1/0.34657,
                 shape1 = 1, scale1 = 1/0.24260,
                 shapeC = 1, scaleC = 1/0.03046,
                 p1 = 0.5,
                 one_sided_alpha = 0.025,
                 measure = "ratio")
print(power$acc_period)
print(power)
```

The object returned by
[`power2n()`](https://www.uno1lab.com/survAHtools/reference/power2n.md)
has the same structure as the output of
[`n2power()`](https://www.uno1lab.com/survAHtools/reference/n2power.md),
with the solved accrual quantity (`power$acc_rate` in mode (ii) or
`power$acc_period` in mode (i)) and the corresponding sample size and
achieved power in the printed summary.

## 4 Identification of the Timing of the Analysis

During trial conduct,
[`ana_timing()`](https://www.uno1lab.com/survAHtools/reference/ana_timing.md)
helps assess whether enough information has accumulated to trigger the
final analysis. It takes the targeted (design-stage) parameters together
with the current blinded trial data, and computes a monitoring curve as
a function of calendar time, comparing the current value against its
target.

### 4.1 Input data

The input data, `present_data`, must be a data frame with one record per
subject containing three variables: `enrollment_time`, `study_time`, and
`censoring_indicator`.

- `enrollment_time` is each subject’s enrollment time (day), with the
  study activation time set to 0.
- `study_time` is the time from enrollment to either the event or
  censoring, including administrative censoring (day).
- `censoring_indicator` equals 0 if the event was observed and 1 if the
  observation was censored.

Time-related inputs are assumed to be in **days** (`enrollment_time`,
`study_time`, `tau`, `planned_tot_time`, `planned_acc_period`;
`planned_acc_rate` as subjects per day), since the monitoring curve
advances in unit (one-day) steps.

The package includes a simulated blinded interim dataset as an example,
`example_present_data`:

``` r

present_data <- example_present_data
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
```

### 4.2 Monitoring tools

[`ana_timing()`](https://www.uno1lab.com/survAHtools/reference/ana_timing.md)
provides three timing tools, selected through `monitoring_tool`:

- `monitoring_tool = 1`: variance monitoring approach (ξ1), which
  anchors the monitored information to the design-stage survival
  specifications.
- `monitoring_tool = 2`: variance monitoring approach (ξ2), which uses
  the pooled Kaplan-Meier estimator from the interim blinded data.
- `monitoring_tool = 3`: conventional event-count monitoring approach
  (ξ3).

For tools 1 and 2 the criterion is the ratio of the target variance V0
to the current variance V(s), where s denotes the calendar time at which
the interim data are evaluated; for tool 3 it is the ratio of the
observed to the target number of events. A ratio reaching 1 indicates
that the data are ready for the final analysis.

The examples below evaluate the timing with each of the three tools,
using design-stage parameters matching the planned trial. Calling
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) on the returned
object draws the monitoring curve together with a horizontal reference
line at the target value of 1 and a vertical line at the originally
planned analysis timing (`planned_tot_time`).

Note that the monitoring curve (and hence the x-axis of each plot)
starts at calendar time s = (τ + 1): the AH over \[0, τ\] cannot be
evaluated until at least one subject has been followed through τ, so no
value is defined before then. The curve extends no further than a
monitoring cap on calendar time. Enrollment is considered complete once
the number of subjects in the present data has reached the planned
sample size. While enrollment is ongoing, the monitoring cap is the
larger of the planned accrual period plus τ and the latest calendar time
on the monitoring curve. Once enrollment is complete, the cap is the
calendar time of the last enrollment plus τ. However, the curve is only
as long as the present data allow: with interim data that have not yet
reached the cap, it ends at the most recent calendar time available,
which may be well before the cap. In that case the curve stops before
reaching either the threshold of 1 or the cap, as in the examples below.

**Variance monitoring approach (ξ1).**

``` r

vm1 <- ana_timing(present_data,
                  planned_acc_rate = 1,
                  planned_acc_period = 300,
                  planned_tot_time = 400,
                  tau = 200,
                  shape0 = 1, scale0 = 240,
                  shape1 = 1, scale1 = 400,
                  shapeC = 1, scaleC = 1898.244,
                  p1 = 0.5,
                  one_sided_alpha = 0.025,
                  monitoring_tool = 1)
print(vm1)
#> Monitoring tool 1: Variance Monitoring Using Design-Stage Survival
#> Specifications
#> 
#> 
#>                          Est.
#> Target variance [V0]    0.033
#> Current variance [V(s)] 0.035
#> Ratio [V0/V(s)]         0.944

plot(vm1, main = "Monitoring tool 1 (ξ1)")
```

![](vignette-survAHtools_files/figure-html/unnamed-chunk-8-1.png)

**Variance monitoring approach (ξ2),** which uses the pooled
Kaplan-Meier estimator from the interim blinded data.

``` r

vm2 <- ana_timing(present_data,
                  planned_acc_rate = 1,
                  planned_acc_period = 300,
                  planned_tot_time = 400,
                  tau = 200,
                  shape0 = 1, scale0 = 240,
                  shape1 = 1, scale1 = 400,
                  shapeC = 1, scaleC = 1898.244,
                  p1 = 0.5,
                  one_sided_alpha = 0.025,
                  monitoring_tool = 2)
print(vm2)
#> Monitoring tool 2: Variance Monitoring Using Pooled Kaplan-Meier
#> Estimates Under Blinding
#> 
#> 
#>                          Est.
#> Target variance [V0]    0.032
#> Current variance [V(s)] 0.035
#> Ratio [V0/V(s)]         0.908

plot(vm2, main = "Monitoring tool 2 (ξ2)")
```

![](vignette-survAHtools_files/figure-html/unnamed-chunk-9-1.png)

**Conventional event-count monitoring approach (ξ3).**

``` r

vm3 <- ana_timing(present_data,
                  planned_acc_rate = 1,
                  planned_acc_period = 300,
                  planned_tot_time = 400,
                  tau = 200,
                  shape0 = 1, scale0 = 240,
                  shape1 = 1, scale1 = 400,
                  shapeC = 1, scaleC = 1898.244,
                  p1 = 0.5,
                  one_sided_alpha = 0.025,
                  monitoring_tool = 3)
print(vm3)
#> Monitoring tool 3: Conventional Number of Events Monitoring Approach
#> 
#> 
#>                                    Est.
#> Target number of events [Y0]    128.763
#> Current number of events [Y(s)] 123.000
#> Ratio [Y(s)/Y0]                   0.955

plot(vm3, main = "Monitoring tool 3 (ξ3)")
```

![](vignette-survAHtools_files/figure-html/unnamed-chunk-10-1.png)

In each plot the horizontal dashed line marks the threshold of 1, and
the vertical dot-dash line marks the originally planned analysis timing
(s = 400, the planned total study time). The analysis timing is the
first calendar time at which the curve reaches the threshold of 1, or
the cap if the curve has not reached 1 by then. In this dataset, the
present data end well before the cap, and none of the three curves has
reached the threshold within the available follow-up, suggesting that
the data are not yet mature and follow-up should continue toward the
analysis.

## 5 Conclusions

The **survAHtools** package supports both the design and analysis of
AH-based randomized clinical trials. At the design stage,
[`n2power()`](https://www.uno1lab.com/survAHtools/reference/n2power.md)
and
[`power2n()`](https://www.uno1lab.com/survAHtools/reference/power2n.md)
provide flexible power and sample size calculations under Weibull
survival and censoring assumptions. During trial conduct,
[`ana_timing()`](https://www.uno1lab.com/survAHtools/reference/ana_timing.md)
offers three tools to help determine the appropriate timing of the
analysis.

We hope that the **survAHtools** package, together with this vignette,
will be helpful for conducting RCTs using AH-based analysis methods.

## References

Horiguchi M, Hassett M, Uno H. How do the accrual pattern and follow-up
duration affect the hazard ratio estimate when the proportional hazards
assumption is violated? *Oncologist.* 2019;24(7):867-871.
<https://doi.org/10.1634/theoncologist.2018-0141>

Horiguchi M, Tian L, Hattori S, Uno H. Design and Analysis of Randomized
Clinical Trials With Average Hazard: Practical Guidance and Tools for
Implementation. *Statistics in Medicine.* 2026;45:e70624.
<https://doi.org/10.1002/sim.70624>

Uno H, Claggett B, Tian L, et al. Moving beyond the hazard ratio in
quantifying the between-group difference in survival analysis. *Journal
of Clinical Oncology.* 2014;32(22):2380-2385.
<https://doi.org/10.1200/JCO.2014.55.2208>

Uno H, Horiguchi M. Ratio and difference of average hazard with survival
weight: new measures to quantify survival benefit of new therapy.
*Statistics in Medicine.* 2023;42(7):936-952.
<https://doi.org/10.1002/sim.9651>
