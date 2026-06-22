# survAHtools: Tools for Design and Analysis of Randomized Clinical Trials with Average Hazard

Provides tools to support the design and analysis of randomized clinical
trials that use the average hazard (AH) with survival weight, in which
the treatment effect is summarized by the difference or ratio of the AHs
between the two groups. It addresses two key aspects of implementing
AH-based methods: (1) design considerations when the AH-based analysis
is used for the primary analysis, including power and sample size
calculation under Weibull survival and censoring assumptions, and (2)
tools for identifying the appropriate timing of the analysis based on
accumulating trial data. The methods are described in Horiguchi, Tian,
Hattori, and Uno (2026)
[doi:10.1002/sim.70624](https://doi.org/10.1002/sim.70624) .

## Details

The package supports two tasks in average hazard (AH)-based randomized
clinical trials, in which the treatment effect is summarized by the
difference or ratio of the AHs between the two groups.

**Design (power and sample size).** Five calculation modes are
available. The first two, in which the target power and exactly one of
the accrual rate or the accrual period are specified to obtain the
remaining accrual quantity and the sample size, are computed by
[`power2n`](https://www.uno1lab.com/survAHtools/reference/power2n.md):

- Mode 1: specifying power and accrual rate to calculate the accrual
  period and sample size.

- Mode 2: specifying power and accrual period to calculate the accrual
  rate and sample size.

The last three, in which exactly two of the three accrual parameters
(accrual rate, accrual period, and sample size) are specified to
calculate the power, are computed by
[`n2power`](https://www.uno1lab.com/survAHtools/reference/n2power.md):

- Mode 3: specifying accrual rate and accrual period to calculate the
  power.

- Mode 4: specifying accrual rate and sample size to calculate the
  power.

- Mode 5: specifying accrual period and sample size to calculate the
  power.

**Monitoring (timing of the analysis).**
[`ana_timing`](https://www.uno1lab.com/survAHtools/reference/ana_timing.md)
assesses whether enough information has accumulated to trigger the final
analysis, using three monitoring tools (two variance-monitoring
approaches and a conventional event-count approach).

## References

Horiguchi M, Tian L, Hattori S, Uno H. (2026) Statistics in Medicine,
45:e70624. [doi:10.1002/sim.70624](https://doi.org/10.1002/sim.70624)

## See also

[`survfit`](https://rdrr.io/pkg/survival/man/survfit.html)

## Author

**Maintainer**: Miki Horiguchi <horiguchimiki@gmail.com>
([ORCID](https://orcid.org/0000-0002-9800-1954))

Authors:

- Hajime Uno ([ORCID](https://orcid.org/0000-0003-0622-8471))
