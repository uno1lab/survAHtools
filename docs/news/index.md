# Changelog

## survAHtools 1.1.0 (2026-12-30)

- [`n2power()`](https://www.uno1lab.com/survAHtools/reference/n2power.md),
  [`power2n()`](https://www.uno1lab.com/survAHtools/reference/power2n.md):
  the expected number of events now correctly accounts for the
  allocation ratio `p1`. This correction does not affect results when
  `p1 = 0.5`.
- [`n2power()`](https://www.uno1lab.com/survAHtools/reference/n2power.md):
  when the sample size is given directly (`acc_number`), the expected
  number of events is now computed for exactly that sample size. In
  version 1.0.0 it could be computed for one additional subject because
  of floating-point rounding.
- [`n2power()`](https://www.uno1lab.com/survAHtools/reference/n2power.md),
  [`power2n()`](https://www.uno1lab.com/survAHtools/reference/power2n.md):
  the method for calculating the expected number of events (internal
  function `find_n_events()`) was modified. The calculation is now
  faster. In the worked examples, the expected number of events is about
  0.1% larger than in version 1.0.0.
- [`ana_timing()`](https://www.uno1lab.com/survAHtools/reference/ana_timing.md):
  Fixed a bug in the calculation of the ratio V0/V(s) for
  `monitoring_tool = 1` and `2`. The ratio is unchanged when the number
  enrolled equals the planned sample size. This fix does not affect
  monitoring tool 3 or the results of
  [`n2power()`](https://www.uno1lab.com/survAHtools/reference/n2power.md)
  and
  [`power2n()`](https://www.uno1lab.com/survAHtools/reference/power2n.md).
- [`ana_timing()`](https://www.uno1lab.com/survAHtools/reference/ana_timing.md),
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html): Improved
  handling of boundary cases and added input checks for `study_time`.

## survAHtools 1.0.0 (2026-06-22)

- Initial release.

- [`power2n()`](https://www.uno1lab.com/survAHtools/reference/power2n.md):
  sample size and accrual calculation for a target power of an average
  hazard (AH)-based test, supporting two input modes (specify the target
  power and exactly one of accrual rate or accrual period):

  - Mode 1: specifying power and accrual rate to calculate the accrual
    period and sample size.
  - Mode 2: specifying power and accrual period to calculate the accrual
    rate and sample size.

- [`n2power()`](https://www.uno1lab.com/survAHtools/reference/n2power.md):
  power calculation for an AH-based test, supporting three input modes
  (specify exactly two of accrual rate, accrual period, and sample
  size):

  - Mode 3: specifying accrual rate and accrual period to calculate the
    power.
  - Mode 4: specifying accrual rate and sample size to calculate the
    power.
  - Mode 5: specifying accrual period and sample size to calculate the
    power.

- [`ana_timing()`](https://www.uno1lab.com/survAHtools/reference/ana_timing.md):
  identification of the timing of the analysis using three monitoring
  tools (two variance-monitoring approaches and a conventional
  event-count approach).

- `example_present_data`: example dataset used in the documentation.
