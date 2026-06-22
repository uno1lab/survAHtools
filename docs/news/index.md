# Changelog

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
