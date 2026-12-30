#' @keywords internal
#' @details
#' The package supports two tasks in average hazard (AH)-based randomized
#' clinical trials, in which the treatment effect is summarized by the difference
#' or ratio of the AHs between the two groups.
#'
#' \strong{Design (power and sample size).} Five calculation modes are available.
#' The first two, in which the target power and exactly one of the accrual rate
#' or the accrual period are specified to obtain the remaining accrual quantity
#' and the sample size, are computed by \code{\link{power2n}}:
#' \itemize{
#'   \item Mode 1: specifying power and accrual rate to calculate the accrual
#'     period and sample size.
#'   \item Mode 2: specifying power and accrual period to calculate the accrual
#'     rate and sample size.
#' }
#' The last three, in which exactly two of the three accrual parameters (accrual
#' rate, accrual period, and sample size) are specified to calculate the power,
#' are computed by \code{\link{n2power}}:
#' \itemize{
#'   \item Mode 3: specifying accrual rate and accrual period to calculate the
#'     power.
#'   \item Mode 4: specifying accrual rate and sample size to calculate the
#'     power.
#'   \item Mode 5: specifying accrual period and sample size to calculate the
#'     power.
#' }
#'
#' \strong{Monitoring (timing of the analysis).} \code{\link{ana_timing}}
#' assesses whether enough information has accumulated to trigger the final
#' analysis, using three monitoring tools (two variance-monitoring approaches and
#' a conventional event-count approach).
#' @references Horiguchi M, Tian L, Hattori S, Uno H. (2026) Statistics in
#' Medicine, 45:e70624. \doi{10.1002/sim.70624}
#' @seealso
#' \code{\link[survival]{survfit}}
#' @importFrom stats pnorm qnorm pweibull qweibull punif integrate optimize
#' @importFrom survival survfit Surv
#' @importFrom graphics plot abline
"_PACKAGE"
