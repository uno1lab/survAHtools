#' @name power2n
#' @aliases power2n
#' @title Sample Size Calculation for a Target Power of an Average Hazard-Based Test
#' @description Determines the accrual configuration and sample size required to
#' achieve a target power for an average hazard (AH)-based test in a two-arm
#' randomized clinical trial. Given the target \code{power} and exactly one of
#' the accrual rate or the accrual period, the function searches for or calculates
#' the other accrual quantity that attains the target power, and then returns the
#' resulting design. Two input modes are supported:
#' (i) specify \code{power} and \code{acc_rate} to obtain the accrual period and
#' sample size; or (ii) specify \code{power} and \code{acc_period} to obtain the
#' accrual rate and sample size.
#' @details The achieved power is taken on the AH ratio scale
#' (\code{measure = "ratio"}) or the AH difference scale
#' (\code{measure = "difference"}). The two modes are solved differently:
#' \itemize{
#'   \item Mode 1 (specify \code{acc_rate}) has no closed form, because
#'     the per-subject information depends on the accrual period itself (through
#'     administrative censoring). It is therefore solved by a numerical
#'     search (\code{\link[stats]{optimize}}); this can take a few minutes.
#'   \item Mode 2 (specify \code{acc_period}) is solved in closed form
#'     and is fast: the required sample size is obtained directly by inverting
#'     \code{\link{n2power}}'s power formula and the accrual rate follows.
#' }
#' The design-stage parameters \code{tot_time}, \code{tau}, \code{shape0},
#' \code{scale0}, \code{shape1}, \code{scale1}, \code{shapeC}, \code{scaleC},
#' \code{p1}, and \code{one_sided_alpha} have the same meaning as in
#' \code{\link{n2power}}.
#' @author Hajime Uno, Miki Horiguchi
#' @references
#' Horiguchi M, Tian L, Hattori S, Uno H. Design and Analysis of Randomized
#' Clinical Trials With Average Hazard: Practical Guidance and Tools
#' for Implementation. Statistics in Medicine. 2026;45:e70624.
#' \doi{10.1002/sim.70624}
#' @usage power2n(power=NULL, acc_rate=NULL, acc_period=NULL,
#' tot_time=NULL, tau=NULL, shape0=1, scale0=NULL, shape1=1, scale1=NULL,
#' shapeC=1, scaleC=NULL, p1=0.5, one_sided_alpha=0.025, measure="ratio")
#' @param power Target power, a value between 0 and 1. Default is \code{NULL}.
#' @param acc_rate Accrual rate (the number of subjects enrolled per unit of
#' time). Specify \code{power} together with \strong{exactly one} of
#' \code{acc_rate} and \code{acc_period}; the other is derived. Supplying
#' \code{acc_rate} derives \code{acc_period} (and the sample size). Default is
#' \code{NULL}.
#' @param acc_period Accrual period (the length of time over which subjects are
#' enrolled), in the same time unit as \code{tot_time} and \code{tau}. Supplying
#' \code{acc_period} derives \code{acc_rate} (and the sample size). Default is
#' \code{NULL}.
#' @param tot_time Total study time, measured from study activation to the final
#' analysis. Must be longer than \code{tau}. Default is \code{NULL}.
#' @param tau The truncation time used to calculate the average hazard. Must be
#' shorter than \code{tot_time}. Default is \code{NULL}.
#' @param shape0 Shape parameter of the Weibull event-time distribution in the
#' control group (Group 0). \code{shape0 = 1} corresponds to an exponential
#' distribution. Default is \code{1}.
#' @param scale0 Scale parameter of the Weibull event-time distribution in the
#' control group. For an exponential distribution with rate lambda0, set
#' \code{scale0 = 1/lambda0}. Default is \code{NULL}.
#' @param shape1 Shape parameter of the Weibull event-time distribution in the
#' treatment group (Group 1). \code{shape1 = 1} corresponds to an exponential
#' distribution. Default is \code{1}.
#' @param scale1 Scale parameter of the Weibull event-time distribution in the
#' treatment group. For an exponential distribution with rate lambda1,
#' set \code{scale1 = 1/lambda1}. Default is \code{NULL}.
#' @param shapeC Shape parameter of the Weibull distribution for random
#' censoring. \code{shapeC = 1} corresponds to exponential (constant-rate)
#' censoring. Administrative censoring should not be included here. Default is
#' \code{1}.
#' @param scaleC Scale parameter of the Weibull random censoring distribution.
#' For an exponential dropout with rate lambdaD, set \code{scaleC = 1/lambdaD}.
#' Set \code{scaleC = NULL} (the default) to assume no random censoring (only
#' administrative censoring is applied). Default is \code{NULL}.
#' @param p1 Allocation rate (the proportion of subjects assigned to the
#' treatment group (Group 1)). Must be between 0 and 1; \code{p1 = 0.5} gives
#' balanced allocation. Default is \code{0.5}.
#' @param one_sided_alpha One-sided type I error rate. Default is \code{0.025}.
#' @param measure The summary measure on which the target power is defined:
#' \code{"ratio"} (the AH ratio) or \code{"difference"} (the AH difference).
#' Default is \code{"ratio"}.
#' @return an object of class \code{n2power} (see \code{\link{n2power}}),
#' evaluated at the solved accrual configuration, a list containing:
#' \item{result1}{A matrix reporting the sample size and the expected number of
#' events, by total and by arm (Total, arm0, arm1).}
#' \item{result2}{A matrix reporting the power for the AH ratio and the AH
#' difference.}
#' \item{power_ratio, power_diff}{Power for the AH ratio and the AH
#' difference, respectively.}
#' \item{acc_rate, acc_period, acc_number, tot_time, tau}{The resulting or input
#' accrual and time parameters; the solved accrual quantity is \code{acc_period}
#' (mode 1) or \code{acc_rate} (mode 2).}
#' @seealso \code{\link{n2power}}
#' @examples
#' \donttest{
#' # In this example, all time-related quantities (tot_time, tau, acc_period)
#' # are expressed in years.
#' power           = 0.8
#' tot_time        = 4
#' tau             = 3
#' shape0          = 1
#' scale0          = 1/0.34657
#' shape1          = 1
#' scale1          = 1/0.24260
#' shapeC          = 1
#' scaleC          = 1/0.03046
#' p1              = 0.5
#' one_sided_alpha = 0.025
#' measure         = "ratio"
#'
#' #====================================================================
#' # Mode 1: specifying target power and accrual rate to obtain the
#' # accrual period and sample size. This mode runs a numerical search
#' # and can take a few minutes.
#' #====================================================================
#' acc_rate   = 200
#' acc_period = NULL
#'
#' aa = power2n(power=power, acc_rate=acc_rate, acc_period=acc_period,
#' tot_time=tot_time, tau=tau,
#' shape0=shape0, scale0=scale0, shape1=shape1, scale1=scale1,
#' shapeC=shapeC, scaleC=scaleC, p1=p1, one_sided_alpha=one_sided_alpha,
#' measure=measure)
#' print(aa)
#' aa$acc_period
#'
#' #====================================================================
#' # Mode 2: specifying target power and accrual period to obtain the
#' # accrual rate and sample size.
#' #====================================================================
#' acc_rate   = NULL
#' acc_period = 3
#'
#' bb = power2n(power=power, acc_rate=acc_rate, acc_period=acc_period,
#' tot_time=tot_time, tau=tau,
#' shape0=shape0, scale0=scale0, shape1=shape1, scale1=scale1,
#' shapeC=shapeC, scaleC=scaleC, p1=p1, one_sided_alpha=one_sided_alpha,
#' measure=measure)
#' print(bb)
#' bb$acc_rate
#' }
#' @export
power2n <- function(power=NULL, acc_rate=NULL, acc_period=NULL,
                    tot_time=NULL, tau=NULL,
                    shape0=1, scale0=NULL, shape1=1, scale1=NULL,
                    shapeC=1, scaleC=NULL, p1=0.5, one_sided_alpha=0.025,
                    measure="ratio"){

  #=====================
  #--- Input checks
  #=====================
  if(is.null(power)){
    stop("'power' must be specified.")
  }
  if(power <= 0 | power >= 1){
    stop("'power' must be between 0 and 1.")
  }
  if(is.null(tot_time) | is.null(tau)){
    stop("'tot_time' and 'tau' must be specified.")
  }
  if(tau >= tot_time){
    stop("'tau' (the truncation time) must be shorter than 'tot_time' (the total study time).")
  }
  if(p1 <= 0 | p1 >= 1){
    stop("'p1' (the proportion of patients allocated to the treatment arm) must be between 0 and 1.")
  }
  if(one_sided_alpha <= 0 | one_sided_alpha >= 1){
    stop("'one_sided_alpha' (the one-sided type I error rate) must be between 0 and 1.")
  }
  if(shape1 <= 0 | shape0 <= 0){
    stop("The Weibull shape parameters for both arms ('shape0' and 'shape1') must be greater than 0.")
  }
  if(shape0 == shape1 & scale0 > scale1){
    stop("The Weibull scale parameter in the treatment arm ('scale1') must be greater than or equal to that in the control arm ('scale0'). This check applies only under the proportional hazards assumption.")
  }
  if(!(measure %in% c("ratio", "difference"))){
    stop("'measure' must be either \"ratio\" or \"difference\".")
  }

  #=====================================================================
  #--- Mode: specify 'power' together with exactly one of acc_rate / acc_period
  #=====================================================================
  has_rate   = !is.null(acc_rate)
  has_period = !is.null(acc_period)
  if(has_rate == has_period){
    stop("Specify 'power' together with exactly one of 'acc_rate' and 'acc_period'.")
  }

  if(has_rate){
    #--- Mode (i): given acc_rate, search the accrual period
    acc_period = find_acc_period(acc_rate=acc_rate, tot_time=tot_time, tau=tau,
                                 shape0=shape0, scale0=scale0, shape1=shape1, scale1=scale1,
                                 shapeC=shapeC, scaleC=scaleC, p1=p1, one_sided_alpha=one_sided_alpha,
                                 power=power, measure=measure)
  }else{
    #--- Mode (ii): given acc_period, search the accrual rate
    acc_rate = find_acc_rate(acc_period=acc_period, tot_time=tot_time, tau=tau,
                             shape0=shape0, scale0=scale0, shape1=shape1, scale1=scale1,
                             shapeC=shapeC, scaleC=scaleC, p1=p1, one_sided_alpha=one_sided_alpha,
                             power=power, measure=measure)
  }

  #=====================================================================
  #--- Evaluate the design at the solved accrual (sample size, events, power)
  #=====================================================================
  out = n2power(acc_rate=acc_rate, acc_period=acc_period, acc_number=NULL,
                tot_time=tot_time, tau=tau,
                shape0=shape0, scale0=scale0, shape1=shape1, scale1=scale1,
                shapeC=shapeC, scaleC=scaleC, p1=p1, one_sided_alpha=one_sided_alpha)

  return(out)
}
