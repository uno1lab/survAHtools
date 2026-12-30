#' @name n2power
#' @aliases n2power
#' @title Power Calculation for an Average Hazard-Based Test
#' @description Calculates the statistical power of an average hazard (AH)-based
#' test for a two-arm randomized clinical trial, given the accrual and follow-up
#' configuration and the assumed Weibull event-time and censoring distributions.
#' Three input modes are supported by specifying exactly two of \code{acc_rate},
#' \code{acc_period}, and \code{acc_number}: (i) accrual rate and accrual period,
#' (ii) accrual rate and sample size, or (iii) accrual period and sample size.
#' The remaining accrual quantity and the resulting power are returned.
#' @details The treatment effect is summarized by the difference or ratio of the
#' two groups' average hazards (AHs) over the time window from 0 to tau. The
#' function evaluates the AH in each arm under the specified Weibull event-time
#' distributions, accounts for
#' the assumed random censoring and accrual pattern, and computes the expected
#' number of events and the power for detecting a between-arm difference in AH on
#' both the ratio and the difference scales. The time units must be consistent
#' across \code{acc_period}, \code{tot_time}, and \code{tau}, and \code{tau} must
#' be shorter than \code{tot_time}.
#'
#' \code{n2power()} implements the three input modes in which the power is
#' computed by specifying exactly two of the three accrual parameters:
#' \itemize{
#'   \item Mode 3: specifying accrual rate and accrual period to calculate the
#'     power.
#'   \item Mode 4: specifying accrual rate and sample size to calculate the
#'     power.
#'   \item Mode 5: specifying accrual period and sample size to calculate the
#'     power.
#' }
#' The two complementary modes, in which the power is specified to obtain the
#' accrual configuration and sample size, are handled by \code{\link{power2n}}.
#' @author Hajime Uno, Miki Horiguchi
#' @references
#' Horiguchi M, Tian L, Hattori S, Uno H. Design and Analysis of Randomized
#' Clinical Trials With Average Hazard: Practical Guidance and Tools
#' for Implementation. Statistics in Medicine. 2026;45:e70624.
#' \doi{10.1002/sim.70624}
#' @usage n2power(acc_rate=NULL, acc_period=NULL, acc_number=NULL,
#' tot_time=NULL, tau=NULL, shape0=1, scale0=NULL, shape1=1, scale1=NULL,
#' shapeC=1, scaleC=NULL, p1=0.5, one_sided_alpha=0.025)
#' @param acc_rate Accrual rate (the number of subjects enrolled per unit
#' of time). Specify \strong{exactly two} of the three accrual parameters
#' \code{acc_rate}, \code{acc_period}, and \code{acc_number}; the remaining one
#' is derived automatically. The three valid combinations are: \code{acc_rate} +
#' \code{acc_period} (derives \code{acc_number}); \code{acc_period} +
#' \code{acc_number} (derives \code{acc_rate}); or \code{acc_rate} +
#' \code{acc_number} (derives \code{acc_period}). Default is \code{NULL}.
#' @param acc_period Accrual period (the length of time over which subjects
#' are enrolled), in the same time unit as \code{tot_time} and \code{tau}. One of
#' the three accrual parameters; specify exactly two of \code{acc_rate},
#' \code{acc_period}, and \code{acc_number} (see \code{acc_rate}). Default is
#' \code{NULL}.
#' @param acc_number Total accrual number (total sample size). One of the three
#' accrual parameters; specify exactly two of \code{acc_rate}, \code{acc_period},
#' and \code{acc_number} (see \code{acc_rate}). Default is \code{NULL}.
#' @param tot_time Total study time, measured from study activation to the final
#' analysis. Must be longer than \code{tau}. Default is \code{NULL}.
#' @param tau The truncation time used to calculate the average
#' hazard. Must be shorter than \code{tot_time}. Default is \code{NULL}.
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
#' @return an object of class \code{n2power}, a list containing:
#' \item{result1}{A matrix reporting the sample size and the expected number of
#' events, by total and by arm (Total, arm0, arm1).}
#' \item{result2}{A matrix reporting the power for the AH ratio and the AH
#' difference.}
#' \item{power_ratio, power_diff}{Power for the AH ratio and the AH
#' difference, respectively.}
#' \item{acc_rate, acc_period, acc_number, tot_time, tau}{The resulting or input
#' accrual and time parameters; the derived accrual quantity is \code{acc_number}
#' (mode 3), \code{acc_period} (mode 4), or \code{acc_rate} (mode 5).}
#' @seealso \code{\link{power2n}}
#' @examples
#' \donttest{
#' # In this example, all time-related quantities (tot_time, tau, acc_period)
#' # are expressed in years.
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
#'
#' #====================================================================
#' # Mode 3: specifying accrual rate and accrual period to calculate
#' # the power.
#' #====================================================================
#' acc_rate   = 200
#' acc_period = 3
#' acc_number = NULL
#'
#' aa = n2power(acc_rate=acc_rate, acc_period=acc_period, acc_number=acc_number,
#' tot_time=tot_time, tau=tau,
#' shape0=shape0, scale0=scale0, shape1=shape1, scale1=scale1,
#' shapeC=shapeC, scaleC=scaleC, p1=p1, one_sided_alpha=one_sided_alpha)
#' print(aa)
#'
#' #====================================================================
#' # Mode 4: specifying accrual rate and sample size to calculate the
#' # power.
#' #====================================================================
#' acc_rate   = 200
#' acc_period = NULL
#' acc_number = 600
#'
#' bb = n2power(acc_rate=acc_rate, acc_period=acc_period, acc_number=acc_number,
#' tot_time=tot_time, tau=tau,
#' shape0=shape0, scale0=scale0, shape1=shape1, scale1=scale1,
#' shapeC=shapeC, scaleC=scaleC, p1=p1, one_sided_alpha=one_sided_alpha)
#' print(bb)
#'
#' #====================================================================
#' # Mode 5: specifying accrual period and sample size to calculate the
#' # power.
#' #====================================================================
#' acc_rate   = NULL
#' acc_period = 3
#' acc_number = 600
#'
#' cc = n2power(acc_rate=acc_rate, acc_period=acc_period, acc_number=acc_number,
#' tot_time=tot_time, tau=tau,
#' shape0=shape0, scale0=scale0, shape1=shape1, scale1=scale1,
#' shapeC=shapeC, scaleC=scaleC, p1=p1, one_sided_alpha=one_sided_alpha)
#' print(cc)
#' }

#'@export
n2power <- function(acc_rate=NULL, acc_period=NULL, acc_number=NULL,
                    tot_time=NULL, tau=NULL,
                    shape0=1, scale0=NULL, shape1=1, scale1=NULL,
                    shapeC=1, scaleC=NULL, p1=0.5, one_sided_alpha=0.025){

  #=====================
  #--- Input checks
  #=====================
  if (is.null(tot_time) | is.null(tau)){
    stop("'tot_time' and 'tau' must be specified.")
  }
  if (tau >= tot_time){
    stop("'tau' (the truncation time) must be shorter than 'tot_time' (the total study time).")
  }
  if (p1 <= 0 | p1 >= 1){
    stop("'p1' (the proportion of patients allocated to the treatment arm) must be between 0 and 1.")
  }
  if (one_sided_alpha <= 0 | one_sided_alpha >= 1){
    stop("'one_sided_alpha' (the one-sided type I error rate) must be between 0 and 1.")
  }
  if (shape1 <= 0 | shape0 <= 0) {
    stop("The Weibull shape parameters for both arms ('shape0' and 'shape1') must be greater than 0.")
  }
  if (shape0 == shape1 & scale0 > scale1){
    stop("The Weibull scale parameter in the treatment arm ('scale1') must be greater than or equal to that in the control arm ('scale0'). This check applies only under the proportional hazards assumption.")
  }

  ##-- acc_type: exactly two of the three accrual parameters (acc_rate, acc_period, acc_number) must be specified; the third is derived.
  ##-- acc_type = 1: acc_rate and acc_period are given; acc_number (the sample size) is derived.
  ##-- acc_type = 2: acc_period and acc_number are given; acc_rate is derived.
  ##-- acc_type = 3: acc_rate and acc_number are given; acc_period is derived.
  n_acc = sum(!is.null(acc_rate), !is.null(acc_period), !is.null(acc_number))
  if(n_acc != 2){
    stop("Specify exactly two of the three accrual parameters ('acc_rate', 'acc_period', and 'acc_number').")
  }
  if(!is.null(acc_rate) & !is.null(acc_period)){
    acc_type = 1
  }
  if(is.null(acc_rate) & !is.null(acc_period) & !is.null(acc_number)){
    acc_type = 2
  }
  if(!is.null(acc_rate) & is.null(acc_period) & !is.null(acc_number)){
    acc_type = 3
  }

  #=====================
  #--- Derive the remaining accrual quantities
  #=====================
  if(acc_type==1){
    if(acc_period > tot_time){
      stop("'acc_period' must be shorter than or equal to 'tot_time'.")
    }
    if(acc_period <= tot_time){
      nn = ceiling(acc_rate*acc_period)
      n1 = round(nn*p1)
      n0 = nn - n1
    }
    acc_number = nn
  }
  if(acc_type==2){
    n1 = round(acc_number*p1)
    n0 = acc_number-n1

    acc_rate = acc_number/acc_period
  }
  if(acc_type==3){
    n1 = round(acc_number*p1)
    n0 = acc_number-n1

    acc_period = acc_number/acc_rate
  }

  #---The accrual period, whether given or derived, must not exceed the total study time.
  #---(acc_type 1 is checked above; this covers acc_type 2 and 3.)
  if(acc_period > tot_time){
    stop("'acc_period' must be shorter than or equal to 'tot_time'.")
  }

  #---Allocation
  p1 = p1
  p0 = 1-p1

  #---Time
  t_idx = unique(c(seq(0,tau,length=1000), tau))

  #---RMST functions, R(t)
  #---for arm0
  fun_rmst0 <- function(x){
    #--
    fun_surv <- function(w){
      1-pweibull(q=w, shape=shape0, scale=scale0)
    }
    #---
    rmst=c()
    for(ii in 1:length(x)){
      rmst[ii] = integrate(fun_surv, lower=0, upper=x[ii])$value
    }
    return(rmst)
  }

  #---for arm1
  fun_rmst1 <- function(x){
    #--
    fun_surv <- function(w){
      1-pweibull(q=w, shape=shape1, scale=scale1)
    }
    #---
    rmst=c()
    for(ii in 1:length(x)){
      rmst[ii] = integrate(fun_surv, lower=0, upper=x[ii])$value
    }
    return(rmst)
  }

  #---Cumulative hazard functions, H(t)
  #--for arm0
  fun_dH0 <- function(x){
    #---
    fun_cumhaz <- function(w){
      surv = 1-pweibull(q=w, shape=shape0, scale=scale0)
      cumhaz  = -log(surv)
      return(cumhaz)
    }
    #---
    dH = diff(c(0, fun_cumhaz(x)))
    return(dH)
  }

  #--for arm1
  fun_dH1 <- function(x){
    #---
    fun_cumhaz <- function(w){
      surv = 1-pweibull(w, shape1, scale1)
      cumhaz  = -log(surv)
      return(cumhaz)
    }
    #---
    dH = diff(c(0, fun_cumhaz(x)))
    return(dH)
  }

  #---Average hazard functions, AH(t)
  fun_ah0 <- function(x){
    pweibull(q=x, shape=shape0, scale=scale0)/fun_rmst0(x)
  }

  fun_ah1 <- function(x){
    pweibull(q=x, shape=shape1, scale=scale1)/fun_rmst1(x)
  }

  #---G(t)=Pr(min(T,C)>=t)
  #--for arm0
  fun_gt0 <- function(x){
    #--
    fun_surv <- function(w){
      1-pweibull(q=w, shape=shape0, scale=scale0)
    }
    #---
    fun_cens <- function(w){
      if(!is.null(scaleC)){
        #--random censoring
        c1 = 1-pweibull(q=w, shape=shapeC, scale=scaleC)
        #--administrative censoring
        c2 = punif(tot_time-w, 0, acc_period)
        #--Pr(min(C1, C2)>=t)
        c3 = c1*c2
        return(c3)
      }else{
        #--administrative censoring
        c2 = punif(tot_time-w, 0, acc_period)
        return(c2)
      }
    }

    gt = fun_surv(x)*fun_cens(x)
    return(gt)
  }

  #--for arm1
  fun_gt1 <- function(x){
    #--
    fun_surv <- function(w){
      1-pweibull(q=w, shape=shape1, scale=scale1)
    }
    #---
    fun_cens <- function(w){
      if(!is.null(scaleC)){
        #--random censoring
        c1 = 1-pweibull(q=w, shape=shapeC, scale=scaleC)
        #--administrative censoring
        c2 = punif(tot_time-w, 0, acc_period)
        #--Pr(min(C1, C2)>=t)
        c3 = c1*c2
        return(c3)
      }else{
        #--administrative censoring
        c2 = punif(tot_time-w, 0, acc_period)
        return(c2)
      }
    }

    gt = fun_surv(x)*fun_cens(x)
    return(gt)
  }

  #-----------------------------------------------------------
  #--- V(Q): variance estimates for W^Q (AH: log-transformed)
  #-----------------------------------------------------------
  fun_wk_vQ0 <- function(x){
    wk_vQ0 = (1/pweibull(q=tau, shape=shape0, scale=scale0) - fun_rmst0(x)/fun_rmst0(tau))^2/fun_gt0(x)
    return(wk_vQ0)
  }

  fun_wk_vQ1 <- function(x){
    wk_vQ1 = (1/pweibull(q=tau, shape=shape1, scale=scale1) - fun_rmst1(x)/fun_rmst1(tau))^2/fun_gt1(x)
    return(wk_vQ1)
  }

  vQ0 = fun_dH0(t_idx)%*%fun_wk_vQ0(t_idx)
  vQ1 = fun_dH1(t_idx)%*%fun_wk_vQ1(t_idx)


  #-----------------------------------------------------------
  #--- V(U): variance estimates for W^U (AH: NOT log-transformed)
  #-----------------------------------------------------------
  fun_wk_vU0 <- function(x){
    wk_vU0 = (1/fun_rmst0(tau) - pweibull(tau, shape=shape0, scale=scale0)*fun_rmst0(x)/fun_rmst0(tau)^2)^2/fun_gt0(x)
    return(wk_vU0)
  }

  fun_wk_vU1 <- function(x){
    wk_vU1 = (1/fun_rmst1(tau) - pweibull(tau, shape=shape1, scale=scale1)*fun_rmst1(x)/fun_rmst1(tau)^2)^2/fun_gt1(x)
    return(wk_vU1)
  }

  vU0 = fun_dH0(t_idx)%*%fun_wk_vU0(t_idx)
  vU1 = fun_dH1(t_idx)%*%fun_wk_vU1(t_idx)

  #=======================================
  #----Ratio of AH at tau (theta_tau)
  #=======================================
  theta_tau = fun_ah1(tau)/fun_ah0(tau)

  #---From N to power
  wk_Q    = sqrt(acc_number*log(theta_tau)^2/(1/p0*vQ0 + 1/p1*vQ1))
  power_Q = pnorm(wk_Q-qnorm(1-one_sided_alpha))
  #power_Q

  #========================================
  #----Difference of AH at tau (eta_tau)
  #========================================
  eta_tau = fun_ah1(tau)-fun_ah0(tau)

  #---From N to power
  wk_U    = sqrt(acc_number*eta_tau^2/(1/p0*vU0 + 1/p1*vU1))
  power_U = pnorm(wk_U-qnorm(1-one_sided_alpha))
  #power_U

  #=========================================================
  #---The theoretical numbers for vQ and vU
  #---For monitoring tool 1: 1/variance (uses \hat{G} only)
  #---These are the variances of the estimators themselves at the planned
  #---sample size (not multiplied by the sample size).
  #=========================================================
  vQ_target = as.vector(vQ1/n1 + vQ0/n0)
  #1/vQ_target

  vU_target = as.vector(vU1/n1 + vU0/n0)
  #1/vU_target


  #==============================================================================
  #---Expected number of events with parameters determined at the design stage
  #---For monitoring tool 3: the number of events
  #==============================================================================
  #---The sample size (acc_number) is passed directly, so that the number of events
  #---is computed for the same sample size as the one reported in the output.
  event_tmp    = find_n_events(acc_rate=NULL, acc_period=acc_period, acc_number=acc_number, tot_time=tot_time, tau=tau, shape0=shape0, scale0=scale0, shape1=shape1, scale1=scale1,
                               shapeC=shapeC, scaleC=scaleC, p1=p1)
  event_target = event_tmp$n_events
  #event_target

  #--------------
  # Output 1
  #--------------
  out1 = matrix(0,2,3)

  out1[1,1] = n0 + n1
  out1[1,2] = n0
  out1[1,3] = n1
  out1[2,1] = event_tmp$n_events
  out1[2,2] = event_tmp$Y0
  out1[2,3] = event_tmp$Y1

  rownames(out1) = c("Sample size", "Expected number of events")
  colnames(out1) = c("Total", "arm0", "arm1")

  #--------------
  # Output 2
  #--------------
  out2 = matrix(NA, nrow=2, ncol=1)
  out2[1,1] = power_Q
  out2[2,1] = power_U

  rownames(out2) = c("Ratio of AH", "Difference in AH")
  colnames(out2) = "Power"



  #============
  #---Output
  #============
  Z = list()
  Z$result1      = out1
  Z$result2      = out2
  Z$power_ratio  = power_Q
  Z$power_diff   = power_U
  Z$acc_rate     = acc_rate
  Z$acc_period   = acc_period
  Z$acc_number   = acc_number
  Z$tot_time     = tot_time
  Z$tau          = tau

  #---Target values
  attr(Z, "vQ_target")    = vQ_target
  attr(Z, "vU_target")    = vU_target
  attr(Z, "event_target") = event_target

  class(Z) = "n2power"
  return(Z)
}





