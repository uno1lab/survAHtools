#========================================
# fun-n2power-pooled-var.R (hidden)
#========================================

n2power_pooled_var <- function(acc_rate=NULL, acc_period=NULL, acc_number=NULL, tot_time=NULL, tau=NULL, shape0=1, scale0=NULL, shape1=1, scale1=NULL,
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
  fun_rmst <- function(x){
    #--
    fun_surv <- function(w){
      S0    = 1-pweibull(q=w, shape=shape0, scale=scale0)
      S1    = 1-pweibull(q=w, shape=shape1, scale=scale1)
      S_bar = p0*S0 + p1*S1
      return(S_bar)
    }

    #---
    rmst=c()
    for(ii in 1:length(x)){
      rmst[ii] = integrate(fun_surv, lower=0, upper=x[ii])$value
    }
    return(rmst)
  }

  #---
  fun_gt <- function(x){
    #--
    fun_surv <- function(w){
      S0    = 1-pweibull(q=w, shape=shape0, scale=scale0)
      S1    = 1-pweibull(q=w, shape=shape1, scale=scale1)
      S_bar = p0*S0 + p1*S1
      return(S_bar)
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

  #---
  fun_dH <- function(x){
    #---
    fun_cumhaz <- function(w){
      S0    = 1-pweibull(q=w, shape=shape0, scale=scale0)
      S1    = 1-pweibull(q=w, shape=shape1, scale=scale1)
      S_bar = p0*S0 + p1*S1

      cumhaz  = -log(S_bar)
      return(cumhaz)
    }
    #---
    dH = diff(c(0, fun_cumhaz(x)))
    return(dH)
  }


  #---
  fun_wk_vQ <- function(x){
    F0    = pweibull(q=tau, shape=shape0, scale=scale0)
    F1    = pweibull(q=tau, shape=shape1, scale=scale1)
    F_bar = p0*F0 + p1*F1

    wk_vQ = (1/F_bar - fun_rmst(x)/fun_rmst(tau))^2/fun_gt(x)
    return(wk_vQ)
  }

  #---
  vQ_pool = fun_dH(t_idx)%*%fun_wk_vQ(t_idx)


  #-----------------------------------------------------------
  #--- V(U): variance estimates for W^U (AH: NOT log-transformed)
  #-----------------------------------------------------------
  fun_wk_vU <- function(x){
    F0    = pweibull(q=tau, shape=shape0, scale=scale0)
    F1    = pweibull(q=tau, shape=shape1, scale=scale1)
    F_bar = p0*F0 + p1*F1

    wk_vU = (1/fun_rmst(tau) - F_bar*fun_rmst(x)/fun_rmst(tau)^2)^2/fun_gt(x)
    return(wk_vU)
  }

  #---
  vU_pool = fun_dH(t_idx)%*%fun_wk_vU(t_idx)


  #=======================================
  #----Ratio of AH at tau (theta_tau)
  #=======================================
  theta_tau = fun_ah1(tau)/fun_ah0(tau)

  #---From N to power
  wk_Q    = sqrt(acc_number*log(theta_tau)^2/(1/p0*vQ_pool + 1/p1*vQ_pool))
  power_Q = pnorm(wk_Q-qnorm(1-one_sided_alpha))
  #power_Q

  #========================================
  #----Difference of AH at tau (eta_tau)
  #========================================
  eta_tau = fun_ah1(tau)-fun_ah0(tau)

  #---From N to power
  wk_U    = sqrt(acc_number*eta_tau^2/(1/p0*vU_pool + 1/p1*vU_pool))
  power_U = pnorm(wk_U-qnorm(1-one_sided_alpha))
  #power_U

  #=========================================================
  #---The theoretical numbers for vQ and vU
  #---For monitoring tool 2
  #---These are the variances of the estimators themselves at the planned
  #---sample size (not multiplied by the sample size).
  #=========================================================
  vQ_target = as.vector(vQ_pool/n1 + vQ_pool/n0)
  #1/vQ_target

  vU_target = as.vector(vU_pool/n1 + vU_pool/n0)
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


  #============
  #---Output
  #============
  Z = list()
  Z$vQ_pool      = vQ_pool
  Z$vU_pool      = vU_pool
  Z$log_theta    = log(theta_tau)
  Z$eta          = eta_tau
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

  return(Z)
}
