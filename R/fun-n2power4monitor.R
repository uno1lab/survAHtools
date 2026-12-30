#========================================
# fun-n2power4monitor.R (hidden)
#========================================

n2power4monitor <- function(acc_rate=NULL, acc_period=NULL, acc_number=NULL, tot_time=NULL, tau=NULL, shape0=1, scale0=NULL, shape1=1, scale1=NULL,
                              fitC0=NULL, fitC1=NULL, p1=0.5, one_sided_alpha=0.025){

    #=====================
    #--- Input checks
    #=====================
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
    if(!is.null(acc_rate) & !is.null(acc_period) & is.null(acc_number)){
      acc_type = 1
    }
    if(is.null(acc_rate) & !is.null(acc_period) & !is.null(acc_number)){
      acc_type = 2
    }
    if(!is.null(acc_rate) & is.null(acc_period) & !is.null(acc_number)){
      acc_type = 3
    }
    if(!is.null(acc_rate) & !is.null(acc_period) & !is.null(acc_number)){
      acc_type = 1
    }
    if(is.null(acc_rate) & is.null(acc_period) & is.null(acc_number)){
      stop("Please specify exactly two of the three accrual parameters ('acc_rate', 'acc_period', and 'acc_number').")
    }

    ###--- Derive the remaining accrual quantities ---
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

        #---For monitoring, we use the KM estimates for fun_cens()
        fun_cens <- function(w){
          #---No censoring observed: the censoring survival function is 1
          if(length(summary(fitC0)$time)==0){
            return(rep(1, length(w)))
          }
          tmp = rep(NA, length(w))
          idx = w<max(summary(fitC0)$time)
          tmp[idx]        = summary(fitC0, time=w[idx])$surv
          tmp[idx==FALSE] = min(summary(fitC0)$surv)
        return(tmp)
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

        #---For monitoring, we use the KM estimates for fun_cens()
        fun_cens <- function(w){
          #---No censoring observed: the censoring survival function is 1
          if(length(summary(fitC1)$time)==0){
            return(rep(1, length(w)))
          }
          tmp = rep(NA, length(w))
          idx = w<max(summary(fitC1)$time)
          tmp[idx]        = summary(fitC1, time=w[idx])$surv
          tmp[idx==FALSE] = min(summary(fitC1)$surv)
          return(tmp)
        }

        gt = fun_surv(x)*fun_cens(x)
        return(gt)
      }

    #-----------------------------------------------------------
    #--- V(Q): variance estimates for W^Q (log-transformed)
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
    #--- V(U): variance estimates for W^U (NOT log-transformed)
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
    power_Q

    #========================================
    #----Difference of AH at tau (eta_tau)
    #========================================
    eta_tau = fun_ah1(tau)-fun_ah0(tau)

    #---From N to power
    wk_U    = sqrt(acc_number*eta_tau^2/(1/p0*vU0 + 1/p1*vU1))
    power_U = pnorm(wk_U-qnorm(1-one_sided_alpha))
    power_U

    #--- output ---
    Z = list()
    Z$vQ0          = vQ0
    Z$vQ1          = vQ1
    Z$vU0          = vU0
    Z$vU1          = vU1
    Z$log_theta    = log(theta_tau)
    Z$eta          = eta_tau
    Z$power_ratio  = power_Q
    Z$power_diff   = power_U
    Z$acc_rate     = acc_rate
    Z$acc_period   = acc_period
    Z$acc_number   = acc_number
    Z$tot_time     = tot_time
    Z$tau          = tau

    return(Z)
  }
