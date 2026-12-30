#===============================================================================================
# find_n_events.R (hidden)
# It returns the expected number of events at the planned analysis time point (i.e., tot_time)
#===============================================================================================
find_n_events <- function(acc_rate=NULL, acc_period=NULL, acc_number=NULL,
                          tot_time=NULL, tau=NULL,
                          shape0=1, scale0=NULL, shape1=1, scale1=NULL,
                          shapeC=NULL, scaleC=NULL, p1=0.5){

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

    #=============================================
    #  Calculate the number of events
    #=============================================
    #--- Expected number of events in one arm:
    #---   n * int_0^tau S_C(t) * Pr(entry time <= tot_time - t) dF(t),
    #--- where F is the event-time distribution, S_C is the survival function of
    #--- the random censoring time, and the entry time is uniform on (0, acc_period).
    #--- The integral is taken on the probability scale p = F(t), on which the
    #--- integrand is bounded for any Weibull shape parameters.
    expected_events <- function(n, shape, scale){
      integrand <- function(p){
        tt = qweibull(p, shape=shape, scale=scale)
        #--random censoring
        if(is.null(scaleC)){
          c1 = rep(1, length(tt))
        }else{
          c1 = pweibull(q=tt, shape=shapeC, scale=scaleC, lower.tail=FALSE)
        }
        #--administrative censoring
        c2 = punif(tot_time-tt, 0, acc_period)
        return(c1*c2)
      }
      upper = pweibull(q=tau, shape=shape, scale=scale)
      out   = integrate(integrand, lower=0, upper=upper, subdivisions=1000, rel.tol=1e-8)
      return(n*out$value)
    }

    Y0 = expected_events(n0, shape0, scale0)
    Y1 = expected_events(n1, shape1, scale1)

    #---Output
    Z = list()
    Z$acc_rate     = acc_rate
    Z$acc_period   = acc_period
    Z$acc_number   = acc_number
    Z$tot_time     = tot_time
    Z$tau          = tau
    Z$Y1           = Y1
    Z$Y0           = Y0
    Z$n_events     = Y0 + Y1
    return(Z)
  }

