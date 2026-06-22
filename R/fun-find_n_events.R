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
    ngrid     = 1000
    entry.set = seq(0, acc_period, length = ngrid)
    increment = acc_period/ngrid

    #-------------------
    if(!is.null(scaleC)){

     #--- part A (C<tau) ----
      ff_cens <- function(entry, cens=cens, tau=tau, tot_time=tot_time, shape=shape, scale=scale){
        z = pweibull(max(0,min(tot_time-entry, cens, tau)), shape=shape, scale=scale)
        return(as.numeric(z))
      }

     ngrid2     = 1000
     cens.set   = seq(0, tau, length=ngrid2)
     increment2 = tau/ngrid2
     dens1      = dweibull(cens.set, shape=shapeC, scale=scaleC)
     dens0      = dweibull(cens.set, shape=shapeC, scale=scaleC)
     wk.Y1      = rep(NA,ngrid2)
     wk.Y0      = rep(NA,ngrid2)

     for(j in 1:ngrid2){
        cens = cens.set[j]
        out1 = out0 = c()

        for(i in 1:ngrid){
          entry = entry.set[i]
          tmp1  = ff_cens(entry, cens=cens, tau=tau, tot_time=tot_time, shape=shape1, scale=scale1)
          tmp0  = ff_cens(entry, cens=cens, tau=tau, tot_time=tot_time, shape=shape0, scale=scale0)
          out1  = c(out1,tmp1)
          out0  = c(out0,tmp0)
        }

        wk.Y1[j] = sum((out1[-1]+out1[-ngrid])*increment/2)/acc_period*n1
        wk.Y0[j] = sum((out0[-1]+out0[-ngrid])*increment/2)/acc_period*n0
     }

     Y1a = sum((wk.Y1[-1]*dens1[-1]+wk.Y1[-ngrid2]*dens1[-ngrid2])*increment2/2)
     Y0a = sum((wk.Y0[-1]*dens0[-1]+wk.Y0[-ngrid2]*dens0[-ngrid2])*increment2/2)

     #--- part B (>tau) ----
     ff_nocens <- function(entry, tau=tau, tot_time=tot_time, shape=shape, scale=scale){
        z = pweibull(max(0, min(tot_time-entry, tau)), shape=shape, scale=scale)
        return(as.numeric(z))
      }

     out1 = out0 = c()
     for(i in 1:ngrid){
        entry = entry.set[i]
        tmp1  = ff_nocens(entry,tau=tau, tot_time=tot_time, shape=shape1, scale=scale1)
        tmp0  = ff_nocens(entry,tau=tau, tot_time=tot_time, shape=shape0, scale=scale0)
        out1  = c(out1,tmp1)
        out0  = c(out0,tmp0)
      }

      Y1b = sum((out1[-1]+out1[-ngrid])*increment/2)/acc_period*n1
      Y0b = sum((out0[-1]+out0[-ngrid])*increment/2)/acc_period*n0

      Y1  = Y1a + Y1b * (1-pweibull(tau, shape=shapeC, scale=scaleC))
      Y0  = Y0a + Y0b * (1-pweibull(tau, shape=shapeC, scale=scaleC))
    }

    #---
    if(is.null(scaleC)){
      ff_nocens <- function(entry, tau=tau, tot_time=tot_time, shape=shape, scale=scale){
        z = pweibull(max(0, min(tot_time-entry, tau)), shape=shape, scale=scale)
        return(as.numeric(z))
      }

      out1 = out0 = c()
      for(i in 1:ngrid){
        entry = entry.set[i]
        tmp1  = ff_nocens(entry,tau=tau, tot_time=tot_time, shape=shape1, scale=scale1)
        tmp0  = ff_nocens(entry,tau=tau, tot_time=tot_time, shape=shape0, scale=scale0)
        out1  = c(out1,tmp1)
        out0  = c(out0,tmp0)
      }

      Y1 = sum((out1[-1]+out1[-ngrid])*increment/2)/acc_period*n1
      Y0 = sum((out0[-1]+out0[-ngrid])*increment/2)/acc_period*n0
    }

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

