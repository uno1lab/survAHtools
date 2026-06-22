#====================================================================
# fun-search4diff.R (hidden)
# Objective function used by power2n() to search for the accrual quantity
# whose design power matches a target power. It returns the absolute gap
# between the achieved power and the target power.
#   value  : candidate value for the accrual quantity being searched
#   search : which quantity 'value' refers to ("acc_period" or "acc_rate")
#====================================================================
search4diff <- function(value, search, acc_rate, acc_period, tot_time, tau,
                        shape0, scale0, shape1, scale1, shapeC, scaleC,
                        p1, one_sided_alpha, target_power, measure){

  if(search=="acc_period") acc_period = value
  if(search=="acc_rate")   acc_rate   = value

  wk = n2power(acc_rate=acc_rate, acc_period=acc_period, acc_number=NULL,
               tot_time=tot_time, tau=tau,
               shape0=shape0, scale0=scale0, shape1=shape1, scale1=scale1,
               shapeC=shapeC, scaleC=scaleC, p1=p1, one_sided_alpha=one_sided_alpha)

  achieved = if(measure=="ratio") wk$power_ratio else wk$power_diff
  return(abs(achieved - target_power))
}
