#############################################################################
# fun-find_accrual.R (hidden)
# Accrual-search helpers used by power2n().
#
# n2power()'s power formula is
#     power = pnorm(sqrt(N * k) - z_alpha),   z_alpha = qnorm(1 - one_sided_alpha),
# where N is the total sample size and k = effect^2 / variance is the
# per-subject information. The effect (log AH ratio or AH difference) and the
# variance enter only through k, and k does NOT depend on N or the accrual rate.
#
#   find_acc_rate()   -- Mode (ii): given acc_period, find the accrual rate.
#       Solved in CLOSED FORM (no search). With acc_period fixed, k is fixed, so
#       the required sample size is
#           N_req = (z_alpha + qnorm(power))^2 / k,
#       and k is recovered from a single reference n2power() run as
#           k = (z_alpha + qnorm(power_ref))^2 / N_ref.
#       Then acc_rate = N_req / acc_period. Only one n2power() call is needed,
#       so this is fast.
#
#   find_acc_period() -- Mode (i): given acc_rate, find the accrual period.
#       Solved NUMERICALLY with optimize() (a search). No closed form exists
#       here, because k depends on acc_period itself: administrative censoring
#       enters the at-risk function G(t) over [0, tau] through
#       punif(tot_time - w, 0, acc_period), so both N = acc_rate * acc_period and
#       the variance change with acc_period and the power equation is implicit.
#       The search calls n2power() many times and can take a few minutes.
#############################################################################

find_acc_period <- function(acc_rate, tot_time, tau,
                            shape0=1, scale0=NULL, shape1=1, scale1=NULL,
                            shapeC=1, scaleC=NULL, p1=0.5, one_sided_alpha=0.025,
                            power, measure="ratio"){

  #--- Feasibility: the design power is largest at acc_period = tot_time
  check1 = n2power(acc_rate=acc_rate, acc_period=tot_time, acc_number=NULL,
                   tot_time=tot_time, tau=tau,
                   shape0=shape0, scale0=scale0, shape1=shape1, scale1=scale1,
                   shapeC=shapeC, scaleC=scaleC, p1=p1, one_sided_alpha=one_sided_alpha)
  max_power = if(measure=="ratio") check1$power_ratio else check1$power_diff

  if(max_power < power){
    stop("The target power is not achievable within 'tot_time' at this 'acc_rate'. Consider a longer 'tot_time' or a higher 'acc_rate'.")
  }

  #--- Search acc_period in (0, tot_time] minimizing |achieved power - target|.
  #--- A tight tolerance is used so the achieved power closely matches the target.
  b1 = optimize(search4diff, lower=0.01, upper=tot_time, tol=1e-7,
                search="acc_period", acc_rate=acc_rate, acc_period=NULL,
                tot_time=tot_time, tau=tau,
                shape0=shape0, scale0=scale0, shape1=shape1, scale1=scale1,
                shapeC=shapeC, scaleC=scaleC, p1=p1, one_sided_alpha=one_sided_alpha,
                target_power=power, measure=measure)

  return(b1$minimum)
}


find_acc_rate <- function(acc_period, tot_time, tau,
                          shape0=1, scale0=NULL, shape1=1, scale1=NULL,
                          shapeC=1, scaleC=NULL, p1=0.5, one_sided_alpha=0.025,
                          power, measure="ratio"){

  z_alpha = qnorm(1 - one_sided_alpha)

  #--- One reference n2power() run at the given acc_period. The accrual rate here
  #--- is arbitrary (the per-subject information k does not depend on it); we pick
  #--- a value giving a reference sample size of about 100.
  ref = n2power(acc_rate=100/acc_period, acc_period=acc_period, acc_number=NULL,
                tot_time=tot_time, tau=tau,
                shape0=shape0, scale0=scale0, shape1=shape1, scale1=scale1,
                shapeC=shapeC, scaleC=scaleC, p1=p1, one_sided_alpha=one_sided_alpha)
  power_ref = if(measure=="ratio") ref$power_ratio else ref$power_diff
  N_ref     = ref$acc_number

  #--- Required sample size for the target power (closed form), then the rate.
  #--- N_req = (z_alpha + qnorm(power))^2 / k, with k = (z_alpha + qnorm(power_ref))^2 / N_ref.
  N_req    = N_ref * ((z_alpha + qnorm(power)) / (z_alpha + qnorm(power_ref)))^2
  acc_rate = N_req / acc_period

  return(acc_rate)
}
