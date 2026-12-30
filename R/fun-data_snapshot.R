#==================================
# fun-data_snapshot.R (hidden)
#==================================
# Note: data is a data frame that must contain the following columns:
#   cal_time_enroll : each subject's enrollment time on the calendar scale (study activation = 0)
#   time_event      : time from enrollment to the event (a large value if no event occurs)
#   time_rand_cens  : time from enrollment to random censoring (a large value if not censored)
#   id              : subject id (carried through to the output)
#   arm             : treatment arm (carried through to the output)
# These columns are derived inside ana_timing() from
# present_data (enrollment_time, study_time, censoring_indicator)
# before data_snapshot() is called.
data_snapshot <- function(data, at){

  D = data
  D$cal_time_event     = D$cal_time_enroll + D$time_event
  D$cal_time_rand_cens = D$cal_time_enroll + D$time_rand_cens
  D$cal_time_obs       = pmin(D$cal_time_event, D$cal_time_rand_cens, at)
  #--- An event that occurs exactly at the snapshot time is counted as an event
  D$status             = as.numeric(D$cal_time_event <= at & D$cal_time_event < D$cal_time_rand_cens)
  D$admin_cens         = as.numeric(D$cal_time_rand_cens > at & D$cal_time_event > at)
  D$time               = D$cal_time_obs - D$cal_time_enroll
  D$enroll_flag        = D$time > 0

  D = D[D$enroll_flag, ]

  #--- Output: one record per enrolled subject as of calendar time 'at'
  Z = data.frame(id=D$id, time=D$time, status=D$status, arm=D$arm,
                 accrual=D$cal_time_enroll, admin_cens=D$admin_cens)
  return(Z)
}
