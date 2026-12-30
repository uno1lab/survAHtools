#' @name ana_timing
#' @aliases ana_timing
#' @title Identifying the Timing of the Analysis
#' @description Evaluates whether enough information has accumulated to trigger
#' the final analysis of an average hazard (AH)-based randomized clinical trial.
#' Using the original (design-stage) parameters together with the current
#' blinded trial data, it computes a monitoring curve as a function of calendar
#' time s (from s = (tau + 1) up to the present) for one of three timing
#' tools, and compares the current value against its target.
#' @details \code{monitoring_tool} selects one of the three timing tools proposed
#' in Horiguchi et al. (2026). Each corresponds to a subsection of Section 3
#' ("Practical Tools to Determine the Timing of Analysis for the AH Comparison"):
#' \itemize{
#'   \item \code{monitoring_tool = 1}: Variance Monitoring Using Design-Stage
#'     Survival Specifications (Tool xi1; Section 3.1), which anchors the
#'     monitored information to the design-stage survival specifications.
#'   \item \code{monitoring_tool = 2}: Variance Monitoring Using Pooled
#'     Kaplan-Meier Estimates Under Blinding (Tool xi2; Section 3.2), which uses
#'     the pooled Kaplan-Meier estimator from the interim blinded data to adapt
#'     to the realized survival experience while preserving blinding.
#'   \item \code{monitoring_tool = 3}: Conventional Number of Events Monitoring
#'     Approach (Tool xi3; Section 3.3), which monitors the observed number of
#'     events.
#' }
#' For tools 1 and 2 the criterion is the ratio of the target variance V0 to the
#' current variance V(s); for tool 3 it is the ratio of the observed to the
#' target number of events. A ratio reaching 1 indicates that the data are ready
#' for the final analysis. The analysis timing is the first calendar time at
#' which this ratio reaches 1, or a monitoring cap if it has not reached 1 by
#' then. Enrollment is considered complete once the number of subjects in the
#' present data has reached the planned sample size. While enrollment is ongoing,
#' the monitoring cap is the larger of the planned accrual period plus tau and the
#' latest calendar time on the monitoring curve. Once enrollment is complete, the
#' cap is the calendar time of the last enrollment plus tau. A \code{plot}
#' method is available to display the monitoring curve. The design-stage
#' parameters \code{tau}, \code{shape0}, \code{scale0}, \code{shape1},
#' \code{scale1}, \code{shapeC}, \code{scaleC}, \code{p1}, and
#' \code{one_sided_alpha} have the same meaning as in \code{\link{n2power}},
#' although here the time-scaled quantities are expressed in days (see below),
#' whereas \code{\link{n2power}} is unit-agnostic. See Horiguchi et al. (2026) for
#' details of each tool.
#'
#' \strong{Time unit:} time-related inputs are assumed to be in \strong{days}
#' (\code{enrollment_time}, \code{study_time}, \code{tau},
#' \code{planned_tot_time}, \code{planned_acc_period}, and the Weibull scale
#' parameters \code{scale0}, \code{scale1}, and \code{scaleC}; with
#' \code{planned_acc_rate} as subjects per day), since the monitoring curve
#' advances in unit (one-day) steps.
#' @author Hajime Uno, Miki Horiguchi
#' @references
#' Horiguchi M, Tian L, Hattori S, Uno H. (2026) Statistics in Medicine,
#' 45:e70624. \doi{10.1002/sim.70624}
#' @usage ana_timing(present_data=NULL,
#' planned_acc_rate=NULL, planned_acc_period=NULL, planned_acc_number=NULL,
#' planned_tot_time=NULL, tau=NULL,
#' shape0=1, scale0=NULL,
#' shape1=1, scale1=NULL,
#' shapeC=1, scaleC=NULL,
#' p1=0.5,
#' one_sided_alpha=0.025,
#' monitoring_tool=1)
#' @param present_data A data frame with one record per subject containing the
#' variables \code{enrollment_time}, \code{study_time}, and
#' \code{censoring_indicator} (see \code{\link{example_present_data}}).
#' \code{enrollment_time} is the subject's enrollment time (day), with the study
#' activation time set to 0; \code{study_time} is the time from enrollment to
#' either the event occurrence or censoring, including administrative censoring
#' (day); \code{censoring_indicator} is 0 if the event was observed and 1 if the
#' observation was censored. Provide \code{enrollment_time} and \code{study_time}
#' in \strong{days}, since the monitoring curve advances in unit (one-day) steps.
#' Default is \code{NULL}.
#' @param planned_acc_rate Accrual rate (the number of subjects enrolled per day)
#' assumed at the design stage. Specify \strong{exactly two} of the three planned
#' accrual parameters \code{planned_acc_rate}, \code{planned_acc_period}, and
#' \code{planned_acc_number}; the remaining one is derived automatically. The
#' three valid combinations are: \code{planned_acc_rate} +
#' \code{planned_acc_period} (derives \code{planned_acc_number});
#' \code{planned_acc_period} + \code{planned_acc_number} (derives
#' \code{planned_acc_rate}); or \code{planned_acc_rate} + \code{planned_acc_number}
#' (derives \code{planned_acc_period}). Default is \code{NULL}.
#' @param planned_acc_period Accrual period (in days) assumed at the design stage.
#' One of the three planned accrual parameters; specify exactly two of
#' \code{planned_acc_rate}, \code{planned_acc_period}, and
#' \code{planned_acc_number} (see \code{planned_acc_rate}). Default is \code{NULL}.
#' @param planned_acc_number Total accrual number (sample size) assumed at the
#' design stage. One of the three planned accrual parameters; specify exactly two
#' of \code{planned_acc_rate}, \code{planned_acc_period}, and
#' \code{planned_acc_number} (see \code{planned_acc_rate}). Default is \code{NULL}.
#' @param planned_tot_time Total study time (in days) assumed at the design stage.
#' Default is \code{NULL}.
#' @param tau The truncation time (in days) used to calculate the average
#' hazard, as specified at the design stage. Default is \code{NULL}.
#' @param shape0 Shape parameter of the Weibull event-time distribution in the
#' control group (Group 0), assumed at the design stage. \code{shape0 = 1}
#' corresponds to an exponential distribution. Default is \code{1}.
#' @param scale0 Scale parameter of the Weibull event-time distribution in the
#' control group, assumed at the design stage. For an exponential distribution
#' with rate lambda0, set \code{scale0 = 1/lambda0}. Default is \code{NULL}.
#' @param shape1 Shape parameter of the Weibull event-time distribution in the
#' treatment group (Group 1), assumed at the design stage. \code{shape1 = 1}
#' corresponds to an exponential distribution. Default is \code{1}.
#' @param scale1 Scale parameter of the Weibull event-time distribution in the
#' treatment group, assumed at the design stage. For an exponential distribution
#' with rate lambda1, set \code{scale1 = 1/lambda1}. Default is \code{NULL}.
#' @param shapeC Shape parameter of the Weibull distribution for random
#' censoring, assumed at the design stage. \code{shapeC = 1} corresponds to
#' exponential censoring. Default is \code{1}.
#' @param scaleC Scale parameter of the Weibull random censoring distribution,
#' assumed at the design stage. For an exponential dropout with rate lambdaD,
#' set \code{scaleC = 1/lambdaD}. Set \code{scaleC = NULL} (the default) to
#' assume no random censoring (only administrative censoring is applied). Default
#' is \code{NULL}.
#' @param p1 Allocation rate (the proportion of subjects assigned to the
#' treatment group (Group 1)), assumed at the design stage. Must be between 0 and
#' 1; \code{p1 = 0.5} gives balanced allocation. Default is \code{0.5}.
#' @param one_sided_alpha One-sided type I error rate, assumed at the design
#' stage. Default is \code{0.025}.
#' @param monitoring_tool Integer selecting the timing tool: \code{1} for the
#' variance monitoring approach xi1, \code{2} for the variance monitoring
#' approach xi2, or \code{3} for the conventional event-count monitoring
#' approach xi3. See Details for a description of each tool. Default is
#' \code{1}.
#' @return an object of class \code{ana_timing}, a list containing:
#' \item{result}{A matrix summarizing the target and current values and their
#' ratio. For tools 1 and 2: the target variance V0, the current variance
#' V(s), and the ratio V0/V(s). For tool 3: the target number of events Y0, the
#' current number of events Y(s), and the ratio Y(s)/Y0.}
#' \item{monitoring_tool, monitoring_tool_label}{The selected timing tool and its
#' descriptive label.}
#' \item{planned_tot_time}{The design-stage total study time (the originally
#' planned analysis timing).}
#' \item{planned_acc_period, tau}{The planned accrual period and the truncation
#' time, used by the \code{plot} method to determine the monitoring cap.}
#' \item{actual_acc_period}{The actual accrual period observed in the present
#' data, i.e., the difference between the last and first enrollment times.}
#' \item{enrollment_complete}{Logical; \code{TRUE} if the number of subjects in
#' the present data has reached the planned sample size, and \code{FALSE}
#' otherwise.}
#' \item{last_enrollment_time}{The calendar time of the last enrollment in the
#' present data.}
#' \item{study_time}{Vector of calendar times s at which the monitoring
#' curve is evaluated, starting at s = tau + 1 (the average hazard over the
#' window from 0 to tau cannot be evaluated until at least one subject has been
#' followed through tau).}
#' \item{vQ_target, vU_target, Y_target}{Target variance (AH ratio), target
#' variance (AH difference), and target number of events.}
#' \item{vQ_present, vU_present, Y_present}{The corresponding current values
#' evaluated over \code{study_time}. For monitoring tools 1 and 2, values are
#' reported only when the maximum observed follow-up exceeds tau; otherwise,
#' \code{NA} is returned. For monitoring tool 2, \code{NA} is also returned when
#' no event has been observed by tau.}
#' @examples
#' \donttest{
#' #======================================================
#' # Example present data and design-stage parameters
#' # (in this example, all time-related quantities such as
#' #  study_time, planned_tot_time, planned_acc_period, and
#' #  tau are expressed in days)
#' #======================================================
#' #--- Present data (blinded interim data)
#' present_data = example_present_data
#' head(present_data)
#' dim(present_data)
#'
#' #--- Design-stage parameters
#' planned_acc_rate   = 1
#' planned_acc_period = 300
#' planned_acc_number = NULL
#' planned_tot_time   = 400
#' tau    = 200
#' shape0 = 1
#' scale0 = 240
#' shape1 = 1
#' scale1 = 400
#' shapeC = 1
#' scaleC = 1898.244
#' p1     = 0.5
#' one_sided_alpha = 0.025
#'
#' #====================================================================
#' # Identifying analysis timing based on monitoring tool 1 (xi1).
#' #====================================================================
#' aa = ana_timing(present_data,
#' planned_acc_rate, planned_acc_period, planned_acc_number,
#' planned_tot_time, tau,
#' shape0, scale0, shape1, scale1, shapeC, scaleC,
#' p1=p1, one_sided_alpha=one_sided_alpha, monitoring_tool=1)
#' print(aa)
#' plot(aa)
#'
#' #====================================================================
#' # Identifying analysis timing based on monitoring tool 2 (xi2).
#' #====================================================================
#' bb = ana_timing(present_data,
#' planned_acc_rate, planned_acc_period, planned_acc_number,
#' planned_tot_time, tau,
#' shape0, scale0, shape1, scale1, shapeC, scaleC,
#' p1=p1, one_sided_alpha=one_sided_alpha, monitoring_tool=2)
#' print(bb)
#' plot(bb)
#'
#' #====================================================================
#' # Identifying analysis timing based on monitoring tool 3 (xi3).
#' #====================================================================
#' cc = ana_timing(present_data,
#' planned_acc_rate, planned_acc_period, planned_acc_number,
#' planned_tot_time, tau,
#' shape0, scale0, shape1, scale1, shapeC, scaleC,
#' p1=p1, one_sided_alpha=one_sided_alpha, monitoring_tool=3)
#' print(cc)
#' plot(cc)
#' }
#'@export
ana_timing <- function(present_data=NULL,
                       planned_acc_rate=NULL, planned_acc_period=NULL,
                       planned_acc_number=NULL,
                       planned_tot_time=NULL, tau=NULL,
                       shape0=1, scale0=NULL,
                       shape1=1, scale1=NULL,
                       shapeC=1, scaleC=NULL,
                       p1=0.5,
                       one_sided_alpha=0.025,
                       monitoring_tool=1){

  #=====================
  #--- Input checks
  #=====================
  if(is.null(present_data)){
    stop("'present_data' must be specified.")
  }
  if(!is.data.frame(present_data)){
    stop("'present_data' must be a data frame.")
  }
  required_cols = c("enrollment_time", "study_time", "censoring_indicator")
  if(!all(required_cols %in% names(present_data))){
    stop("'present_data' must contain the columns 'enrollment_time', 'study_time', and 'censoring_indicator'.")
  }
  if(any(present_data$study_time < 0)){
    stop("'study_time' in 'present_data' must not be negative.")
  }
  if(any(present_data$study_time == 0 & present_data$censoring_indicator == 0)){
    stop("An event at 'study_time' = 0 is not allowed in 'present_data'.")
  }
  if(is.null(tau)){
    stop("'tau' must be specified.")
  }
  if(!(monitoring_tool %in% c(1, 2, 3))){
    stop("'monitoring_tool' must be 1, 2, or 3.")
  }
  if(p1 <= 0 | p1 >= 1){
    stop("'p1' (the proportion of patients allocated to the treatment arm) must be between 0 and 1.")
  }
  if(one_sided_alpha <= 0 | one_sided_alpha >= 1){
    stop("'one_sided_alpha' (the one-sided type I error rate) must be between 0 and 1.")
  }

  #---Initial check
  initial_check = max(present_data$study_time)>=tau
  if(initial_check==FALSE){
    stop("The maximum study time must be greater than or equal to tau.")
  }else{

    #-------------------
    # Planned
    #-------------------
    if(monitoring_tool==1|monitoring_tool==3){
      #---Calculate targeted values (vQ and events) based on param_expect
      ss = n2power(acc_rate=planned_acc_rate, acc_period=planned_acc_period, acc_number=planned_acc_number,
                   tot_time=planned_tot_time, tau=tau,
                   shape0=shape0, scale0=scale0, shape1=shape1, scale1=scale1,
                   shapeC=shapeC, scaleC=scaleC, p1=p1, one_sided_alpha=one_sided_alpha)

    }

    if(monitoring_tool==2){
      #---Target pooled variance is calculated
      ss = n2power_pooled_var(acc_rate=planned_acc_rate, acc_period=planned_acc_period, acc_number=planned_acc_number,
                              tot_time=planned_tot_time, tau=tau,
                              shape0=shape0, scale0=scale0, shape1=shape1, scale1=scale1,
                              shapeC=shapeC, scaleC=scaleC, p1=p1, one_sided_alpha=one_sided_alpha)
    }


    #--Target variances (vQ_target (ratio) and vU_target (diff) for AH);
    #--carried on the n2power()/n2power_pooled_var() object as attributes
    vQ_target = attr(ss, "vQ_target")
    vU_target = attr(ss, "vU_target")

    #--Target number of events (Y0)
    Y_target  = attr(ss, "event_target")


    #--------------------
    # Observed data
    # Create variables needed to run the snapshot() function
    #--------------------
    present_data$cal_time_enroll = present_data$enrollment_time
    present_data$time_event      = ifelse(present_data$censoring_indicator==0, present_data$study_time, max(present_data$study_time)+9999999)
    present_data$time_rand_cens  = ifelse(present_data$censoring_indicator==1, present_data$study_time, max(present_data$study_time)+9999999)
    present_data$id              = rep(NA, nrow(present_data))
    present_data$arm             = rep(NA, nrow(present_data))

    #---
    #--- The monitoring curve is evaluated on whole days, from day tau+1 to the
    #--- latest calendar time in the present data (no time point in the future)
    x_start = tau+1
    x_end   = max(present_data$enrollment_time + present_data$study_time)
    if(x_end < x_start){
      stop("The latest calendar time in 'present_data' must be at least tau + 1.")
    }
    x_range = x_start:x_end
    out_vQ  = out_vU = out_Y = rep(99999, length(x_range))

    #---
    j=0
    for(ii in x_range){
      j=j+1
      D = data_snapshot(data=present_data, at=ii)

      #---Initial tau check: tools 1 and 2 are evaluated only when the longest
      #---follow-up exceeds tau
      if(max(D$time)<=tau){
        if(monitoring_tool==1){
          monitoring_tool_label = "Variance Monitoring Using Design-Stage Survival Specifications"
        }
        if(monitoring_tool==2){
          monitoring_tool_label = "Variance Monitoring Using Pooled Kaplan-Meier Estimates Under Blinding"
        }
        out_vQ[j] = NA
        out_vU[j] = NA
      }else{

        #---
        nn = nrow(D)
        n1 = round(nn*p1)
        n0 = nn - n1

        #----
        if(monitoring_tool==1){
          #==============================================
          #--- Monitoring tool 1: only \hat{G}
          #==============================================
          monitoring_tool_label = "Variance Monitoring Using Design-Stage Survival Specifications"
          fitC = survfit(Surv(time, 1-status)~1, D)
          #plot(fitC)
          #names(summary(fitC))

          ss_mon1 = n2power4monitor(acc_rate=planned_acc_rate, acc_period=planned_acc_period, acc_number=planned_acc_number, tot_time=planned_tot_time,
                                    tau=tau, shape0=shape0, scale0=scale0, shape1=shape1, scale1=scale1,
                                    fitC0=fitC, fitC1=fitC, p1=p1, one_sided_alpha=one_sided_alpha)

          #---Variance of the estimator itself for the subjects enrolled by this
          #---calendar time (not multiplied by the sample size)
          vQ_mon1 = as.vector(ss_mon1$vQ1/n1 + ss_mon1$vQ0/n0)
          vU_mon1 = as.vector(ss_mon1$vU1/n1 + ss_mon1$vU0/n0)

          out_vQ[j] = vQ_mon1
          out_vU[j] = vU_mon1
        }

        #---
        if(monitoring_tool==2){
          #=================================================================
          #--- Monitoring tool 2: \hat{G}, \hat{S}, \hat{F}, \hat{Lambda}
          #=================================================================
          monitoring_tool_label = "Variance Monitoring Using Pooled Kaplan-Meier Estimates Under Blinding"
          #---No event by tau: the variance cannot be evaluated
          if(sum(D$status==1 & D$time<=tau)==0){
            out_vQ[j] = NA
            out_vU[j] = NA
          }else{
            ss_mon2  = ah1(time=D$time, status=D$status, tau=tau, conf.int=(1-one_sided_alpha*2))
            #---Variance of the estimator itself for the subjects enrolled by this
            #---calendar time (not multiplied by the sample size)
            vQ_mon2  = ss_mon2$v_Q/n1 + ss_mon2$v_Q/n0
            vU_mon2  = ss_mon2$v_U/n1 + ss_mon2$v_U/n0

            out_vQ[j] = vQ_mon2
            out_vU[j] = vU_mon2
          }
        }
      }

      #---
      if(monitoring_tool==3){
        #=========================================================
        #--- Monitoring tool 3: The number of events until tau
        #=========================================================
        monitoring_tool_label = "Conventional Number of Events Monitoring Approach"
        out_Y[j] = sum(D[D$time<=tau,]$status)
      }

    }

    #---
    if(monitoring_tool==1|monitoring_tool==2){
      study_time = x_range
      vQ_target  = vQ_target
      vU_target  = vU_target
      Y_target   = NA
      Y_present  = NA
      vQ_present = out_vQ
      vU_present = out_vU

      #---
      out_result     = matrix(NA, nrow=3, ncol=1)
      out_result[,1] = c(vQ_target, out_vQ[study_time==max(study_time)], vQ_target/out_vQ[study_time==max(study_time)])
      rownames(out_result)    = c("Target variance [V0]", "Current variance [V(s)]", "Ratio [V0/V(s)]")
      colnames(out_result)    = c("Est.")
    }
    if(monitoring_tool==3){
      study_time = x_range
      vQ_target  = NA
      vU_target  = NA
      Y_target   = Y_target
      Y_present  = out_Y
      vQ_present = NA
      vU_present = NA

      #---
      out_result     = matrix(NA, nrow=3, ncol=1)
      out_result[,1] = c(Y_target, out_Y[study_time==max(study_time)], out_Y[study_time==max(study_time)]/Y_target)
      rownames(out_result) = c("Target number of events [Y0]", "Current number of events [Y(s)]", "Ratio [Y(s)/Y0]")
      colnames(out_result) = c("Est.")
    }

    #--- Planned accrual period (use the input if given, else the derived value)
    if(!is.null(planned_acc_period)){
      planned_acc_period_val = planned_acc_period
    }else{
      planned_acc_period_val = ss$acc_period
    }

    #--- Actual accrual period: (last entry) - (first entry) in the present data
    actual_acc_period = max(present_data$enrollment_time) - min(present_data$enrollment_time)

    #--- Enrollment is complete once the planned sample size has been enrolled
    enrollment_complete  = nrow(present_data) >= ss$acc_number

    #--- Calendar time of the last enrollment in the present data
    last_enrollment_time = max(present_data$enrollment_time)

    #----------------
    # Output
    #----------------
    Z = list()
    Z$result                = out_result
    Z$monitoring_tool       = monitoring_tool
    Z$monitoring_tool_label = paste0("Monitoring tool ", monitoring_tool, ": ", monitoring_tool_label)
    Z$planned_tot_time      = planned_tot_time
    Z$planned_acc_period    = planned_acc_period_val
    Z$actual_acc_period     = actual_acc_period
    Z$enrollment_complete   = enrollment_complete
    Z$last_enrollment_time  = last_enrollment_time
    Z$tau                   = tau
    Z$vQ_target             = vQ_target
    Z$vU_target             = vU_target
    Z$Y_target              = Y_target
    Z$study_time            = study_time
    Z$vQ_present            = vQ_present
    Z$vU_present            = vU_present
    Z$Y_present             = Y_present

    class(Z) = "ana_timing"
    return(Z)
  }

}
