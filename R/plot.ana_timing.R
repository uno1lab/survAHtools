#' @name plot.ana_timing
#' @aliases plot.ana_timing
#' @title plot.ana_timing
#' @description S3 method for class 'ana_timing'. Plots the monitoring curve as a
#' function of calendar time s: the ratio of the target value to the current
#' value for tools 1 and 2 (V0/V(s)), or the ratio of the current to the target
#' number of events for tool 3 (Y(s)/Y0). The curve is drawn only up to a
#' monitoring cap on calendar time determined from the enrollment status (see
#' Details).
#' @usage \method{plot}{ana_timing}(x, xlab=NULL, ylab=NULL, main=NULL,
#' xlim=NULL, ylim=NULL, col="black", lwd=2,
#' show_ref=TRUE, ref_col="gray40", ref_lty=2, ref_lwd=1,
#' show_planned_tot_time=TRUE, tot_col="gray40", tot_lty=4, tot_lwd=1, ...)
#' @param x Object of class 'ana_timing' to be plotted.
#' @param xlab Label for the x-axis. If \code{NULL}, \code{"Calendar time (days)"}
#' is used. Default is \code{NULL}.
#' @param ylab Label for the y-axis. If \code{NULL}, a tool-specific default is
#' used (\code{"Ratio  V0 / V(s)"} for tools 1 and 2, \code{"Ratio  Y(s) / Y0"}
#' for tool 3). Default is \code{NULL}.
#' @param main Main title. Default is \code{NULL} (no title is drawn). The
#' monitoring tool label is available as \code{x$monitoring_tool_label} if a title
#' is wanted.
#' @param xlim Range of the x-axis. Default is \code{NULL}.
#' @param ylim Range of the y-axis. If \code{NULL}, \code{c(0, 1.2)} is used.
#' Default is \code{NULL}.
#' @param col Color of the monitoring curve. Default is \code{"black"}.
#' @param lwd Line width of the monitoring curve. Default is \code{2}.
#' @param show_ref Logical; if \code{TRUE}, a horizontal reference line is drawn
#' at the target value of 1. Default is \code{TRUE}.
#' @param ref_col Color of the horizontal reference line. Default is
#' \code{"gray40"}.
#' @param ref_lty Line type of the horizontal reference line. Default is
#' \code{2} (dashed).
#' @param ref_lwd Line width of the horizontal reference line. Default is
#' \code{1}.
#' @param show_planned_tot_time Logical; if \code{TRUE}, a vertical reference line
#' marking the originally planned analysis timing (the design-stage total study
#' time, \code{x$planned_tot_time}) is drawn. Default is \code{TRUE}.
#' @param tot_col Color of the vertical originally-planned-analysis-timing line. Default is
#' \code{"gray40"}.
#' @param tot_lty Line type of the vertical originally-planned-analysis-timing line. Default
#' is \code{4} (dot-dash).
#' @param tot_lwd Line width of the vertical originally-planned-analysis-timing line.
#' Default is \code{1}.
#' @param ... Further graphical arguments passed to \code{\link[graphics]{plot}}.
#' @details The monitoring curve is drawn only up to a cap on calendar time,
#' determined from the enrollment status inferred from the present data.
#' Enrollment is considered complete once the number of subjects in the present
#' data has reached the planned sample size (\code{x$enrollment_complete}). If
#' enrollment is complete, the cap is the calendar time of the last enrollment
#' (\code{x$last_enrollment_time}) plus the truncation time tau. If enrollment is
#' still ongoing, the cap is the planned accrual period plus tau, or the latest
#' calendar time on the monitoring curve if that is later.
#'
#' The analysis timing is the first calendar time at which the monitoring ratio
#' reaches 1; if the ratio has not reached 1 by the cap, the analysis is
#' triggered at the cap.
#' @return returns a plot of the monitoring curve for class 'ana_timing'
#' @export
#'
#======================================
# plot.ana_timing (hidden)
#======================================
plot.ana_timing = function(x,
                           xlab = NULL,
                           ylab = NULL,
                           main = NULL,
                           xlim = NULL,
                           ylim = NULL,
                           col = "black",
                           lwd = 2,
                           show_ref = TRUE,
                           ref_col  = "gray40",
                           ref_lty  = 2,
                           ref_lwd  = 1,
                           show_planned_tot_time = TRUE,
                           tot_col = "gray40",
                           tot_lty = 4,
                           tot_lwd = 1,
                           ...){

  #--- Monitoring ratio (reaches 1 when ready for analysis)
  if(x$monitoring_tool == 1 | x$monitoring_tool == 2){
    ratio        = x$vQ_target / x$vQ_present
    default_ylab = "Ratio  V0 / V(s)"
  }else{
    ratio        = x$Y_present / x$Y_target
    default_ylab = "Ratio  Y(s) / Y0"
  }

  #--- Axis labels and title
  if(is.null(xlab)){
    xlab = "Calendar time (days)"
  }
  if(is.null(ylab)){
    ylab = default_ylab
  }
  if(is.null(ylim)){
    ylim = c(0, 1.2)
  }

  #--- Enrollment status and monitoring cap (on calendar time)
  if(x$enrollment_complete){
    #--- Enrollment complete: the cap is the end of accrual (calendar time of
    #--- the last enrollment) plus tau
    cap = x$last_enrollment_time + x$tau
  }else{
    #--- still enrolling: the end of accrual is unknown, so use the planned
    #--- accrual period; the curve is not cut before the current calendar time
    cap = max(x$planned_acc_period + x$tau, max(x$study_time))
  }

  #--- x-axis range: leave about 10% headroom beyond the cap
  if(is.null(xlim)){
    xlim = c(min(x$study_time, na.rm = TRUE), cap * 1.1)
  }

  #--- Draw the monitoring curve only up to the cap (nothing beyond)
  keep = x$study_time <= cap
  plot(x$study_time[keep], ratio[keep], type = "l", col = col, lwd = lwd,
       xlab = xlab, ylab = ylab, main = main, xlim = xlim, ylim = ylim, ...)

  #--- Horizontal reference line at the target value of 1
  if(show_ref){
    abline(h = 1, lty = ref_lty, lwd = ref_lwd, col = ref_col)
  }

  #--- Vertical reference line at the planned analysis timing (tot_time)
  if(show_planned_tot_time & !is.null(x$planned_tot_time)){
    abline(v = x$planned_tot_time, lty = tot_lty, lwd = tot_lwd, col = tot_col)
  }

  invisible(x)
}
NULL
