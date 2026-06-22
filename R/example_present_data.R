#' @name example_present_data
#' @aliases example_present_data
#' @docType data
#' @title Example Present Data for Monitoring the Timing of the Analysis
#' @description A simulated blinded interim dataset used to illustrate
#' \code{\link{ana_timing}}.
#' @usage data(example_present_data)
#' @details This is a simulated dataset representing a blinded interim snapshot of
#' a hypothetical, ongoing randomized clinical trial. It consists of 300 subjects; the
#' treatment assignment is masked, so no treatment-arm variable is included. The
#' data are used to demonstrate how \code{\link{ana_timing}} assesses whether
#' enough information has accumulated to trigger the final analysis. All times are
#' recorded in days.
#' @source Simulated data following the illustrative setting in
#' Horiguchi M, Tian L, Hattori S, Uno H. Design and Analysis of Randomized
#' Clinical Trials With Average Hazard: Practical Guidance and Tools for
#' Implementation. Statistics in Medicine. 2026;45:e70624.
#' \doi{10.1002/sim.70624}
#' @format A data frame with 300 rows and 3 columns:
#' \describe{
#'   \item{enrollment_time}{each subject's enrollment time, measured from study
#'   activation (time 0) (the time unit is day)}
#'   \item{study_time}{the time from enrollment to either the event occurrence or
#'   censoring, including administrative censoring (the time unit is day)}
#'   \item{censoring_indicator}{the censoring indicator (0=event observed,
#'   1=censored)}
#' }
"example_present_data"
