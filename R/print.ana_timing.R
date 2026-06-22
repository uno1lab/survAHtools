#' @name print.ana_timing
#' @aliases print.ana_timing
#' @title print.ana_timing
#' @description S3 method for class 'ana_timing'
#' @usage \method{print}{ana_timing}(x, digits=3, ...)
#' @param x Object to be printed.
#' @param digits Integer indicating the number of decimal places. Default is \code{3}.
#' @param ... Further arguments ignored in this function.
#' @return returns summary output for class 'ana_timing'
#' @export
#'
#======================================
# print.ana_timing (hidden)
#======================================
print.ana_timing=function(x, digits=3,...){

  #--- Wrap the (possibly long) monitoring tool label to the output width
  cat(strwrap(x$monitoring_tool_label), sep = "\n")

  #---
  cat("\n\n")

  prmatrix(round(x$result, digits=digits))

  invisible(x)
}
NULL
