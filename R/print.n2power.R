#' @name print.n2power
#' @aliases print.n2power
#' @title print.n2power
#' @description S3 method for class 'n2power'
#' @usage \method{print}{n2power}(x, digits=3, ...)
#' @param x Object to be printed.
#' @param digits Integer indicating the number of decimal places. Default is \code{3}.
#' @param ... Further arguments ignored in this function.
#' @return returns summary output for class 'n2power'
#' @export
#'
#======================================
# print.n2power (hidden)
#======================================
print.n2power=function(x, digits=3,...){

  #---
  cat("Tau:", x$tau, "\n")

  #---
  cat("\n\n")

  prmatrix(round(x$result1, digits=digits))

  #---
  cat("\n\n")

  prmatrix(round(x$result2, digits=digits))

  invisible(x)
}
NULL
