## ----include = FALSE----------------------------------------------------------
knitr::opts_chunk$set(
  collapse = TRUE,
  comment = "#>"
)
has_data <- nzchar(system.file("extdata", "getMGM_examples.RData", package = "nlpsem"))
knitr::opts_chunk$set(eval = has_data)
# The guide explains the saved-fit advisory below. Match the warning condition before knitr wraps it.
if (has_data) local({
  sys.source(system.file("examples", "saved-fit-warnings.R", package = "nlpsem"), envir = environment())
  evaluate_chunk <- knitr::knit_hooks$get("evaluate")
  knitr::knit_hooks$set(evaluate = function(...) Filter(Negate(is_saved_fit_advisory), evaluate_chunk(...)))
})

## ----message = FALSE----------------------------------------------------------
library(nlpsem)
mxOption(model = NULL, key = "Default optimizer", "CSOLNP", reset = FALSE)

## ----message = FALSE----------------------------------------------------------
load(system.file("extdata", "getMGM_examples.RData", package = "nlpsem"))

## ----message = FALSE, eval = FALSE--------------------------------------------
# # Load ECLS-K (2011) data
# data("RMS_dat")
# RMS_dat0 <- RMS_dat
# # Re-baseline the data so that the estimated initial status is for the
# # starting point of the study
# baseT <- RMS_dat0$T1
# RMS_dat0$T1 <- RMS_dat0$T1 - baseT
# RMS_dat0$T2 <- RMS_dat0$T2 - baseT
# RMS_dat0$T3 <- RMS_dat0$T3 - baseT
# RMS_dat0$T4 <- RMS_dat0$T4 - baseT
# RMS_dat0$T5 <- RMS_dat0$T5 - baseT
# RMS_dat0$T6 <- RMS_dat0$T6 - baseT
# RMS_dat0$T7 <- RMS_dat0$T7 - baseT
# RMS_dat0$T8 <- RMS_dat0$T8 - baseT
# RMS_dat0$T9 <- RMS_dat0$T9 - baseT
# xstarts <- mean(baseT)

## ----message = FALSE, eval = FALSE--------------------------------------------
# RM_PLGCM.r <- getMGM(
#   dat = RMS_dat0, t_var = c("T", "T"), y_var = c("R", "M"), curveFun = "BLS",
#   intrinsic = FALSE, records = list(1:9, 1:9), y_model = "LGCM",
#   tries = 10, paramOut = TRUE
#   )

## ----fig.alt = c("Reading mean trajectory over months from a bivariate bilinear spline growth model with fixed knots, comparing the fitted mean and smoothed observed mean with pointwise 95 percent confidence limits.", "Mathematics mean trajectory over months from a bivariate bilinear spline growth model with fixed knots, comparing the fitted mean and smoothed observed mean with pointwise 95 percent confidence limits.")----
Figure1 <- getFigure(
  model = RM_PLGCM.r@mxOutput, sub_Model = "MGM", y_var = c("R", "M"), curveFun = "BLS", 
  y_model = "LGCM", t_var = c("T", "T"), records = list(1:9, 1:9), xstarts = xstarts, 
  xlab = "Month", outcome = c("Reading", "Mathematics")
)
show(Figure1)

## ----message = FALSE, eval = FALSE--------------------------------------------
# RM_PLGCM.f <- getMGM(
#   dat = RMS_dat0, t_var = c("T", "T"), y_var = c("R", "M"), curveFun = "BLS",
#   intrinsic = TRUE, records = list(1:9, 1:9), y_model = "LGCM",
#   tries = 10, paramOut = TRUE
#   )

## ----fig.alt = c("Reading mean trajectory over months from a bivariate bilinear spline growth model with random knots, comparing the fitted mean and smoothed observed mean with pointwise 95 percent confidence limits.", "Mathematics mean trajectory over months from a bivariate bilinear spline growth model with random knots, comparing the fitted mean and smoothed observed mean with pointwise 95 percent confidence limits.")----
Figure2 <- getFigure(
  model = RM_PLGCM.f@mxOutput, sub_Model = "MGM", y_var = c("R", "M"), curveFun = "BLS", 
  y_model = "LGCM", t_var = c("T", "T"), records = list(1:9, 1:9), xstarts = xstarts, 
  xlab = "Month", outcome = c("Reading", "Mathematics")
)
show(Figure2)

