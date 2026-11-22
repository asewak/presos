# Helpers for the likelihood slides ------------------------------------------
library(ggplot2)
library(data.table)

col_main <- unibeCols::unibeGreenS()
n_NE_T   <- 22
n_NE_C   <- 24
n_E_C    <- 4
b0_hat   <- qlogis(n_E_C / (n_E_C + n_NE_C))   # control-arm MLE of beta_0
opts     <- 0:3                                 # n_E^T options; actual = 0

# log-likelihood l(b0, b1) for given treatment-arm event count (b0 fixed)
ll_fun <- function(b0, b1, nET, pen = FALSE) {
  p0 <- plogis(b0); p1 <- plogis(b0 + b1)
  l <- n_E_C * log(p0) + n_NE_C * log(1 - p0) +
       nET * log(p1) + n_NE_T * log(1 - p1)
  if (pen) {
    X <- rbind(c(1, 0), c(1, 1))               # control, treatment
    w <- c((n_E_C + n_NE_C) * p0 * (1 - p0), (nET + n_NE_T) * p1 * (1 - p1))
    l <- l + 0.5 * log(det(crossprod(X, X * w)))
  }
  l
}
dl_db1 <- function(b1, nET, b0 = b0_hat) {
  p1 <- plogis(b0 + b1)
  nET * (1 - p1) - n_NE_T * p1
}
# profile over b0
prof_fun <- function(b1, nET, pen)
  optimize(function(b0) ll_fun(b0, b1, nET, pen), c(-15, 15), maximum = TRUE)$objective

lab <- function(k) factor(ifelse(k == 0, "n_E^T = 0 (our data)", paste0("n_E^T = ", k)),
                          levels = c("n_E^T = 0 (our data)", paste0("n_E^T = ", 1:3)))
