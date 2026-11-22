library(ggplot2)
library(data.table)
library(unibeCols)

sim1   <- readRDS("firth/sim1.rds")
sim2   <- readRDS("firth/sim2.rds")
params <- readRDS("firth/sim_params.rds")
list2env(params, envir = environment())

# method colours (shared by line and box plots)
col_mle     <- unibeRedS()[2]
col_logistf <- unibeGreenS()[2]
col_brglm2  <- unibeMustardS()[2]

# ── Plotting ──────────────────────────────────────────────────────────────────

make_plots <- function(dt, x_var, x_label, x_breaks, true_beta, log_x = FALSE) {
  # dt <- sim1
  # x_var <- "n"
  # x_label <- ""
  # x_breaks <- n_sizes
  # log_x = TRUE
  x_scale     <- if (log_x) scale_x_log10(breaks = x_breaks) else scale_x_continuous(breaks = x_breaks)
  
  # Plot 1: separation (data) + (MLE and both Firth implementations)
  rates <- dt[, .(
    `MLE`       = mean(mle_nonconv,     na.rm = TRUE),
    `Firth (brglm2)`  = mean(firth_nonconv,   na.rm = TRUE),
    `Firth (logistf)` = mean(logistf_nonconv, na.rm = TRUE)
  ), by = x_var]
  setnames(rates, x_var, "x")

  rates_long <- melt(rates, id.vars = "x",
                     variable.name = "rate_type", value.name = "rate")
  rates_long[, rate_type := factor(rate_type, levels = c(
    "MLE",
    "Firth (brglm2)", "Firth (logistf)"))]

  # note: quasi-complete separation and MLE coincide (see note in qmd)
  p1 <- ggplot(rates_long, aes(x = x, y = rate, colour = rate_type,
                               group = rate_type)) +
    geom_line(linewidth = 0.8) +
    geom_point(size = 2.5) +
    x_scale +
    scale_colour_manual(values = c(
      "MLE"             = col_mle,
      "Firth (brglm2)"  = col_brglm2,
      "Firth (logistf)" = col_logistf
    )) +
    scale_y_continuous(labels = scales::percent_format(accuracy = 1), limits = c(0, 1)) +
    labs(x = x_label, y = "% of simulations", colour = NULL) +
    theme_bw(base_size = 15) +
    theme(legend.position = "right", panel.grid = element_blank(),
          legend.text = element_text(size = 9), legend.key.width = unit(0.8, "lines")) +
    guides(colour = guide_legend(ncol = 1))

  meth_lvls <- c("MLE", "Firth (brglm2)", "Firth (logistf)")
  meth_cols <- c("MLE" = col_mle, "Firth (brglm2)" = col_brglm2, "Firth (logistf)" = col_logistf)

  # Plot 2: bias -- each method restricted to its own converged runs
  est_long <- rbindlist(list(
    dt[mle_nonconv == FALSE,     .(x = get(x_var), estimate = mle_est,     method = "MLE")],
    dt[firth_nonconv == FALSE,   .(x = get(x_var), estimate = firth_est,   method = "Firth (brglm2)")],
    dt[logistf_nonconv == FALSE, .(x = get(x_var), estimate = logistf_est, method = "Firth (logistf)")]
  ))
  est_long[, method := factor(method, levels = meth_lvls)]
  est_long[, bias   := estimate - true_beta]

  p2 <- ggplot(est_long, aes(x = x, y = bias, fill = method,
                              group = interaction(x, method))) +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40") +
    geom_boxplot(outlier.size = 0.8) +
    x_scale +
    scale_fill_manual(values = meth_cols) +
    labs(
      x       = x_label,
      y       = expression("Bias = "~hat(beta) - beta),
      fill    = NULL
    ) +
    theme_bw(base_size = 15) +
    theme(legend.position = "right", panel.grid = element_blank(),
          legend.text = element_text(size = 9), legend.key.width = unit(0.8, "lines"))

  # Plot 3: SE -- each method restricted to its own converged runs
  se_long <- rbindlist(list(
    dt[mle_nonconv == FALSE,     .(x = get(x_var), se = mle_se,     method = "MLE")],
    dt[firth_nonconv == FALSE,   .(x = get(x_var), se = firth_se,   method = "Firth (brglm2)")],
    dt[logistf_nonconv == FALSE, .(x = get(x_var), se = logistf_se, method = "Firth (logistf)")]
  ))
  se_long[, method := factor(method, levels = meth_lvls)]

  p3 <- ggplot(se_long, aes(x = x, y = se, fill = method,
                             group = interaction(x, method))) +
    geom_boxplot(outlier.size = 0.8) +
    x_scale +
    scale_fill_manual(values = meth_cols) +
    labs(
      x       = x_label,
      y       = expression("SE("~hat(beta)~")"),
      fill    = NULL
    ) +
    theme_bw(base_size = 15) +
    theme(legend.position = "right", panel.grid = element_blank(),
          legend.text = element_text(size = 9), legend.key.width = unit(0.8, "lines"))

  list(separation = p1, bias = p2, se = p3)
}

plots1 <- make_plots(sim1, "n",           "Sample size (n)",        n_sizes,           true_beta, log_x = TRUE)
plots2 <- make_plots(sim2, "prevalence",  "Overall prevalence (%)", prevalences * 100, true_beta, log_x = TRUE)
