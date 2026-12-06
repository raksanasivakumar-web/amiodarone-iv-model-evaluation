suppressPackageStartupMessages(library(tidyverse))
set.seed(2026)
dir.create("outputs", showWarnings = FALSE)

n_pat <- 4000          
dt    <- 1/600         
tgrid <- 0.1           

# ---- published models --------------------------------------------------------
# KB  : Korth-Bradley et al. J Clin Pharmacol 1996;36:715-719 (245 patients with
#       refractory VT/VF), two-compartment, all parameters per kg.
#       Intersubject variances (omega^2) 1.52, 0.37, 0.37, 0.44 are treated as the
#       squared coefficient of variation and simulated as mean-preserving lognormal.
# VAD : Vadiei et al. J Clin Pharmacol 1997;37:610-617 (93 healthy and medically stable adults, single 5 mg/kg
#       over 15 min, sampled 76 days), four-compartment. CL and Vc per kg;
#       intersubject CV 41.9% (CL) and 28.8% (Vc).
models <- list(
  KB  = list(type = "2cmt",
             perkg = c(CL = 0.22, V1 = 0.30, V2 = 10.0, Q = 0.71),
             cv    = c(CL = sqrt(1.52), V1 = sqrt(0.37), V2 = sqrt(0.37), Q = sqrt(0.44))),
  VAD = list(type = "4cmt",
             perkg = c(CL = 0.113, V1 = 0.130),
             cv    = c(CL = 0.419, V1 = 0.288),
             k     = c(K12 = 5.69, K21 = 0.483, K13 = 1.26, K31 = 0.048, K14 = 0.776, K41 = 0.0019))
)

# ---- regimens (rates in mg/h; the bolus runs over 0 to tb) ------------------------
regimen <- function(b, tb, break1, break2, r1, r2, r3)
  list(b = b, tb = tb, breaks = c(break1, break2), rates = c(r1, r2, r3))
big <- 1e6
reg_label   <- regimen(150, 10/60, 6 + 10/60, big, 60, 30, 30)   # label: 150 mg/10 min, 1 mg/min x6 h, 0.5 mg/min
reg_delayed <- regimen(150, 10/60, 12 + 10/60, big, 60, 30, 30)  # same, step-down delayed to 12 h (exploratory)
reg_watt    <- regimen(0, 0, 2, big, 175, 50, 50)                # Watt 1986: 175 mg/h x2 h then 50 mg/h
kb_arms <- list(regimen(75, 10/60, 6 + 10/60, big, 30, 15, 15),    # Korth-Bradley trial arms
                regimen(150, 10/60, 6 + 10/60, big, 60, 30, 30),
                regimen(300, 10/60, 6 + 10/60, big, 120, 60, 60))

# ---- helpers ----------------------------------------------------------------------
lnorm_mp <- function(n, cv) { s2 <- log(1 + cv^2); exp(sqrt(s2) * rnorm(n) - s2 / 2) }
trunc_norm <- function(n, m, s, lo, hi) {
  x <- rnorm(n, m, s); bad <- x < lo | x > hi
  while (any(bad)) { x[bad] <- rnorm(sum(bad), m, s); bad <- x < lo | x > hi }
  x
}
draw_patients <- function(model, wt, iiv = TRUE) {
  m <- models[[model]]; n <- length(wt)
  f <- function(nm) if (iiv) lnorm_mp(n, m$cv[[nm]]) else rep(1, n)
  p <- list(wt = wt, CL = m$perkg[["CL"]] * wt * f("CL"), V1 = m$perkg[["V1"]] * wt * f("V1"))
  if (m$type == "2cmt") { p$V2 <- m$perkg[["V2"]] * wt * f("V2"); p$Q <- m$perkg[["Q"]] * wt * f("Q") }
  p
}
rate_at <- function(t, reg) {
  if (t < reg$tb - 1e-9) return(reg$b / reg$tb)
  if (t < reg$breaks[1] - 1e-9) return(reg$rates[1])
  if (t < reg$breaks[2] - 1e-9) return(reg$rates[2])
  reg$rates[3]
}
# Euler integration of all patients at once. Returns the central concentration (mg/L)
# on the output grid (rows = time, columns = patients) and AUC 0 to 24 h.
simulate_conc <- function(model, pat, reg, t_end = 24) {
  m <- models[[model]]; n <- length(pat$wt)
  k10 <- pat$CL / pat$V1
  if (m$type == "2cmt") { k12 <- pat$Q / pat$V1; k21 <- pat$Q / pat$V2; A1 <- numeric(n); A2 <- numeric(n) }
  else { K <- m$k; A1 <- numeric(n); A2 <- numeric(n); A3 <- numeric(n); A4 <- numeric(n) }
  nst <- round(t_end / dt); every <- round(tgrid / dt)
  C <- matrix(0, nst %/% every + 1, n); auc <- numeric(n); c_old <- numeric(n)
  for (i in 0:(nst - 1)) {
    t <- i * dt; R <- rate_at(t, reg)
    if (i %% every == 0) C[i %/% every + 1, ] <- A1 / pat$V1
    if (m$type == "2cmt") {
      d1 <- R - (k10 + k12) * A1 + k21 * A2; d2 <- k12 * A1 - k21 * A2
      A1 <- A1 + d1 * dt; A2 <- A2 + d2 * dt
    } else {
      d1 <- R - (k10 + K[["K12"]] + K[["K13"]] + K[["K14"]]) * A1 + K[["K21"]] * A2 + K[["K31"]] * A3 + K[["K41"]] * A4
      d2 <- K[["K12"]] * A1 - K[["K21"]] * A2; d3 <- K[["K13"]] * A1 - K[["K31"]] * A3; d4 <- K[["K14"]] * A1 - K[["K41"]] * A4
      A1 <- A1 + d1 * dt; A2 <- A2 + d2 * dt; A3 <- A3 + d3 * dt; A4 <- A4 + d4 * dt
    }
    if (t < 24 - 1e-9) { c_new <- A1 / pat$V1; auc <- auc + (c_old + c_new) / 2 * dt; c_old <- c_new }
  }
  C[nrow(C), ] <- A1 / pat$V1
  list(C = C, t = seq(0, t_end, by = tgrid), auc24 = auc)
}
conc_at <- function(s, x) s$C[which.min(abs(s$t - x)), ]

# ---- 0. engine self-check (typical patient, no variability) ----------------------
cat("0. Engine self-check\n")
chk <- function(model, wt, reg, times, t_end) {
  s <- simulate_conc(model, draw_patients(model, wt, iiv = FALSE), reg, t_end = t_end)
  sapply(times, function(x) conc_at(s, x)[1])
}
self <- tibble(
  case = c("KB 78 kg label", "VAD 78 kg label", "KB 68.9 kg Watt", "VAD 68.9 kg Watt"),
  t1 = c(1, 1, 2, 2), t2 = c(6.5, 6.5, 5, 5), t3 = c(24, 24, 48, 48),
  c1 = NA_real_, c2 = NA_real_, c3 = NA_real_)
self[1, 5:7] <- as.list(chk("KB",  78,   reg_label, c(1, 6.5, 24), 24))
self[2, 5:7] <- as.list(chk("VAD", 78,   reg_label, c(1, 6.5, 24), 24))
self[3, 5:7] <- as.list(chk("KB",  68.9, reg_watt,  c(2, 5, 48),   48))
self[4, 5:7] <- as.list(chk("VAD", 68.9, reg_watt,  c(2, 5, 48),   48))
print(self %>% mutate(across(c1:c3, ~ round(.x, 3))))
write_csv(self, "outputs/engine_selfcheck.csv")

# ---- 1. external evaluation A: the Korth-Bradley trial ------------------------------
cat("1. Korth-Bradley trial (3 arms pooled)\n")
obs_trial <- tibble(metric = c("C24 mean", "C24 median", "AUC0-24 mean", "AUC0-24 median"),
                    observed_low  = c(1.5, 1.0, 31.0, 22.6),
                    observed_high = c(2.0, 1.2, 35.6, 26.8))
run_trial <- function(model) {
  per <- n_pat / 3
  res <- map(kb_arms, function(r) {
    wt <- trunc_norm(per, 78, 17, 40, 200)
    s <- simulate_conc(model, draw_patients(model, wt), r)
    tibble(C24 = s$C[nrow(s$C), ], AUC24 = s$auc24)
  }) %>% bind_rows()
  tibble(model = model,
         metric = c("C24 mean", "C24 median", "AUC0-24 mean", "AUC0-24 median"),
         simulated = c(mean(res$C24), median(res$C24), mean(res$AUC24), median(res$AUC24)))
}
trial <- bind_rows(run_trial("KB"), run_trial("VAD")) %>% left_join(obs_trial, by = "metric") %>%
  mutate(within_published_range = simulated >= observed_low & simulated <= observed_high)
print(trial %>% mutate(simulated = round(simulated, 2)))
write_csv(trial, "outputs/validation_trial.csv")

# ---- 2. external evaluation B: Watt 1986 (8 patients, 175 mg/h x2 h, then 50 mg/h) ------
cat("2. Watt 1986\n")
obs_watt <- tibble(time_h = c(0.5, 2, 5, 48), observed_mean = c(1.42, 1.92, 0.97, 1.57))
watt_one <- function(model) {
  wt <- trunc_norm(n_pat, 68.9, 16.8, 45, 91)
  s <- simulate_conc(model, draw_patients(model, wt), reg_watt, t_end = 48)
  sim <- map_dfr(c(0.5, 2, 5, 48), ~ tibble(model = model, time_h = .x,
            simulated_mean = mean(conc_at(s, .x)), simulated_median = median(conc_at(s, .x)),
            pct_below_1 = 100 * mean(conc_at(s, .x) < 1)))
  # probability that at least 3 of 8 patients are below 1.0 mg/L at a given time
  sim %>% mutate(p_at_least_3_of_8_below_1 = 1 - pbinom(2, 8, pct_below_1 / 100))
}
watt <- bind_rows(watt_one("KB"), watt_one("VAD")) %>% left_join(obs_watt, by = "time_h")
print(watt %>% mutate(across(where(is.numeric), ~ round(.x, 2))))
write_csv(watt, "outputs/validation_watt.csv")
# add 12 h for the "at least 3 of 8 between 3 and 16 h" statement
watt12 <- map_dfr(c("KB", "VAD"), function(model) {
  wt <- trunc_norm(n_pat, 68.9, 16.8, 45, 91)
  s <- simulate_conc(model, draw_patients(model, wt), reg_watt, t_end = 24)
  map_dfr(c(3, 5, 8, 12, 16), ~ tibble(model = model, time_h = .x, pct_below_1 = 100 * mean(conc_at(s, .x) < 1)))
})
write_csv(watt12, "outputs/validation_watt_pct_below1_3to16h.csv")

# ---- 3. the labelled regimen and two alternatives, in a virtual ICU population -------
cat("3. Regimen comparison\n")
regs <- list(label = reg_label, delayed_stepdown_12h = reg_delayed, watt_two_step = reg_watt)
ranges <- list(`1.0-2.5` = c(1.0, 2.5), `0.5-2.5` = c(0.5, 2.5))
prof <- list(); attain <- list(); cmp <- list(); strat <- list()
for (model in names(models)) {
  wt <- trunc_norm(n_pat, 78, 17, 40, 200)
  pat <- draw_patients(model, wt)                
  for (rn in names(regs)) {
    s <- simulate_conc(model, pat, regs[[rn]])
    keep <- s$t >= 1                             
    prof[[paste(model, rn)]] <- tibble(model = model, regimen = rn, time_h = s$t,
      p5 = apply(s$C, 1, quantile, 0.05), p25 = apply(s$C, 1, quantile, 0.25), p50 = apply(s$C, 1, median),
      p75 = apply(s$C, 1, quantile, 0.75), p95 = apply(s$C, 1, quantile, 0.95),
      pct_below_1 = 100 * rowMeans(s$C < 1), pct_in_1_2.5 = 100 * rowMeans(s$C >= 1 & s$C <= 2.5),
      pct_above_2.5 = 100 * rowMeans(s$C > 2.5))
    for (rg in names(ranges)) {
      lo <- ranges[[rg]][1]; hi <- ranges[[rg]][2]
      tin <- colMeans(s$C[keep, , drop = FALSE] >= lo & s$C[keep, , drop = FALSE] <= hi)
      cmp[[paste(model, rn, rg)]] <- tibble(model = model, regimen = rn, target_mg_per_L = rg,
        time_in_range_median = median(tin), time_in_range_q25 = quantile(tin, .25), time_in_range_q75 = quantile(tin, .75),
        pct_patients_ever_below_lo = 100 * mean(colSums(s$C[keep, , drop = FALSE] < lo) > 0),
        pct_patients_below_lo_6to24h = 100 * mean(colSums(s$C[s$t >= 6 & s$t <= 24, , drop = FALSE] < lo) > 0),
        pct_patients_ever_above_2.5 = 100 * mean(colSums(s$C[keep, , drop = FALSE] > 2.5) > 0),
        pct_patients_in_range_at_24h = 100 * mean(s$C[nrow(s$C), ] >= lo & s$C[nrow(s$C), ] <= hi))
    }
    if (rn == "label") {
      wcls <- cut(wt, c(0, 60, 80, 100, Inf), labels = c("<60 kg", "60-80 kg", "80-100 kg", ">100 kg"))
      for (w in levels(wcls)) {
        j <- which(wcls == w)
        strat[[paste(model, w)]] <- tibble(model = model, weight_class = w, n = length(j),
          median_C6.5h = median(conc_at(s, 6.5)[j]), median_C24h = median(s$C[nrow(s$C), j]),
          pct_below_1_at_6.5h = 100 * mean(conc_at(s, 6.5)[j] < 1), pct_below_1_at_24h = 100 * mean(s$C[nrow(s$C), j] < 1),
          pct_above_2.5_at_6h = 100 * mean(conc_at(s, 6)[j] > 2.5))
      }
    }
  }
}
profiles <- bind_rows(prof); comparison <- bind_rows(cmp); strata <- bind_rows(strat)
write_csv(profiles, "outputs/profiles.csv")
write_csv(comparison, "outputs/regimen_comparison.csv")
write_csv(strata, "outputs/weight_strata_label.csv")
print(comparison %>% filter(target_mg_per_L == "1.0-2.5") %>% mutate(across(where(is.numeric), ~ round(.x, 2))))
print(strata %>% mutate(across(where(is.numeric), ~ round(.x, 2))))

sink("outputs/sessionInfo_amiodarone.txt"); print(sessionInfo()); sink()

