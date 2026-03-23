## -----------------------------------------------------------------------------
# Install once if needed:
# install.packages(c("dplyr", "tidyr", "purrr", "ggplot2", "tibble", "MASS", "lavaan", "glue", "naniar", "lme4", "QCA", "gt"))

check_packages <- function(pkgs, auto_install = FALSE, repos = "https://cloud.r-project.org") {
  missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing) > 0) {
    message("Missing package(s): ", paste(missing, collapse = ", "))
    if (auto_install) {
      install.packages(missing, repos = repos)
      missing <- missing[!vapply(missing, requireNamespace, logical(1), quietly = TRUE)]
    }
  }
  missing
}

required_pkgs <- c("dplyr", "tidyr", "purrr", "ggplot2", "tibble", "MASS", "lavaan", "glue", "naniar", "lme4", "gt")
optional_pkgs <- c("QCA")
auto_install <- FALSE  # Set TRUE if you want Quarto to install missing packages automatically.

missing_required <- check_packages(required_pkgs, auto_install = auto_install)
if (length(missing_required) > 0) {
  stop(
    "Install required package(s) before rendering: ",
    paste(missing_required, collapse = ", "),
    call. = FALSE
  )
}

invisible(lapply(required_pkgs, library, character.only = TRUE))

missing_optional <- check_packages(optional_pkgs, auto_install = auto_install)
has_qca <- !("QCA" %in% missing_optional)
if (has_qca) {
  library(QCA)
} else {
  message("Package 'QCA' is not installed. QCA code chunks will be skipped. Install with install.packages('QCA').")
}


## -----------------------------------------------------------------------------
simulate_ri_clpm_data <- function(n_id = 200,
                                  n_days = 30,
                                  seed = 2026,
                                  ar_sm = 0.45,
                                  ar_phq = 0.50,
                                  cl_sm_to_phq = 0.12,
                                  cl_phq_to_sm = 0.03,
                                  ri_sm_mean = 95,
                                  ri_sm_sd = 35,
                                  ri_phq_mean = 1.6,
                                  ri_phq_sd = 0.9,
                                  ri_corr = 0.35) {
  set.seed(seed)

  # Correlated random intercepts (between-person stable differences)
  Sigma_ri <- matrix(
    c(ri_sm_sd^2,
      ri_corr * ri_sm_sd * ri_phq_sd,
      ri_corr * ri_sm_sd * ri_phq_sd,
      ri_phq_sd^2),
    nrow = 2,
    byrow = TRUE
  )

  ri_raw <- MASS::mvrnorm(n = n_id, mu = c(0, 0), Sigma = Sigma_ri)
  ri_tbl <- tibble(
    id = 1:n_id,
    ri_sm = ri_sm_mean + ri_raw[, 1],
    ri_phq = ri_phq_mean + ri_raw[, 2]
  )

  # Correlated innovation errors at each day
  Sigma_innov <- matrix(
    c(1.00, 0.25,
      0.25, 0.70),
    nrow = 2,
    byrow = TRUE
  )

  to_phq_item <- function(x) {
    as.integer(as.character(cut(
      x,
      breaks = c(-Inf, 0.5, 1.2, 2.0, Inf),
      labels = 0:3,
      right = FALSE
    )))
  }

  out <- vector("list", n_id)

  for (i in seq_len(n_id)) {
    wsm <- numeric(n_days)
    wphq <- numeric(n_days)

    init_state <- MASS::mvrnorm(n = 1, mu = c(0, 0), Sigma = Sigma_innov)
    wsm[1] <- init_state[1]
    wphq[1] <- init_state[2]

    if (n_days > 1) {
      for (t in 2:n_days) {
        innov <- MASS::mvrnorm(n = 1, mu = c(0, 0), Sigma = Sigma_innov)
        wsm[t] <- ar_sm * wsm[t - 1] + cl_phq_to_sm * wphq[t - 1] + innov[1]
        wphq[t] <- ar_phq * wphq[t - 1] + cl_sm_to_phq * wsm[t - 1] + innov[2]
      }
    }

    # Observed social media minutes (positively skewed)
    sm_minutes <- round(pmax(0, ri_tbl$ri_sm[i] + 18 * wsm + rgamma(n_days, shape = 2, scale = 8)))

    # Latent daily depression tendency -> two PHQ-2 items
    dep_latent <- ri_tbl$ri_phq[i] + 0.9 * wphq
    phq_item1 <- to_phq_item(dep_latent + rnorm(n_days, 0, 0.70))
    phq_item2 <- to_phq_item(dep_latent + rnorm(n_days, 0, 0.70))
    phq_total <- phq_item1 + phq_item2

    out[[i]] <- tibble(
      id = i,
      day = 1:n_days,
      sm_minutes = as.numeric(sm_minutes),
      phq_item1 = phq_item1,
      phq_item2 = phq_item2,
      phq_total = as.numeric(phq_total)
    )
  }

  dat_long <- bind_rows(out)

  # Add MAR-like missingness (higher missingness after higher prior PHQ)
  dat_long <- dat_long %>%
    group_by(id) %>%
    arrange(day, .by_group = TRUE) %>%
    mutate(
      prev_phq = lag(phq_total, default = first(phq_total)),
      miss_prob = plogis(-2.2 + 0.35 * prev_phq),
      miss_flag = rbinom(n(), size = 1, prob = miss_prob) == 1
    ) %>%
    ungroup() %>%
    mutate(
      sm_minutes = if_else(miss_flag, NA_real_, sm_minutes),
      phq_item1 = if_else(miss_flag, NA_integer_, phq_item1),
      phq_item2 = if_else(miss_flag, NA_integer_, phq_item2),
      phq_total = if_else(miss_flag, NA_real_, phq_total)
    ) %>%
    dplyr::select(id, day, sm_minutes, phq_item1, phq_item2, phq_total)

  dat_long
}

sim_long <- simulate_ri_clpm_data(n_id = 200, n_days = 30, seed = 2026)

sim_long %>%
  slice_head(n = 10)


## -----------------------------------------------------------------------------
# Pretend each day is a separate table/file
by_day <- split(sim_long, sim_long$day)

# Build one mini-wide table per day: id + sm_tX + phq_tX
day_tables <- purrr::map(by_day, function(df_day) {
  d <- unique(df_day$day)
  df_day %>%
    transmute(
      id,
      !!paste0("sm_t", d) := sm_minutes,
      !!paste0("phq_t", d) := phq_total
    )
})

# Merge all 30 tables by id
wide_data <- purrr::reduce(day_tables, full_join, by = "id") %>%
  arrange(id)

wide_data %>%
  dplyr::select(id, sm_t1, phq_t1, sm_t30, phq_t30) %>%
  slice_head(n = 8)


## -----------------------------------------------------------------------------
overall_desc <- sim_long %>%
  summarise(
    n_rows = n(),
    n_ids = n_distinct(id),
    sm_mean = mean(sm_minutes, na.rm = TRUE),
    sm_sd = sd(sm_minutes, na.rm = TRUE),
    phq_mean = mean(phq_total, na.rm = TRUE),
    phq_sd = sd(phq_total, na.rm = TRUE),
    sm_missing = mean(is.na(sm_minutes)),
    phq_missing = mean(is.na(phq_total))
  )

overall_desc


## -----------------------------------------------------------------------------
daily_desc <- sim_long %>%
  group_by(day) %>%
  summarise(
    n_obs = sum(!is.na(sm_minutes)),
    sm_mean = mean(sm_minutes, na.rm = TRUE),
    phq_mean = mean(phq_total, na.rm = TRUE),
    .groups = "drop"
  )

ggplot(daily_desc, aes(x = day)) +
  geom_line(aes(y = sm_mean, color = "Social media minutes"), linewidth = 0.9) +
  geom_line(aes(y = phq_mean * 25, color = "PHQ-2 (scaled x25)"), linewidth = 0.9) +
  scale_color_manual(values = c("Social media minutes" = "#006d77", "PHQ-2 (scaled x25)" = "#bc4749")) +
  labs(x = "Day", y = "Mean level", color = NULL,
       title = "Daily means over 30 days") +
  theme_minimal()


## -----------------------------------------------------------------------------
# Missingness visualization
naniar::vis_miss(sim_long %>% dplyr::select(id, day, sm_minutes, phq_total))


## -----------------------------------------------------------------------------
# Distribution checks
p1 <- ggplot(sim_long, aes(x = sm_minutes)) +
  geom_histogram(bins = 35, fill = "#006d77", color = "white") +
  labs(title = "Distribution: Social media minutes") +
  theme_minimal()

p2 <- ggplot(sim_long, aes(x = phq_total)) +
  geom_histogram(binwidth = 1, fill = "#bc4749", color = "white") +
  labs(title = "Distribution: PHQ-2 total") +
  theme_minimal()

p1
p2


## -----------------------------------------------------------------------------
# ICC estimates: proportion of variance at between-person level
get_icc <- function(model) {
  vc <- as.data.frame(VarCorr(model))$vcov
  vc[1] / sum(vc)
}

mod_icc_sm <- lmer(sm_minutes ~ 1 + (1 | id), data = sim_long, REML = TRUE, na.action = na.omit)
mod_icc_phq <- lmer(phq_total ~ 1 + (1 | id), data = sim_long, REML = TRUE, na.action = na.omit)

icc_tbl <- tibble(
  variable = c("sm_minutes", "phq_total"),
  ICC = c(get_icc(mod_icc_sm), get_icc(mod_icc_phq))
)

icc_tbl


## -----------------------------------------------------------------------------
# Optional winsorization helper for extreme outliers
winsorize <- function(x, probs = c(0.01, 0.99)) {
  q <- quantile(x, probs = probs, na.rm = TRUE)
  pmin(pmax(x, q[1]), q[2])
}

sim_long <- sim_long %>%
  mutate(
    sm_minutes_winsor = winsorize(sm_minutes),
    sm_minutes_log = log1p(sm_minutes)
  )

sim_long %>%
  summarise(
    raw_skew_proxy = mean(sm_minutes, na.rm = TRUE) - median(sm_minutes, na.rm = TRUE),
    log_skew_proxy = mean(sm_minutes_log, na.rm = TRUE) - median(sm_minutes_log, na.rm = TRUE)
  )


## flowchart LR
##   SM1[SM day t-1] --> SM2[SM day t]
##   PHQ1[PHQ day t-1] --> PHQ2[PHQ day t]
##   SM1 --> PHQ2
##   PHQ1 --> SM2
##   ID[(Participant random intercept)] --> SM2
##   ID --> PHQ2

## flowchart LR
##   SM1[sm_t1] --> SM2[sm_t2]
##   SM2 --> SM3[sm_t3]
##   PHQ1[phq_t1] --> PHQ2[phq_t2]
##   PHQ2 --> PHQ3[phq_t3]
## 
##   SM1 --> PHQ2
##   SM2 --> PHQ3
##   PHQ1 --> SM2
##   PHQ2 --> SM3
## 
##   SM1 --- PHQ1
##   SM2 --- PHQ2
##   SM3 --- PHQ3

## flowchart TB
##   subgraph BP[Between-person stable components]
##     RI_SM((RI_sm))
##     RI_PHQ((RI_phq))
##     RI_SM --- RI_PHQ
##   end
## 
##   subgraph WP[Within-person deviations]
##     WSM1[wsm_t-1] --> WSM2[wsm_t]
##     WPHQ1[wphq_t-1] --> WPHQ2[wphq_t]
##     WSM1 --> WPHQ2
##     WPHQ1 --> WSM2
##     WSM2 --- WPHQ2
##   end
## 
##   RI_SM --> OBS_SM[Observed sm_t]
##   RI_PHQ --> OBS_PHQ[Observed phq_t]
##   WSM2 --> OBS_SM
##   WPHQ2 --> OBS_PHQ

## flowchart LR
##   LSM[SM lag t-1] --> CAL[Calibrate fuzzy sets]
##   LPHQ[PHQ lag t-1] --> CAL
##   STR[Stress day t] --> CAL
##   SLP[Sleep day t] --> CAL
##   CAL --> TT[Truth table]
##   TT --> MIN[Minimization]
##   MIN --> OUT[High depression day t configurations]

## -----------------------------------------------------------------------------
lag_long <- sim_long %>%
  group_by(id) %>%
  arrange(day, .by_group = TRUE) %>%
  mutate(
    sm_lag = lag(sm_minutes),
    phq_lag = lag(phq_total)
  ) %>%
  ungroup() %>%
  drop_na(sm_minutes, phq_total, sm_lag, phq_lag)

mod_lag_phq <- lmer(phq_total ~ phq_lag + sm_lag + (1 | id), data = lag_long)
mod_lag_sm <- lmer(sm_minutes ~ sm_lag + phq_lag + (1 | id), data = lag_long)

summary(mod_lag_phq)
summary(mod_lag_sm)


## -----------------------------------------------------------------------------
build_clpm_syntax <- function(n_days = 30) {
  sm <- paste0("sm_t", 1:n_days)
  phq <- paste0("phq_t", 1:n_days)

  lag_paths <- unlist(lapply(2:n_days, function(t) c(
    paste0(sm[t], " ~ a*", sm[t - 1], " + c*", phq[t - 1]),
    paste0(phq[t], " ~ b*", phq[t - 1], " + d*", sm[t - 1])
  )))

  within_cov <- paste0(sm, " ~~ rw*", phq)
  syntax <- c("# Traditional CLPM (no random intercept decomposition)", lag_paths, within_cov)
  paste(syntax, collapse = "\n")
}

clpm_syntax <- build_clpm_syntax(n_days = 30)
cat(substr(clpm_syntax, 1, 900))


## -----------------------------------------------------------------------------
# Optional CLPM fit for model comparison:
# fit_clpm <- lavaan::lavaan(
#   model = clpm_syntax,
#   data = wide_data,
#   estimator = "MLR",
#   missing = "fiml",
#   meanstructure = TRUE
# )
# summary(fit_clpm, fit.measures = TRUE, standardized = TRUE)


## -----------------------------------------------------------------------------
# Optional sketch only (not required for the RI-CLPM workflow):
# install.packages("brms")
# library(brms)
#
# dsem_like <- brm(
#   bf(phq_total ~ 1 + phq_lag + sm_lag + (1 + phq_lag + sm_lag | id)) +
#   bf(sm_minutes ~ 1 + sm_lag + phq_lag + (1 + sm_lag + phq_lag | id)),
#   data = lag_long,
#   chains = 4,
#   cores = 4,
#   iter = 4000
# )


## -----------------------------------------------------------------------------
build_ri_clpm_syntax <- function(n_days = 30,
                                 sm_prefix = "sm_t",
                                 phq_prefix = "phq_t",
                                 equal_constraints = TRUE) {
  sm <- paste0(sm_prefix, 1:n_days)
  phq <- paste0(phq_prefix, 1:n_days)
  wsm <- paste0("wsm", 1:n_days)
  wphq <- paste0("wphq", 1:n_days)

  random_intercepts <- c(
    paste0("RI_sm =~ ", paste0("1*", sm, collapse = " + ")),
    paste0("RI_phq =~ ", paste0("1*", phq, collapse = " + "))
  )

  within_latent <- c(
    paste0(wsm, " =~ 1*", sm),
    paste0(wphq, " =~ 1*", phq)
  )

  resid_zero <- c(
    paste0(sm, " ~~ 0*", sm),
    paste0(phq, " ~~ 0*", phq)
  )

  within_means_zero <- c(
    paste0(wsm, " ~ 0*1"),
    paste0(wphq, " ~ 0*1")
  )

  ri_orthogonal <- c(
    paste0("RI_sm ~~ 0*", c(wsm, wphq)),
    paste0("RI_phq ~~ 0*", c(wsm, wphq))
  )

  if (equal_constraints) {
    lag_paths <- unlist(lapply(2:n_days, function(t) c(
      paste0("wsm", t, " ~ a*wsm", t - 1, " + c*wphq", t - 1),
      paste0("wphq", t, " ~ b*wphq", t - 1, " + d*wsm", t - 1)
    )))

    within_cov <- paste0(wsm, " ~~ rw*", wphq)
  } else {
    lag_paths <- unlist(lapply(2:n_days, function(t) c(
      paste0("wsm", t, " ~ a", t, "*wsm", t - 1, " + c", t, "*wphq", t - 1),
      paste0("wphq", t, " ~ b", t, "*wphq", t - 1, " + d", t, "*wsm", t - 1)
    )))

    within_cov <- paste0(wsm, " ~~ rw", 1:n_days, "*", wphq)
  }

  syntax <- c(
    "# Random intercept factors",
    random_intercepts,
    "",
    "# Within-person latent decomposition",
    within_latent,
    "",
    "# Fix observed residual variances to zero",
    resid_zero,
    "",
    "# Fix within-person latent means to zero",
    within_means_zero,
    "",
    "# Random intercepts orthogonal to within-person factors",
    ri_orthogonal,
    "",
    "# Autoregressive + cross-lagged dynamics",
    lag_paths,
    "",
    "# Within-day covariance of within-person components",
    within_cov,
    "",
    "# Between-person covariance",
    "RI_sm ~~ RI_phq"
  )

  paste(syntax, collapse = "\n")
}

riclpm_syntax <- build_ri_clpm_syntax(n_days = 30, equal_constraints = TRUE)
cat(substr(riclpm_syntax, 1, 1200))


## -----------------------------------------------------------------------------
fit_ri <- lavaan::lavaan(
  model = riclpm_syntax,
  data = wide_data,
  estimator = "MLR",
  missing = "fiml",
  meanstructure = TRUE,
  int.ov.free = TRUE,
  int.lv.free = FALSE,
  auto.fix.first = FALSE,
  auto.fix.single = FALSE,
  auto.var = FALSE,
  auto.cov.lv.x = FALSE,
  auto.cov.y = FALSE
)

summary(fit_ri, fit.measures = TRUE, standardized = TRUE, rsquare = TRUE)


## -----------------------------------------------------------------------------
fmt_p <- function(p) {
  ifelse(p < .001, "< .001", paste0("= ", sprintf("%.3f", p)))
}

fit_idx <- fitMeasures(
  fit_ri,
  c("chisq", "df", "pvalue", "cfi", "tli", "rmsea", "rmsea.ci.lower", "rmsea.ci.upper", "srmr")
)

fit_tbl <- tibble(
  chisq = fit_idx[["chisq"]],
  df = fit_idx[["df"]],
  p = fit_idx[["pvalue"]],
  cfi = fit_idx[["cfi"]],
  tli = fit_idx[["tli"]],
  rmsea = fit_idx[["rmsea"]],
  rmsea_lo = fit_idx[["rmsea.ci.lower"]],
  rmsea_hi = fit_idx[["rmsea.ci.upper"]],
  srmr = fit_idx[["srmr"]]
)

fit_tbl


## -----------------------------------------------------------------------------
pe <- parameterEstimates(fit_ri, standardized = TRUE)

path_est <- pe %>%
  filter(op == "~", label %in% c("a", "b", "c", "d")) %>%
  group_by(label) %>%
  summarise(
    b = first(est),
    SE = first(se),
    z = first(z),
    p = first(pvalue),
    beta_std = mean(std.all, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(
    Path = recode(
      label,
      a = "SM(t-1) -> SM(t)",
      b = "PHQ(t-1) -> PHQ(t)",
      c = "PHQ(t-1) -> SM(t)",
      d = "SM(t-1) -> PHQ(t)"
    )
  ) %>%
  dplyr::select(Path, b, SE, z, p, beta_std)

ri_corr <- pe %>%
  filter(lhs == "RI_sm", op == "~~", rhs == "RI_phq") %>%
  transmute(
    Path = "RI_sm <-> RI_phq",
    b = est,
    SE = se,
    z = z,
    p = pvalue,
    beta_std = std.all
  )

results_tbl <- bind_rows(path_est, ri_corr)
results_tbl


## -----------------------------------------------------------------------------
# APA-style path table
results_tbl %>%
  mutate(
    b = round(b, 3),
    SE = round(SE, 3),
    z = round(z, 2),
    beta_std = round(beta_std, 3),
    p = if_else(p < .001, "< .001", sprintf("%.3f", p))
  ) %>%
  gt() %>%
  tab_header(title = "RI-CLPM Path Summary (APA-style columns)") %>%
  cols_label(beta_std = "beta (std)")


## -----------------------------------------------------------------------------
get_path <- function(label_name, col) {
  path_est %>% filter(Path == label_name) %>% pull({{ col }})
}

a_b <- get_path("SM(t-1) -> SM(t)", b)
a_p <- get_path("SM(t-1) -> SM(t)", p)

b_b <- get_path("PHQ(t-1) -> PHQ(t)", b)
b_p <- get_path("PHQ(t-1) -> PHQ(t)", p)

c_b <- get_path("PHQ(t-1) -> SM(t)", b)
c_p <- get_path("PHQ(t-1) -> SM(t)", p)

d_b <- get_path("SM(t-1) -> PHQ(t)", b)
d_p <- get_path("SM(t-1) -> PHQ(t)", p)

ri_b <- ri_corr$b
ri_p <- ri_corr$p

apa_text <- glue::glue(
  "The random-intercept cross-lagged panel model showed acceptable fit, ",
  "chi-square({round(fit_tbl$df, 0)}) = {round(fit_tbl$chisq, 2)}, p {fmt_p(fit_tbl$p)}, ",
  "CFI = {round(fit_tbl$cfi, 3)}, TLI = {round(fit_tbl$tli, 3)}, ",
  "RMSEA = {round(fit_tbl$rmsea, 3)} [{round(fit_tbl$rmsea_lo, 3)}, {round(fit_tbl$rmsea_hi, 3)}], ",
  "SRMR = {round(fit_tbl$srmr, 3)}. ",
  "At the between-person level, the random intercept correlation between social media use and depressive symptoms was ",
  "b = {round(ri_b, 3)}, p {fmt_p(ri_p)}. ",
  "At the within-person level, both variables showed autoregressive carry-over ",
  "(SM: b = {round(a_b, 3)}, p {fmt_p(a_p)}; PHQ: b = {round(b_b, 3)}, p {fmt_p(b_p)}). ",
  "For cross-lagged effects, prior-day social media use predicted next-day depressive symptoms ",
  "(b = {round(d_b, 3)}, p {fmt_p(d_p)}), whereas prior-day depressive symptoms predicting next-day social media use was ",
  "b = {round(c_b, 3)}, p {fmt_p(c_p)}."
)

cat(apa_text)


## -----------------------------------------------------------------------------
if (!has_qca) {
  cat("QCA package not installed; skipping QCA data build.")
} else {
  qca_data <- sim_long %>%
    group_by(id) %>%
    arrange(day, .by_group = TRUE) %>%
    mutate(
      sm_lag = lag(sm_minutes),
      phq_lag = lag(phq_total),
      stress = pmin(10, pmax(0, 4 + 0.35 * phq_total + rnorm(n(), 0, 1.2))),
      sleep_hours = pmin(10, pmax(3, 8 - 0.25 * phq_total + rnorm(n(), 0, 0.8)))
    ) %>%
    ungroup() %>%
    filter(day > 1) %>%
    drop_na(sm_lag, phq_lag, phq_total, stress, sleep_hours)

  qca_data %>% slice_head(n = 10)
}


## -----------------------------------------------------------------------------
if (!has_qca) {
  cat("QCA package not installed; skipping calibration.")
} else {
  qca_data <- qca_data %>%
    mutate(
      sm_lag_fz = calibrate(sm_lag, type = "fuzzy", thresholds = c(15, 60, 180)),
      stress_high_fz = calibrate(stress, type = "fuzzy", thresholds = c(2, 5, 8)),
      sleep_low_fz = 1 - calibrate(sleep_hours, type = "fuzzy", thresholds = c(5, 7, 9)),
      dep_lag_high_fz = calibrate(phq_lag, type = "fuzzy", thresholds = c(0, 2, 5)),
      dep_high_fz = calibrate(phq_total, type = "fuzzy", thresholds = c(0, 2, 5))
    )

  qca_data %>%
    dplyr::select(sm_lag, sm_lag_fz, stress, stress_high_fz, sleep_hours, sleep_low_fz, phq_total, dep_high_fz) %>%
    slice_head(n = 8)
}


## -----------------------------------------------------------------------------
if (!has_qca) {
  cat("QCA package not installed; skipping truth table and minimization.")
} else {
  tt <- truthTable(
    qca_data,
    outcome = "dep_high_fz",
    conditions = c("sm_lag_fz", "stress_high_fz", "sleep_low_fz", "dep_lag_high_fz"),
    incl.cut = 0.80,
    n.cut = 10,
    show.cases = FALSE
  )

  tt
}


## -----------------------------------------------------------------------------
if (!has_qca) {
  cat("QCA package not installed. To run this section, install with install.packages('QCA').")
} else {
  sol <- minimize(tt, include = "?", details = TRUE)
  sol
}

