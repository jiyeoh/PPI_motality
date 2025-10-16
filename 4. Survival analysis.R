library(survival)
library(flexsurv)
library(mexhaz)
library(knitr)
library(survminer)
library(KMunicate)
#4. Survival analysis
##############part2. preliminary analysis for survival analysis##############
#time-to-event
surv_data <- readRDS(file = "causal_inf_analysis_data.Rds")

surv_data$indexdate=as.Date(surv_data$indexdate, "%d%b%Y")
surv_data$enddate=as.Date(surv_data$enddate, "%d%b%Y")
as.numeric(as.Date("1970-01-02"))

range(surv_data$indexdate)
range(surv_data$enddate)
range(surv_data$age)
surv_data$days_in_study = as.numeric(surv_data$enddate-surv_data$indexdate)
hist(surv_data$days_in_study)
surv_data$days_in_study =as.numeric(surv_data$enddate-surv_data$indexdate)/365.25
#ii. replace 0 follow-up time
range(reg_data$days_in_study)
sorted_days <- sort(reg_data$days_in_study, na.last = NA)

second_least <- sort(unique(surv_data$days_in_study[!is.na(surv_data$days_in_study)]))[2]
print(second_least) #smallest study time was 0.002

surv_data <- surv_data %>%
  mutate(days_in_study = ifelse(days_in_study == 0, 0.001, days_in_study)) #replace 0 to 0.001
range(surv_data$days_in_study) 

# survival time (time to event)

Surv(time=as.numeric(surv_data$enddate),event=surv_data$died, origin=as.numeric(surv_data$indexdate))
Surv(time=as.numeric(surv_data$days_in_study, event=surv_data$died))

exp.model = survreg(Surv(days_in_study)~ppi,dist="exponential",surv_data)
summary(exp.model)

exp.model2 = flexsurvreg(Surv(days_in_study)~1,dist="exponential",data=surv_data)
exp.model2

table(surv_data$died)
table(surv_data$died==0) 

median(surv_data$days_in_study[surv_data$died==1])
median(surv_data$days_in_study[surv_data$died==0])

# time to event by ppi
summary_by_group <- surv_data %>%
  group_by(ppi) %>%
  summarise(
    Events = sum(died == 1, na.rm = TRUE),
    Censorings = sum(died == 0, na.rm = TRUE),
    Median_event_time = median(days_in_study[died == 1], na.rm = TRUE),
    Median_censor_time = median(days_in_study[died == 0], na.rm = TRUE),
    Median_fu_time = median(days_in_study, na.rm = TRUE),
    .groups = "drop" 
  )

print(summary_by_group)

# 1000 PY death by ppi group
summary_py <- surv_data %>%
  group_by(ppi) %>%
  summarise(
    deaths = sum(died == 1, na.rm = TRUE),            # total number of deaths
    total_py = sum(days_in_study, na.rm = TRUE),       # total person-years
    .groups = "drop"
  ) %>%
  mutate(
    death_rate = deaths / total_py,                    # deaths per person-year
    death_rate_1000 = death_rate * 1000                # deaths per 1,000 person-years
  )

# View results
print(summary_py)
range(surv_data$days_in_study, na.rm = TRUE)
#KMplot
surv_data$ppi <- factor(surv_data$ppi,
                        levels = c(0, 1),
                        labels = c("H2RA", "PPI"))
ppi.km <- survfit(Surv(days_in_study,died)~ppi,data=surv_data)
time_scale <- seq(0, 18, by = 2)
km<-KMunicate(fit = ppi.km, time_scale = time_scale)

#time-to-death
summary(ppi.km,censored=T)
summary_1month <- summary(ppi.km, times = 0.08)
summary_1year <- summary(ppi.km, times = 1)
summary_15year <- summary(ppi.km, times = 16)
summary_17year <- summary(ppi.km, times = 17)
summary_18year <- summary(ppi.km, times = 17.97)
#log rank test
survdiff(Surv(days_in_study,died)~ppi,data=surv_data)
#cumulative hazard functions
ppi.na <- survfit(Surv(days_in_study,died)~ppi,data=surv_data,ctype=1)
plot(ppi.na,cumhaz=T,conf.int=T,col=c("black","red"),xlab="Time", ylab="Cumulative hazard")

ppi.km1 <- survfit(Surv(days_in_study,died)~ppi,data=subset(surv_data,surv_data$ppi==0))
ppi.km2 <- survfit(Surv(days_in_study,died)~ppi,data=subset(surv_data,surv_data$ppi==1))
cumhaz.1<-cumsum(ppi.km1$n.event/ppi.km1$n.risk)
cumhaz.2<-cumsum(ppi.km2$n.event/ppi.km2$n.risk)
plot(ppi.km1$time,cumhaz.1,type="s",col="red",xlab="Time",ylab="Cumulative hazard")

lines(ppi.km2$time,cumhaz.2,type="s",col="black")

#parametric regression modelling

############## Cox Regression Analysis ##############

# Prepare variables for analysis ----------------------------------------------------
surv_data <- surv_data %>%
  mutate(
    calendarperiod = factor(calendarperiod),
    recent_gerd = factor(ifelse(is.na(recent_gerd), 0, ifelse(recent_gerd %in% c("Yes", 1), 1, 0))),
    gastric_cancer = factor(ifelse(is.na(gastric_cancer), 0, ifelse(gastric_cancer %in% c("Yes", 1), 1, 0))),
    recent_gerd = factor(recent_gerd, levels = c(0, 1), labels = c("No", "Yes")),
    gastric_cancer = factor(gastric_cancer, levels = c(0, 1), labels = c("No", "Yes")),
    age_band = cut(
      age,
      breaks = c(35, 50, 60, 70, 80, Inf),
      right = FALSE,
      include.lowest = TRUE,
      labels = c("[35,50)", "[50,60)", "[60,70)", "[70,80)", "80+")
    )
  )

# (i) Univariable Cox regression for exposure ----------------------------------------
# Compute the overall estimate first, then split by interval to assess proportional hazards.
cox_ppi_univ <- coxph(Surv(days_in_study, died) ~ ppi, data = surv_data)
print(summary(cox_ppi_univ))

univ_ppi_results <- tidy(cox_ppi_univ, exponentiate = TRUE, conf.int = TRUE) %>%
  mutate(
    term = dplyr::recode(term, `ppiPPI` = "PPI vs H2RA"),
    model = "univariable_ppi_overall"
  )

suppressWarnings({
  ph_univ_ppi <- cox.zph(cox_ppi_univ, transform = "km")
  print(ph_univ_ppi)
  univ_ppi_plot <- ggcoxzph(ph_univ_ppi)
  ggsave(
    filename = file.path("ignore", "ph_univariable_ppi.png"),
    plot = univ_ppi_plot[[1]],
    width = 6,
    height = 4,
    units = "in"
  )
})



# (ii) Univariable Cox regression (piecewise) --------------------------------
piecewise_cuts <- c(1, 5, 10)
piecewise_levels <- c("0_1", "1_5", "5_10", "10_plus")
piecewise_labels <- c("0-<1 year", "1-<5 years", "5-<10 years", ">=10 years")
labels_lookup <- setNames(piecewise_labels, piecewise_levels)

piecewise_data <- survSplit(
  data = surv_data,
  cut = piecewise_cuts,
  end = "days_in_study",
  event = "died",
  start = "tstart",
  id = "P_id"
) %>%
  mutate(
    period = cut(
      tstart,
      breaks = c(0, piecewise_cuts, Inf),
      labels = piecewise_levels,
      right = FALSE,
      include.lowest = TRUE
    ),
    period = droplevels(period)
  )

compute_piecewise_effects <- function(fit, period_levels, label_map, prefix) {
  betas <- stats::coef(fit)
  vcov_mat <- stats::vcov(fit)
  base_term <- "ppiPPI"

  if (!base_term %in% names(betas)) {
    stop("Base PPI coefficient not found in model coefficients.")
  }

  period_dfs <- lapply(seq_along(period_levels), function(i) {
    period_code <- period_levels[i]
    contrast <- rep(0, length(betas))
    names(contrast) <- names(betas)
    contrast[base_term] <- 1

    if (i > 1) {
      interaction_term <- paste0(base_term, ":period", period_code)
      if (!interaction_term %in% names(betas)) {
        stop(paste("Interaction term", interaction_term, "not found."))
      }
      contrast[interaction_term] <- 1
    }

    log_hr <- sum(contrast * betas)
    se <- sqrt(as.numeric(t(contrast) %*% vcov_mat %*% contrast))
    hr <- exp(log_hr)
    lower <- exp(log_hr - 1.96 * se)
    upper <- exp(log_hr + 1.96 * se)
    z <- log_hr / se
    p_val <- 2 * stats::pnorm(-abs(z))

    tibble(
      term = paste0("PPI vs H2RA (", label_map[[period_code]], ")"),
      estimate = hr,
      conf.low = lower,
      conf.high = upper,
      p.value = p_val,
      model = prefix
    )
  })

  dplyr::bind_rows(period_dfs)
}

get_ppi_terms <- function(fit) {
  grep("^ppi", names(stats::coef(fit)), value = TRUE)
}

cox_ppi_pw <- coxph(
  Surv(tstart, days_in_study, died) ~ ppi * period + cluster(id),
  data = piecewise_data
)
print(summary(cox_ppi_pw))


colSums(is.na(piecewise_data[, c("ppi","period","bmi",
                                 "ses_person","calendarperiod",
                                 "gastric_cancer","recent_gerd","age_band",
                                 "tstart","days_in_study","died")]))


# (iii) Multivariable Cox regression (age as covariate) -------------------------------------------
multiv_formula_age <- Surv(tstart, days_in_study, died) ~ ppi * period + age + cluster(id)

cox_multi_age <- coxph(multiv_formula_age, data = piecewise_data)
print(summary(cox_multi_age))

multi_age_raw <- tidy(cox_multi_age, exponentiate = TRUE, conf.int = TRUE)

multi_age_piecewise <- compute_piecewise_effects(
  fit = cox_multi_age,
  period_levels = levels(piecewise_data$period),
  label_map = labels_lookup,
  prefix = "multivariable_age_piecewise"
)

# (iii) Multivariable Cox regression (age band as covariate) -----------------
multiv_formula_ageband_cov <- Surv(tstart, days_in_study, died) ~ ppi * period + age_band + cluster(id)

cox_multi_ageband_cov <- coxph(multiv_formula_ageband_cov, data = piecewise_data)
print(summary(cox_multi_ageband_cov))

multi_ageband_cov_raw <- tidy(cox_multi_ageband_cov, exponentiate = TRUE, conf.int = TRUE)

multi_ageband_cov_piecewise <- compute_piecewise_effects(
  fit = cox_multi_ageband_cov,
  period_levels = levels(piecewise_data$period),
  label_map = labels_lookup,
  prefix = "multivariable_ageband_cov_piecewise"
)

ppi_terms_cov <- get_ppi_terms(cox_multi_ageband_cov)

multi_ageband_cov_covariates <- multi_ageband_cov_raw %>%
  filter(!term %in% ppi_terms_cov) %>%
  mutate(model = "multivariable_ageband_covariates") %>%
  select(term, estimate, conf.low, conf.high, p.value, model)

suppressWarnings({
  zph_multi_ageband_cov <- cox.zph(cox_multi_ageband_cov, transform = "km")
  print(zph_multi_ageband_cov)
})

# (iv) Multivariable Cox regression (age strata) -------------------------------------------
multiv_formula_ageband_strata <- Surv(tstart, days_in_study, died) ~ ppi * period + strata(age_band) + cluster(id)

cox_multi_ageband_strata <- coxph(multiv_formula_ageband_strata, data = piecewise_data)
print(summary(cox_multi_ageband_strata))

cox.zph(cox_multi_ageband_strata, transform = "km")

multi_ageband_strata_raw <- tidy(cox_multi_ageband_strata, exponentiate = TRUE, conf.int = TRUE)

multi_ageband_strata_piecewise <- compute_piecewise_effects(
  fit = cox_multi_ageband_strata,
  period_levels = levels(piecewise_data$period),
  label_map = labels_lookup,
  prefix = "multivariable_ageband_strata_piecewise"
)

ppi_terms_strata <- get_ppi_terms(cox_multi_ageband_strata)

multi_ageband_strata_covariates <- multi_ageband_strata_raw %>%
  filter(!term %in% ppi_terms_strata) %>%
  mutate(model = "multivariable_ageband_strata_covariates") %>%
  select(term, estimate, conf.low, conf.high, p.value, model)

suppressWarnings({
  zph_multi_age_band <- cox.zph(cox_multi_ageband_strata, transform = "km")
  print(zph_multi_age_band)
})

# (v) Multivariable Cox regression (age strata + BMI) -------------------------------------------
# Stratify on age bands to relax the proportional hazards requirement and adjust for BMI as a continuous covariate.
multiv_formula_age_band_bmi <- Surv(tstart, days_in_study, died) ~ ppi * period + bmi + strata(age_band) + cluster(id)

cox_multi_age_band_bmi <- coxph(multiv_formula_age_band_bmi, data = piecewise_data)
print(summary(cox_multi_age_band_bmi))

multi_age_band_bmi_raw <- tidy(cox_multi_age_band_bmi, exponentiate = TRUE, conf.int = TRUE)

multi_age_band_bmi_piecewise <- compute_piecewise_effects(
  fit = cox_multi_age_band_bmi,
  period_levels = levels(piecewise_data$period),
  label_map = labels_lookup,
  prefix = "multivariable_ageband_bmi_piecewise"
)

ppi_terms_bmi <- get_ppi_terms(cox_multi_age_band_bmi)

multi_age_band_bmi_covariates <- multi_age_band_bmi_raw %>%
  filter(!term %in% ppi_terms_bmi) %>%
  mutate(model = "multivariable_ageband_bmi_covariates") %>%
  select(term, estimate, conf.low, conf.high, p.value, model)

# (vi) Multivariable Cox regression (age strata + BMI + SES) -------------------------------------------
# Add socioeconomic status as an additional covariate while retaining stratification and BMI adjustment.
multiv_formula_age_band_bmi_ses <- Surv(tstart, days_in_study, died) ~ ppi * period + bmi + ses_person + strata(age_band) + cluster(id)

cox_multi_age_band_bmi_ses <- coxph(multiv_formula_age_band_bmi_ses, data = piecewise_data)
print(summary(cox_multi_age_band_bmi_ses))

multi_age_band_bmi_ses_raw <- tidy(cox_multi_age_band_bmi_ses, exponentiate = TRUE, conf.int = TRUE)

multi_age_band_bmi_ses_piecewise <- compute_piecewise_effects(
  fit = cox_multi_age_band_bmi_ses,
  period_levels = levels(piecewise_data$period),
  label_map = labels_lookup,
  prefix = "multivariable_ageband_bmi_ses_piecewise"
)

ppi_terms_bmi_ses <- get_ppi_terms(cox_multi_age_band_bmi_ses)

multi_age_band_bmi_ses_covariates <- multi_age_band_bmi_ses_raw %>%
  filter(!term %in% ppi_terms_bmi_ses) %>%
  mutate(model = "multivariable_ageband_bmi_ses_covariates") %>%
  select(term, estimate, conf.low, conf.high, p.value, model)

# (vii) Multivariable Cox regression (age strata + BMI + SES + calendar period) -------------------
# Add calendar period as a categorical covariate to the stratified model.
multiv_formula_age_band_bmi_ses_cal <- Surv(tstart, days_in_study, died) ~ ppi * period + bmi + ses_person + calendarperiod + strata(age_band) + cluster(id)

cox_multi_age_band_bmi_ses_cal <- coxph(multiv_formula_age_band_bmi_ses_cal, data = piecewise_data)
print(summary(cox_multi_age_band_bmi_ses_cal))

multi_age_band_bmi_ses_cal_raw <- tidy(cox_multi_age_band_bmi_ses_cal, exponentiate = TRUE, conf.int = TRUE)

multi_age_band_bmi_ses_cal_piecewise <- compute_piecewise_effects(
  fit = cox_multi_age_band_bmi_ses_cal,
  period_levels = levels(piecewise_data$period),
  label_map = labels_lookup,
  prefix = "multivariable_ageband_bmi_ses_cal_piecewise"
)

ppi_terms_bmi_ses_cal <- get_ppi_terms(cox_multi_age_band_bmi_ses_cal)

multi_age_band_bmi_ses_cal_covariates <- multi_age_band_bmi_ses_cal_raw %>%
  filter(!term %in% ppi_terms_bmi_ses_cal) %>%
  mutate(model = "multivariable_ageband_bmi_ses_cal_covariates") %>%
  select(term, estimate, conf.low, conf.high, p.value, model)



# (ix) Multivariable Cox regression (stratified by age_band + BMI + SES + calendar period + gastric cancer) --
# Stratify on age band to relax proportional hazards while adjusting for other covariates.
multiv_formula_full_ageband <- Surv(tstart, days_in_study, died) ~ ppi * period + bmi + ses_person + calendarperiod + gastric_cancer + strata(age_band) + cluster(id)

cox_multi_full_ageband <- coxph(multiv_formula_full_ageband, data = piecewise_data)
print(summary(cox_multi_full_ageband))

multi_full_ageband_raw <- tidy(cox_multi_full_ageband, exponentiate = TRUE, conf.int = TRUE)


# (x) Proportional hazards diagnostics (full ageband model) ------------------------------------------
suppressWarnings({
  zph_multi_full_ageband <- cox.zph(cox_multi_full_ageband, transform = "km")
  print(zph_multi_full_ageband)
  multi_plots <- ggcoxzph(zph_multi_full_ageband)
  arranged_plots <- ggarrange(plotlist = multi_plots, ncol = 2, nrow = ceiling(length(multi_plots) / 2))
  ggsave(
    filename = file.path("ignore", "ph_multivariable_plots.png"),
    plot = arranged_plots,
    width = 12,
    height = 8,
    units = "in"
  )
})

# (xi) Multivariable Cox regression (age_band strata + BMI + SES + calendar period) final model ---------------
# Stratify on age band, recent GERD, and gastric cancer so their coefficients are not estimated.
multiv_formula_full_strat <- Surv(tstart, days_in_study, died) ~ ppi * period + bmi + ses_person + calendarperiod + strata(age_band) + recent_gerd + gastric_cancer + cluster(id)

cox_multi_full_strat <- coxph(multiv_formula_full_strat, data = piecewise_data)
print(summary(cox_multi_full_strat))

multi_full_strat_raw <- tidy(cox_multi_full_strat, exponentiate = TRUE, conf.int = TRUE)

multi_full_strat_piecewise <- compute_piecewise_effects(
  fit = cox_multi_full_strat,
  period_levels = levels(piecewise_data$period),
  label_map = labels_lookup,
  prefix = "multivariable_full_strat_piecewise"
)


# (xii) Proportional hazards diagnostics (final model) ------------------------------------------
suppressWarnings({
  zph_multi_full_strat <- cox.zph(cox_multi_full_strat, transform = "km")
  print(zph_multi_full_strat)
  multi_plots <- ggcoxzph(zph_multi_full_strat)
  arranged_plots <- ggarrange(plotlist = multi_plots, ncol = 2, nrow = ceiling(length(multi_plots) / 2))
  ggsave(
    filename = file.path("ignore", "ph_multivariable_plots.png"),
    plot = arranged_plots,
    width = 12,
    height = 8,
    units = "in"
  )
})

# (xiii) Multivariable Cox regression (age_band strata + BMI + SES + calendar period + recent GERD) ----
multiv_formula_full_strat_gerd <- Surv(tstart, days_in_study, died) ~ ppi * period + bmi + ses_person + calendarperiod + recent_gerd + strata(age_band) + strata(gastric_cancer) + cluster(id)

cox_multi_full_strat_gerd <- coxph(multiv_formula_full_strat_gerd, data = piecewise_data)
print(summary(cox_multi_full_strat_gerd))

multi_full_strat_gerd_raw <- tidy(cox_multi_full_strat_gerd, exponentiate = TRUE, conf.int = TRUE)

multi_full_strat_gerd_piecewise <- compute_piecewise_effects(
  fit = cox_multi_full_strat_gerd,
  period_levels = levels(piecewise_data$period),
  label_map = labels_lookup,
  prefix = "multivariable_full_strat_gerd_piecewise"
)

ppi_terms_full_strat_gerd <- get_ppi_terms(cox_multi_full_strat_gerd)

multi_full_strat_gerd_covariates <- multi_full_strat_gerd_raw %>%
  filter(!term %in% ppi_terms_full_strat_gerd) %>%
  mutate(model = "multivariable_full_strat_gerd_covariates") %>%
  select(term, estimate, conf.low, conf.high, p.value, model)

suppressWarnings({
  zph_multi_full_strat_gerd <- cox.zph(cox_multi_full_strat_gerd, transform = "km")
  print(zph_multi_full_strat_gerd)
})



# Save results -----------------------------------------------------------
cox_outputs <- bind_rows(
  univ_ppi_results,
  multi_age_piecewise,
  multi_ageband_cov_piecewise,
  multi_ageband_cov_covariates,
  multi_ageband_strata_piecewise,
  multi_ageband_strata_covariates,
  multi_age_band_bmi_piecewise,
  multi_age_band_bmi_covariates,
  multi_age_band_bmi_ses_piecewise,
  multi_age_band_bmi_ses_covariates,
  multi_age_band_bmi_ses_cal_piecewise,
  multi_age_band_bmi_ses_cal_covariates,
  multi_full_strat_piecewise,
  multi_full_strat_gerd_piecewise,
  multi_full_strat_gerd_covariates
)
write_csv(cox_outputs, file.path("ignore", "cox_model_results.csv"))

#discussion (logistic(GLM) vs cox regression)
# Follow-up distribution by exposure -----------------------------------------
followup_summary <- surv_data %>%
  group_by(ppi) %>%
  filter(died==1)%>%
  summarise(
    N = n(),
    median_followup = median(days_in_study, na.rm = TRUE),
    iqr_followup = IQR(days_in_study, na.rm = TRUE),
    max_followup = max(days_in_study, na.rm = TRUE),
    .groups = "drop"
  )

print(followup_summary)

followup_summary_c <- surv_data %>%
  group_by(ppi) %>%
  filter(died==0)%>%
  summarise(
    N = n(),
    median_followup = median(days_in_study, na.rm = TRUE),
    iqr_followup = IQR(days_in_study, na.rm = TRUE),
    max_followup = max(days_in_study, na.rm = TRUE),
    .groups = "drop"
  )
print(followup_summary_c)

km_followup_plot <- ggsurvplot(
  survfit(Surv(days_in_study, died) ~ ppi, data = surv_data),
  data = surv_data,
  risk.table = TRUE,
  conf.int = TRUE,
  ggtheme = theme_minimal(),
  title = "Kaplan-Meier Curves by Exposure",
  legend.title = "Exposure",
  legend.labs = levels(surv_data$ppi)
)
followup_summary <- surv_data %>%
  group_by(ppi) %>%
  summarise(
    N = n(),
    median_followup = median(days_in_study, na.rm = TRUE),
    iqr_followup = IQR(days_in_study, na.rm = TRUE),
    max_followup = max(days_in_study, na.rm = TRUE),
    .groups = "drop"
  )

print(followup_summary)


save_km_path <- file.path("ignore", "km_followup_exposure.png")
ggsave(save_km_path, km_followup_plot$plot, width = 8, height = 6, dpi = 300)

# Risk estimates at fixed time points ----------------------------------------
km_fit <- survfit(Surv(days_in_study, died) ~ ppi, data = surv_data)
fixed_times <- c(`1_year` = 1, `5_years` = 5)

km_summary_times <- lapply(fixed_times, function(t)
  summary(km_fit, times = t)
)

names(km_summary_times) <- names(fixed_times)
print(km_summary_times)

