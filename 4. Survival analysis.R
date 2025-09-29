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

