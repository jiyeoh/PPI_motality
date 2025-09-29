install.packages("lmtest")
library(tidyverse)
library(tableone) 
library(broom)
library(lmtest)
############### Part2. Descriptive analysis and preliminary analysis############### 
reg_data <- readRDS(file = "analysis_data.Rds")
colnames(reg_data)
hist(reg_data$bmi)
hist(reg_data$age) #skewed
prop.table(table(reg_data$ses_person))
table(reg_data$ses_person) 
table(reg_data$died) 
plot(reg_data$age, reg_data$bmi)
boxplot(reg_data$age ~ reg_data$died)
boxplot(reg_data$age ~ reg_data$ppi)
boxplot(reg_data$bmi ~ reg_data$ppi)
boxplot(reg_data$gastric_cancer~ reg_data$died)
boxplot(reg_data$recent_gerd~ reg_data$died)


reg_data %>%
  group_by(ppi) %>%
  summarise(mean=mean(died, na.rm=TRUE), sd=sd(died, na.rm=TRUE), notmiss=sum(!is.na(died)))
reg_data %>%
  summarise(Ntot=sum(!is.na(id)), miss_bmi=sum(is.na(bmi)), miss_gender=sum(is.na(gender)), miss_age=sum(is.na(age))) 
bmi1<-lm(died~age, data=reg_data) #age is associated with death
summary(bmi1)
tidy(bmi1, exponentiate=FALSE, conf.int=TRUE) 
glance(bmi1, data = reg_data)

bmi1<-lm(ppi~age, data=reg_data) #age is associated with ppi
summary(bmi1)

extras<-augment(bmi1, data = reg_data, newdata=reg_data, na.action=na.pass)
hist(extras$.resid) #normality of error term slightly satisfied
plot(extras$.fitted, extras$.resid) #linear relationship  with fitted and residual value

bmi1<-lm(ppi~bmi, data=reg_data) #bmi is associated with ppi
summary(bmi1)


reg_data %>% 
  group_by(ppi) %>%
  summarise(n = n()) %>%
  mutate(perc = prop.table(n))
hist(reg_data$indexdate, "years")
par(mfrow=c(1,2))
hist(reg_data$indexdate[reg_data$ppi==1], "years", freq=TRUE, ylim=c(0,2000), main="PPI")
hist(reg_data$indexdate[reg_data$ppi==0], "years", freq=TRUE, ylim=c(0,2000), main="H2RA")
reg_data %>% 
  count(calendarperiod, ppi) %>% 
  group_by(calendarperiod) %>% 
  mutate(prop_ppi = prop.table(n)) %>%
  filter(ppi==1) %>%
  select(calendarperiod, prop_ppi)



#multivariable regression
full_model <- glm(died ~ age + ses_person + calendarperiod + gastric_cancer+bmi, data = reg_data, family = "binomial")
broom::tidy(full_model, exponentiate=TRUE, conf.int=TRUE)
probs <- full_model %>% predict(data=reg_data, type="response")
hist(probs, breaks=50)


reg_data %>%
  group_by(gastric_cancer) %>%
  summarize(
    N = n(),  
    ppi_presc = sum(died),  
    prop_ppi = ppi_presc / N)  #higher probability of death for gastric cancer experience

reg_data %>%
  group_by(gastric_cancer) %>%
  summarize(
    N = n(),  
    ppi_presc = sum(ppi),  
    prop_ppi = ppi_presc / N) #slightly higher chance to be prescribed to ppi )

#-----------------causal inference
cinf_data<-reg_data
cinf_data <- cinf_data %>%
  filter(!is.na(bmi))
head(cinf_data)
#association between PPI and all cause mortality
cinf_data %>%  
  select(ppi, died) %>%  
  group_by(ppi) %>%  
  summarize(N = n(),  
            deaths = sum(died),  
            prop_died = deaths / N)
#Risk ratio= 0.242/0.339=0.7138643 0.71 times the risk of death compared with h2ra prescribed patients
#Risk difference 0.242-0.339 = -0.097
crude_model <- glm(died ~ ppi, family=binomial(), data=cinf_data) 

ppi_yes <- cinf_data %>% 
  mutate(ppi=max(ppi)) 
ppi_no <- cinf_data %>% 
  mutate(ppi=min(ppi)) 

cinf_data$ppi_1 <- crude_model %>% predict(ppi_yes, type = "response") 
cinf_data$ppi_0 <- crude_model %>% predict(ppi_no,  type = "response") 

cinf_data %>%  
  summarize(N = n(),  
            mean_deaths_PPI = mean(ppi_1),  
            mean_deaths_H2RA = mean(ppi_0), 
            risk_ratio = mean_deaths_PPI/ mean_deaths_H2RA, 
            risk_diff = mean_deaths_PPI - mean_deaths_H2RA) 

cinf_data %>% 
  group_by(ppi) %>% 
  summarize(n_bmi = n(), 
            mean_bmi = mean(bmi), 
            sd_bmi = sd(bmi))
#table 1
varstofactor <- c("died","gender", "ses_person", "recent_gerd", "gastric_cancer", "calendarperiod", "ppi")  
table1vars <- c("died","age", "gender","bmi", "ses_person","recent_gerd","gastric_cancer", "calendarperiod") 
my_table<-CreateTableOne(vars = table1vars, data = cinf_data, strata = c("ppi"), factorVars = varstofactor, includeNA = TRUE, test = FALSE) 
mytable1 <- print(my_table, printToggle = FALSE)
write.csv(mytable1, file = "Table1.csv")
#------p-value for associaiton with ppi and variables.
lr_empty<- glm(died ~ 1, data = reg_data, family = "binomial")
lr_empty<- glm(ppi ~ 1, data = reg_data, family = "binomial")
lr_age <- glm(died ~ age, data = reg_data, family = "binomial")
lr_age <- glm(ppi ~ age, data = reg_data, family = "binomial")
broom::tidy(lr_age, exponentiate=TRUE, conf.int=TRUE) #*
lr_pd <- glm(died ~ gastric_cancer, data = reg_data, family = "binomial")
lr_pd <- glm(ppi ~ gastric_cancer, data = reg_data, family = "binomial")
broom::tidy(lr_pd, exponentiate=TRUE, conf.int=TRUE) #*
lr_pd <- glm(died ~ recent_gerd, data = reg_data, family = "binomial")
lr_pd <- glm(ppi ~ recent_gerd, data = reg_data, family = "binomial")
broom::tidy(lr_pd, exponentiate=TRUE, conf.int=TRUE)

lr_pd <- glm(died ~ bmi, data = reg_data, family = "binomial")
lr_pd <- glm(ppi ~ bmi, data = reg_data, family = "binomial")
broom::tidy(lr_pd, exponentiate=TRUE, conf.int=TRUE) #*

lr_cp <- glm(died ~ calendarperiod, data = reg_data, family = "binomial")
lr_cp <- glm(ppi ~ calendarperiod, data = reg_data, family = "binomial")
broom::tidy(lr_cp, exponentiate=TRUE, conf.int=TRUE) 

lrtest(lr_cp, lr_empty) #*
lr_cp <- glm(died ~ ses_person, data = reg_data, family = "binomial")
lr_cp <- glm(ppi ~ ses_person, data = reg_data, family = "binomial")
broom::tidy(lr_cp, exponentiate=TRUE, conf.int=TRUE) 
lrtest(lr_cp, lr_empty)  #*    --------#age, BMI, calendar period as potential confounder
#crude model
crude_model <- glm(died ~ ppi, family=binomial(), data=cinf_data)
broom::tidy(crude_model, exponentiate=TRUE, conf.int=TRUE)
#multivariable model
adj_model <- glm(died ~ ppi + age + bmi + ses_person + recent_gerd + gastric_cancer+calendarperiod, family=binomial(), data=cinf_data) 
broom::tidy(adj_model, exponentiate=TRUE, conf.int=TRUE)
#standandarzation
cinf_data$ppi_1_adj <- adj_model %>% predict(ppi_yes, type = "response") 
cinf_data$ppi_0_adj <- adj_model %>% predict(ppi_no, type = "response") 
cinf_data %>%  
  summarize(N = n(),  
            mean_deaths_PPI = mean(ppi_1_adj),  
            mean_deaths_H2RA = mean(ppi_0_adj), 
            risk_ratio = mean_deaths_PPI/ mean_deaths_H2RA, 
            risk_diff = mean_deaths_PPI - mean_deaths_H2RA) 
#----RR=1 Risk doff=0.0006  no association between PPI prescription and mortality

saveRDS(cinf_data, file = "causal_inf_analysis_data.Rds")
