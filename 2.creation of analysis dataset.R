library(tidyverse)
library(consort)
library(Gmisc)
library(dplyr)
library(lubridate)

#--------------Identify potential confounders------------------
cohort <- readRDS(file = "cohort after exclusion criteria.Rds")
head(cohort)
cohort <- cohort %>% 
  select(id, eventdate, ppi) %>% 
  rename(indexdate=eventdate) #indexdate=date of entering study 
cohort
#--------------1. comorbidities(gastric cancer, GERD)
# Ever diagnosed gastric cander perior to indexdate
gastric_cancer <- data$clinic %>% 
  inner_join(cohort, by="id") %>% 
  arrange(id, eventdate) %>% 
  inner_join(codes$gastric_cancer, by="clincode") %>% 
  filter(eventdate<=indexdate) %>% 
  filter(!duplicated(id)) %>% 
  select(id) %>% 
  mutate(gastric_cancer=1) 
gastric_cancer #55 ever diagnosed with gastric cancer

# Recently experienced GERD in 6 month(180 days) prior to the index date
recent_gerd <- data$clinic %>% 
  inner_join(cohort, by="id") %>% 
  arrange(id, eventdate) %>% 
  inner_join(codes$gerd, by="clincode") %>% 
  filter(eventdate>=indexdate-180 & eventdate<=indexdate) %>% 
  filter(!duplicated(id)) %>% 
  select(id) %>% 
  mutate(recent_gerd=1) 
recent_gerd #26 recently diagnosed with gerd
#--------------2.Identify follow up time (the first of; censor, event, end of study)
enddates <- cohort %>% 
  left_join(data$patient, by="id") %>% 
  mutate(enddate=pmin(
    as.Date("2016-04-20"), 
    pmin(leavepractice, deathdate, na.rm = TRUE), 
    na.rm = TRUE),
    died=ifelse(is.na(deathdate), 0, (deathdate==enddate))) %>% 
  select(id, deathdate, enddate, died)
enddates
#--------------3. baseline demographic data
demographics <- cohort %>% 
  left_join(data$patient, by="id") %>%
  left_join(data$ses, by="id") %>% 
  mutate(age=round(as.numeric(indexdate-as.Date(paste0(yob, "-06-15")))/365.25),
         calendarperiod=case_when(indexdate<as.Date("2003-01-01") ~ "1998-2002",
                                  indexdate<as.Date("2008-01-01") ~ "2003-2007",
                                  indexdate<as.Date("2013-01-01") ~ "2008-2012",
                                  indexdate>=as.Date("2013-01-01") ~ "2013-2016")) %>% 
  rename(pracid=pracid.x) %>%
  select(id, pracid, age, gender, ses_person, calendarperiod)
demographics

#--------------4.BMI measurement
#4.1 BMI data
bmi_data <- data$clinic %>% 
  filter(entity==17) %>% 
  rename(bmi_date=eventdate) %>%
  inner_join(cohort, by="id") %>%
  inner_join(data$other, by= c("id", "entity", "otherid"))  %>% 
  rename(bmi=data3) %>% # Pick out BMI measurements
  filter(between(as.numeric(indexdate-bmi_date), 0, 5*365.25)) %>% # Keep measurements within 5 years
  filter(!is.na(bmi), between(bmi, 5, 200)) %>% # Delete extreme measurements
  group_by(id, bmi_date) %>%
  summarize(bmi = mean(bmi)) %>% # Average measurements on same day
  arrange(id, bmi_date) %>% 
  ungroup() %>%
  group_by(id)  %>%
  filter(bmi_date == max(bmi_date)) %>% 
  mutate(preference=2) %>% # 
  select(id, bmi, bmi_date, preference)  

# Check that there is one row per patient in the BMI data
length(unique(bmi_data$id))==nrow(bmi_data)

#4.2 Weight data
weight_data <- data$clinic %>% 
  filter(entity ==17) %>%  # Keep weight/BMI measurements only
  rename(weight_date=eventdate) %>%
  inner_join(cohort, by="id") %>%
  inner_join(data$other, by= c("id", "entity", "otherid"))  %>% 
  rename(weight_kg=data1) %>% # Pick out weight measurements
  filter(between(as.numeric(indexdate-weight_date), 0, 5*365.25)) %>% # Keep measurements within 5 years
  filter(!is.na(weight_kg), weight_kg>=20)  %>%  # Delete extreme measurements
  group_by(id, weight_date)  %>%
  summarize(weight_kg = mean(weight_kg)) %>% # Average measurements on same day
  arrange(id, weight_date) %>% 
  ungroup() %>%
  group_by(id)  %>%
  filter(weight_date == max(weight_date)) %>% # Keep one measurement (the latest)
  select(id, weight_kg, weight_date)

# Check that there is one row per patient in the weight data
length(unique(weight_data$id))==nrow(weight_data)

#4.3 
# Obtain the patients' year of birth (to be used to restrict heights to post-17 years)
yob<- data$patient %>%
  select(id, yob)

# Height measurements
height_data <- data$clinic %>% 
  filter(entity ==18)  %>% # Keep height measurements only
  rename(height_date=eventdate) %>%
  inner_join(cohort, by="id") %>%
  inner_join(data$other, by= c("id", "entity", "otherid")) %>%
  rename(height_m=data1) %>%
  mutate(yoh = as.numeric(format(height_date, "%Y")))  %>%
  inner_join(yob, by="id")  %>%
  filter(yoh-yob>=17)   %>% # Keep only post-17 measurements
  filter(!is.na(height_m), between(height_m, 1.20, 2.15)) %>% # Remove extreme measurements
  group_by(id, height_date) %>%
  summarize(height_m = mean(height_m))  %>% # Average measurements on same day
  arrange(id, height_date) %>% 
  ungroup() %>%
  group_by(id)  %>%
  filter(height_date == max(height_date)) %>% # Keep one measurement (the latest)
  select(id, height_m, height_date)  

# Check that there is one row per patient in the height data
length(unique(height_data$id))==nrow(height_data)

#4.4 obtain BMI from weight and height
# Calculate BMI from weight and height
bmi_calculate <- inner_join(height_data, weight_data, by="id")  %>%
  mutate(bmi=weight_kg/height_m^2, preference=1) %>% 
  rename(bmi_date=weight_date) %>% # Set date of calculation to date of weight
  select(id, bmi, bmi_date, preference) 

bmi <- rbind(bmi_calculate, bmi_data)
bmi <- bmi %>%
  arrange(id, preference) %>% # Put the calculated BMI first (per patient)
  filter(!duplicated(id)) %>% # Take only the first row per patient 
  select(id, bmi)

# Check that there is one row per patient in the final BMI data
length(unique(bmi$id))==nrow(bmi)

#--------------5. Merge files together

analysis_data <- cohort %>% 
  left_join(gastric_cancer, by="id") %>% 
  left_join(recent_gerd, by="id") %>% 
  left_join(enddates, by="id") %>% 
  left_join(demographics, by="id") %>% 
  left_join(bmi, by="id") %>% 
  filter(!is.na(bmi)) %>%
  mutate(across(.cols = c("gastric_cancer", "recent_gerd"),
                .fns = ~ ifelse(is.na(.x), 0, 1)))
analysis_data
saveRDS(analysis_data, file = "analysis_data.Rds")

