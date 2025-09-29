#Extraction of analysis dataset
#whether proton pump inhibitors (PPIs) increase subsequent all-cause mortality.
install.packages("consort")
install.packages("Gmisc")
library(tidyverse)
library(consort)
library(Gmisc)
library(dplyr)
library(lubridate)
#1. import dataset

# Make a list of all file paths and file names
files <- list.files("/Users/jiyeoh/Desktop/PPI_motality/data/Assessment_sample", full.names = TRUE, pattern = ".csv")
filenames <- str_to_lower(str_remove(str_remove(tools::file_path_sans_ext(basename(files)), "_assessment_25"), "Sim_"))

# Apply the read_csv function to all files and save the output as one big list
data <- lapply(files, readr::read_csv)
names(data) <- filenames

sapply(data, function(x) sapply(x, class))

# Specify which columns should be factors
factor_vars <- c("contacttype","gender","eth5","strength","ses_person")
# For all datasets, across any of the above specified columns, convert to factors
data <- map(data, ~.x %>% mutate(across(any_of(factor_vars), as_factor)))
levels(data$ses$ses_person)
data$ses$ses_person <- factor(data$ses$ses_person, levels = c("Least Deprived (1)", "2", "3", "4", "Most Deprived (5)"))
levels(data$ses$ses_person)

#. import codelists
files <- list.files("/Users/jiyeoh/Desktop/PPI_motality/data/Codelist", full.names = TRUE, pattern = "codes.csv")
filenames <- str_to_lower(str_remove(tools::file_path_sans_ext(basename(files)), "_codes"))

# Apply the read_csv function to all files and save the output as one big list
codes <- lapply(files, readr::read_csv)
names(codes) <- filenames

data$patient %>%
  summary()
data$patient %>%
  summarise(n_rows = n(),
            n_patients = n_distinct(id))
data$patient %>%
  group_by(gender) %>%
  summarise(n = n()) %>%
  mutate(perc = prop.table(n))
# remoove impluasable covariates
bmi_data <- data$clinic %>% 
  filter(entity==17) %>%
  inner_join(data$other, by="otherid") %>%
  rename(bmi=data3, id=id.x, bmi_date=eventdate) %>%
  filter(!is.na(bmi)) %>%
  select(id, bmi, bmi_date)  %>%
  arrange(id, bmi_date)
hist(bmi_data$bmi)
height_data <- data$clinic %>% 
  filter(entity ==18) %>%
  inner_join(data$other, by="otherid") %>%
  rename(height_m=data1, id=id.x, height_date=eventdate) %>%
  filter(!is.na(height_m)) %>%
  select(id, height_m, height_date) %>%
  arrange(id, height_date)
hist(height_data$height_m)

weight_data <- data$clinic %>% 
  filter(entity ==17) %>%
  inner_join(data$other, by="otherid") %>%
  rename(weight_kg=data1, id=id.x, weight_date=eventdate) %>%
  filter(!is.na(weight_kg)) %>%
  select(id, weight_kg, weight_date)

hist(weight_data$weight_kg)

height_restrict <- height_data[between(height_data$height_m, 1.20,2.15),]
weight_restrict <- weight_data[weight_data$weight_kg>=30,]
bmi_restrict <- bmi_data[between(bmi_data$bmi, 5, 200),]
par(mfrow=c(2,2)) 
hist(bmi_restrict$bmi)
hist(weight_restrict$weight_kg)
hist(height_restrict$height_m)

############### Part1. Extract analysis data set ############### 
#--------------2. Identify target patiets(prescrived to ppi or h2ra)------------

#2.1  Extract all PPI prescriptions
ppis <- data$prescription %>% 
  inner_join(codes$ppi, by="prescode") %>%
  mutate(ppi=1)

#2.2 Extract all H2RA prescriptions
h2ras<- data$prescription %>% 
  inner_join(codes$h2ra, by="prescode") %>%
  mutate(ppi=0)

#2.3  Combine PPI and H2RA prescriptions into one list
ppis_h2ras<-rbind(ppis, h2ras)
#2.4 inner join with cohort dataset+ppi_h2ra data
cohort <- ppis_h2ras %>%  
  arrange(id, eventdate) %>% 
  inner_join(data$patient[c("id","gender")], by="id")%>%
  filter(!duplicated(id)) # Take the top row per patient (i.e. earliest prescription date)
nrow(cohort) #82,639 patients prescribed either ppi or h2ra


#--------------3. Apply exclusion criteria --------------



#3.1 prescription less than one year after registration
cohort <- cohort %>% 
  left_join(data$patient[c("id", "start")], by="id") %>% 
  filter(eventdate > start+365.25) #...then keep only rows where the eventdate is later than the registration date + 1 year
nrow(cohort)
#3.2 remove patients or whom the first PPI/H2RA prescription was before 20 April 1991 or after 20 April 2016
cohort <- cohort %>% 
  filter(eventdate >= as.Date("1998-04-20") & eventdate <= as.Date("2016-04-20"))
nrow(cohort)
#2.3 filter male (exclude female)
cohort <- cohort %>% 
  filter(gender=="Male")
nrow(cohort)
#2.4 exclude under 35 years old when firstly prescribed to ppi or h2ra

#2.4.1 set dob to 15th June
data$patient <- data$patient %>%
  mutate(dob = ymd(paste0(yob, "-06-15")))
#2.4.2 join dob and filter <35 yrs
cohort <- cohort %>%
  left_join(data$patient %>% select(id, dob), by = "id") %>%
  # Keep only rows where the prescription date is after the 35th birthday
  filter(eventdate > dob + years(35))
nrow(cohort) #15,298
#3.0 recorded year of birth, sex and ethnicity
cohort <- cohort %>% 
  inner_join(data$patient %>% select(id, yob, gender, eth5), by = "id") %>%
  filter(!is.na(yob) & !is.na(gender) & !is.na(eth5))
nrow(cohort) #15,298 (no excluded in this step)

#missing BMI data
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



#--------------4. Allocate to exposure(ppi=1) and comparison(h2ra=0) group
#2.4.5 exposure(PPI) and comparison(H2RA)group 
ppi_cohort<-cohort%>%
  filter(ppi==1)
nrow(ppi_cohort)

h2ra_cohort<-cohort %>%
  filter(ppi==0)
nrow(h2ra_cohort)


#2.5. save RDS
saveRDS(cohort, file = "cohort after exclusion criteria.Rds")

#3. flowchart


# --- Prerequisite: Ensure the 'dob' column exists in your patient data ---
data$patient <- data$patient %>%
  mutate(dob = ymd(paste0(yob, "-06-15")))

# --- Step 2. Build flowchart dataframe ---
flowchart_df <- ppis_h2ras %>%
  arrange(id, eventdate) %>%
  filter(!duplicated(id)) %>% # keep first prescription only
  left_join(data$patient, by = "id") %>%
  mutate(
    # ... (previous exclusion steps remain the same) ...
    
    excluded_reg = if_else(eventdate <= start + years(1), "Registration < 1 year", NA_character_),
    remaining_after_reg = if_else(is.na(excluded_reg), "Remaining after registration screening", NA_character_),
    
    excluded_period = if_else(!is.na(remaining_after_reg) & 
                                (eventdate < as.Date("1998-04-20") | eventdate > as.Date("2016-04-20")),
                              "Prescription out of dates", NA_character_),
    remaining_after_period = if_else(is.na(excluded_period) & !is.na(remaining_after_reg),
                                     "Remaining after period screening", NA_character_),
    
    excluded_missing = if_else(!is.na(remaining_after_period) &
                                 (is.na(yob) | is.na(gender) | is.na(eth5)),
                               "Missing demographic data", NA_character_),
    remaining_after_missing = if_else(is.na(excluded_missing) & !is.na(remaining_after_period), 
                                      "Remaining after missing data screening", NA_character_),
    
    excluded_gender = if_else(!is.na(remaining_after_missing) & gender != "Male",
                              "Female", NA_character_),
    remaining_after_gender = if_else(is.na(excluded_gender) & !is.na(remaining_after_missing), 
                                     "Remaining after gender screening", NA_character_),
    
    excluded_age = if_else(!is.na(remaining_after_gender) & eventdate <= dob + years(35),
                           "Age < 35 years", NA_character_),
    remaining_after_age = if_else(is.na(excluded_age) & !is.na(remaining_after_gender), 
                                  "Remaining after age screening", NA_character_),
    
    # --- CORRECTED BMI EXCLUSION LOGIC ---
    excluded_bmi = if_else(!is.na(remaining_after_age) & !(id %in% bmi$id),
                           "Missing BMI data", NA_character_),
    
    remaining_after_bmi = if_else(is.na(excluded_bmi) & !is.na(remaining_after_age),
                                  "Final cohort for analysis", NA_character_),
    
    # Allocation group based on the final remaining cohort
    allocation_group = if_else(!is.na(remaining_after_bmi),
                               if_else(ppi == 1, "Allocated to PPI Group", "Allocated to H2RA Group"),
                               NA_character_)
  )

# --- Step 3. Properly name orders vector ---
orders <- c(
  "id"                     = "First PPI or H2RA prescription",
  "excluded_reg"           = "Excluded: Insufficient Registration",
  "remaining_after_reg"    = "Prescribed at least 1 year after registration",
  "excluded_period"        = "Excluded: Out of observation dates",
  "remaining_after_period" = "Remaining after observation date exclusion criteria",
  "excluded_missing"       = "Excluded: Missing Demographics",
  "remaining_after_missing"= "Remaining after demographic criteria",
  "excluded_gender"        = "Excluded: Female",
  "remaining_after_gender" = "Remaining after gender criteria (Male)",
  "excluded_age"           = "Excluded: Prescribed before 35th Birthday",
  "remaining_after_age"    = "Remaining after age exclusion criteria",
  "excluded_bmi"           = "Excluded: Missing BMI data",
  "remaining_after_bmi"    = "Final cohort for analysis",
  "allocation_group"       = "Exposure group"
)

# --- Step 4. Generate the plot ---
flow <- consort_plot(
  data = flowchart_df,
  orders = orders,
  side_box = c("excluded_reg", "excluded_period", "excluded_missing", "excluded_gender", "excluded_age", "excluded_bmi"),
  allocation = "allocation_group"
)

plot(flow)
