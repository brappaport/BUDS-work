## ----echo=TRUE, results='hide', message=FALSE---------------------------------
    options(width=80, set.seed=312) #Set width
    rm(list=ls())     #Remove everything from environment
    cat("\014")       #Clear Console


## ----echo=TRUE, results='hide', message=FALSE---------------------------------
  library(knitr)      #allows rmarkdown files
  library(haven)      #helps import stata
  library(questionr)  #allows lookfor function
  library(tidyverse)  #plotting/cleaning, etc.
  library(broom)      #nice statistical output
  library(here)       #nice file paths
  library(expss)      #labeling variables/values
  library(psych)      #used for statistical analyses
  library(ggplot2)    #creates plots
  library(Hmisc)
  library(workflowr)  #helps with workflow

  here::i_am("management/data01_BUDS.Rmd")
  
here <- here::here


## -----------------------------------------------------------------------------
# Import data from Columbia University
BUDS_cleaning01_columbia <- read.csv(here("../_rawdata/Columbia/SP_Self-Report_Baseline (3.17.21)_March 6, 2023_13.46.csv"), header=TRUE)
BUDS_cleaning01_columbia[BUDS_cleaning01_columbia$id_1_i=="1008","id_1_i"] <- "1108" # Per Emma, subject 1108 mistakenly entered as 1008 but confirmed the date matches their baseline session

BUDS_cleaning02_columbia <- read.csv(here("../_rawdata/Columbia/SP_Self-Report_Baseline (9.2020)_March 1, 2023_07.26.csv"), header=TRUE)

BUDS_cleaning03_columbia <- bind_rows(BUDS_cleaning01_columbia, BUDS_cleaning02_columbia)


## -----------------------------------------------------------------------------
BUDS_cleaning01_nw1 <- read.csv(here("../_rawdata/Northwestern/SP Self-Report Baseline 9001-9012.csv"), header=TRUE)
BUDS_cleaning02_nw1 <- BUDS_cleaning01_nw1[-(1),]; rm("BUDS_cleaning01_nw1")

BUDS_cleaning01_nw2 <- read.csv(here("../_rawdata/Northwestern/SP Self-Report Baseline 9013-9038.csv"), header=TRUE)
BUDS_cleaning02_nw2 <- BUDS_cleaning01_nw2[-(1),]; rm("BUDS_cleaning01_nw2")

BUDS_cleaning01_nw3 <- read.csv(here("../_rawdata/Northwestern/SP Self-Report Baseline 9039-9100.csv"), header=TRUE)
BUDS_cleaning02_nw3 <- BUDS_cleaning01_nw3[-(1),]; rm("BUDS_cleaning01_nw3")

BUDS_cleaning02_nw <- bind_rows(BUDS_cleaning02_nw1, BUDS_cleaning02_nw2, BUDS_cleaning02_nw3)


## -----------------------------------------------------------------------------
# demo_data <- readRDS(here("../_rawdata/demographics_questionnaire_5.14.24.RDS")) %>%
#   mutate(id_1_i= as.character(subjectID)) %>%
#   dplyr::select(id_1_i, dob, starts_with("demo_child_"), ethnicity, sex, medsCurrent, cis, gender)


## -----------------------------------------------------------------------------
BUDS_cleaning02 <- bind_rows(BUDS_cleaning03_columbia, BUDS_cleaning02_nw)
  # left_join(demo_data, by="id_1_i")

BUDS_cleaning02 <- BUDS_cleaning02 %>%
  mutate(ID = as.integer(id_1_i)) %>%
  filter(!is.na(ID)) %>% # Remove subject IDs with strings attached (e.g., "out of date" or "old")
  filter(ID!=1073) # Can remove subjects 1073 and 1008 because they did not complete EEG

# Which subjects have more than 1 row of data?
BUDS_cleaning02[duplicated(BUDS_cleaning02$ID),"ID"]

 # Per Sarah Sarkes, for the STRAIN, 9042 was mis-entered as 9024 and 9067 was mis-entered as 9072, for 9024 the completion date should be 6/16/2021, and the correct date for 9042 entered as 9024 would be 11/9/2021. For 9072, the completion date should be 6/13/2022, and 9067 entered as 9072 should have the completion date of 5/21/2022.
strain_data <- read.csv(here("../_rawdata/Columbia-NW_SocialProcesses_Lifetime_04-05-23.csv")) %>%
  dplyr::select(ID, StressCT, StressTH)
strain_data <- subset(strain_data, ID != "test" & ID != "testing" & ID != "testdata" & ID != "999" & ID != "9999")

strain_data[strain_data$ID==9024,"ID"][2] <- "9042"
strain_data[strain_data$ID==9072,"ID"][1] <- "9067"

BUDS_cleaning02_with_strain <- merge(BUDS_cleaning02, strain_data, by="ID")


## -----------------------------------------------------------------------------
save(BUDS_cleaning02, file=here("data/BUDS_cleaning02.RData"))
save(BUDS_cleaning02_with_strain, file=here("data/BUDS_cleaning02_with_strain.RData"))

