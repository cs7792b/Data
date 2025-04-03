# Load necessary libraries
library(tidyverse)
library(dplyr)
library(lme4)
library(MuMIn)
library(tidyr)
library(ggplot2)
library(broom.mixed)
library(cowplot)
library(metafor)
library(forestplot)
library(reshape2)
library(lmerTest)
library(vcd)
library(knitr)
library(kableExtra)
library(tibble)
library(stringr)
library(beanplot)
library(car)
library(MuMIn)
library(influence.ME)
library(ggeffects)
library(patchwork)
library(grid)
library(ggeffects)
#

# study 123 has pre-post design, not factorial. I.e. 4 specific controls
# needs to be treated specially in analysis (see variable Treatment)
#
# ExStream 2021 is a regression design and needs to be analysed differently, has been removed
#
# study 165 not considered because mismatch between functions and organisms: microinvertebrates not directly related to photosynthesis,
# study 186 removed because it is the only macrophyte study
#
# Studies 15 and 18 removed as no taxon richness reported
#
# Take into account multiple EFs per organism group (e.g. leaf breakdown), only consider once
# Exclude studies with only biomass EF, given that it is only 3 studies.
 setwd("")

# Load data
data1 <- read.csv("Effects_biodiversity_loss_Data1.csv", sep = ",", header = TRUE, stringsAsFactors = FALSE)
data <- read.csv("Effects_biodiversity_loss_Data2.csv", sep = ",", header = TRUE, stringsAsFactors = FALSE, na.strings = c("NA"))

#calculate number of studies included
num_unique_study_IDs <- length(unique(data$study_ID))
num_unique_study_IDs
#### Data Correction and Preparation ####

# Split string with ID and remove Recovery variable and treatments from ExStream study
get_first_part <- function(x) {
  strsplit(x, "_")[[1]][1]
}
data1$ID_2 <- unlist(lapply(data1$ID_name, get_first_part))

data_a <- data %>%
  filter(!(stress_four_cat == "Recovery" & treat_stress_four == "Yes") %>% replace_na(FALSE)) %>%
  mutate(
    across(c(stress_four_cat, treat_stress_four), ~ ifelse(stress_four_cat == "Recovery", NA, .))
  )

# Check for duplicates
dups <- data_a %>%
  select(
    study_ID, long, lat, start_month, stress_one, treat_stress_one, unit_stress_one,
    stress_two, treat_stress_two, unit_stress_two, stress_three, treat_stress_three,
    unit_stress_three, stress_four, treat_stress_four, unit_stress_four, time_point,
    tax_group, EF_identity, meanEF
  ) %>%
  duplicated()
sum(dups)

# Identify Controls and Add via Left Join #

Controls_1 <- data1 %>%
  filter(stressor_identity == "stress_one", treatment_control == "C") %>%
  rename(control_stress_one = treatment_control) %>%
  select(-c(ID_name, stressor_identity))
Controls_2 <- data1 %>%
  filter(stressor_identity == "stress_two", treatment_control == "C") %>%
  rename(control_stress_two = treatment_control) %>%
  select(-c(ID_name, stressor_identity))
Controls_3 <- data1 %>%
  filter(stressor_identity == "stress_three", treatment_control == "C") %>%
  rename(control_stress_three = treatment_control) %>%
  select(-c(ID_name, stressor_identity))
Controls_4 <- data1 %>%
  filter(stressor_identity == "stress_four", treatment_control == "C") %>%
  rename(control_stress_four = treatment_control) %>%
  select(-c(ID_name, stressor_identity))

# Spatial joins
j1 <- left_join(data_a, Controls_1, join_by(treat_stress_one == stressor_level, stress_one == stressor_value, study_ID == ID_2))
j2 <- left_join(j1, Controls_2, join_by(treat_stress_two == stressor_level, stress_two == stressor_value, study_ID == ID_2))
j3 <- left_join(j2, Controls_3, join_by(treat_stress_three == stressor_level, stress_three == stressor_value, study_ID == ID_2))
j4 <- left_join(j3, Controls_4, join_by(treat_stress_four == stressor_level, stress_four == stressor_value, study_ID == ID_2))

# Assign control
data_fin <- j4 %>%
  mutate(
    control_count = rowSums(select(., control_stress_one, control_stress_two, control_stress_three, control_stress_four) == "C", na.rm = TRUE)
  ) %>%
  group_by(study_ID, tax_group, EF_identity, lat) %>%
  mutate(overall_control = ifelse(control_count == max(control_count, na.rm = TRUE), "Yes", "No")) %>%
  ungroup()

#### add treatment columns ####
# Filter for treatments in data1 for each stressor and create the treatment columns
Treatment_1 <- data1 %>%
  filter(stressor_identity == "stress_one", treatment_control == "T") %>%
  rename(treatment_stress_one = treatment_control) %>%
  select(-c(ID_name, stressor_identity))
Treatment_2 <- data1 %>%
  filter(stressor_identity == "stress_two", treatment_control == "T") %>%
  rename(treatment_stress_two = treatment_control) %>%
  select(-c(ID_name, stressor_identity))
Treatment_3 <- data1 %>%
  filter(stressor_identity == "stress_three", treatment_control == "T") %>%
  rename(treatment_stress_three = treatment_control) %>%
  select(-c(ID_name, stressor_identity))
Treatment_4 <- data1 %>%
  filter(stressor_identity == "stress_four", treatment_control == "T") %>%
  rename(treatment_stress_four = treatment_control) %>%
  select(-c(ID_name, stressor_identity))

# Spatial joins for treatment columns
j5 <- left_join(j4, Treatment_1, join_by(treat_stress_one == stressor_level, stress_one == stressor_value, study_ID == ID_2))
j6 <- left_join(j5, Treatment_2, join_by(treat_stress_two == stressor_level, stress_two == stressor_value, study_ID == ID_2))
j7 <- left_join(j6, Treatment_3, join_by(treat_stress_three == stressor_level, stress_three == stressor_value, study_ID == ID_2))
j8 <- left_join(j7, Treatment_4, join_by(treat_stress_four == stressor_level, stress_four == stressor_value, study_ID == ID_2))

# Final dataset with both control and treatment columns
data_fin <- j8 %>%
  mutate(
    control_count = rowSums(select(., control_stress_one, control_stress_two, control_stress_three, control_stress_four) == "C", na.rm = TRUE),
    treatment_count = rowSums(select(., treatment_stress_one, treatment_stress_two, treatment_stress_three, treatment_stress_four) == "T", na.rm = TRUE)
  ) %>%
  group_by(study_ID, tax_group, EF_identity, lat) %>%
  mutate(
    overall_control = ifelse(control_count == max(control_count, na.rm = TRUE), "Yes", "No"),
    overall_treatment = ifelse(treatment_count == max(treatment_count, na.rm = TRUE), "Yes", "No")
  ) %>%
  ungroup()

# write.csv(data_fin, "test_join_control_treatment.csv", row.names = FALSE)

# Filter out studies because of different design or because of missing richness information
data_fin_2 <- data_fin %>%
  filter(!study_ID %in% c("ES2021", "123", "165", "186", "15", "18"))

# Filter out rows with Enyzme_activity as EF class, given that it has to few cases...
data_fin_2 <- data_fin_2[data_fin_2$EF_class != "Enzyme_activity", ]
# remove "biofilm" stressor (no stressor in fact, but different stages of succession)
data_fin_2 <- data_fin_2 |> 
  mutate(control_stress_four = if_else(stress_four_cat == "Biofilm", NA, control_stress_four)) |>
  mutate(stress_four_cat = if_else(stress_four_cat == "Biofilm", NA, stress_four_cat))

#### Analysis start ####

# Count the number of different EF_class values for each combination of study_ID and tax_group_class
ef_class_counts <- data_fin_2 %>%
  group_by(study_ID, tax_group_class) %>%
  summarise(num_EF_class = n_distinct(EF_class), .groups = "drop")

# Step 1: Delete rows with multiple EF_classes
multi_ef <- data_fin_2 %>%
  group_by(study_ID, tax_group_class) %>%
  filter(n_distinct(EF_class) > 1) %>%
  ungroup()

prioritize_ef <- function(df, priorities) {
  for (priority in priorities) {
    if (any(df$EF_class == priority)) {
      return(df %>% filter(EF_class == priority))
    }
  }
  return(df %>% filter(FALSE))
}

filtered_multi_ef <- multi_ef %>%
  group_by(study_ID, tax_group_class) %>%
  group_modify(~ {
    if (.y$tax_group_class == "Algae") {
      prioritize_ef(.x, c("Production", "Photosynthesis", "Enzyme_activity"))
    } else if (.y$tax_group_class == "Macroinvertebrates") {
      prioritize_ef(.x, c("Leaf_decomposition", "biomass"))
    } else if (.y$tax_group_class == "Zooplankton") {
      prioritize_ef(.x, c("biomass"))
    } else if (.y$tax_group_class == "Microorganisms") {
      prioritize_ef(.x, c("Leaf_decomposition", "Production", "Biomass", "Enzyme_activity"))
    } else {
      .x
    }
  }) %>%
  ungroup()

# Combine the filtered multi_ef with the rest of the data
data_fin_2_one_EF <- data_fin_2 %>%
  filter(!paste(study_ID, tax_group_class) %in% paste(multi_ef$study_ID, multi_ef$tax_group_class)) %>%
  bind_rows(filtered_multi_ef)

# delete time_point = 0
data_fin_2_one_EF <- data_fin_2_one_EF %>%
  filter(time_point != 0)

# delete time point 42 for study 59 because it is an extreme outlier#
data_fin_2_one_EF <- data_fin_2_one_EF %>%
  filter(!(study_ID == 59 & time_point == 42.0))

# Create column ID
data_fin_2_one_EF <- data_fin_2_one_EF %>%
  mutate(ID = paste(study_ID, tax_group_class, tax_group, long, lat, start_month, Year, time_point, EF_identity, sep = "_"))

# colnames(data_fin_2_one_EF)

# Assign for compatibility with older code
data_max_richness <- data_fin_2_one_EF

# Create column active_stressors
data_max_richness <- data_max_richness %>%
  rowwise() %>%
  mutate(control_count = sum(!is.na(c(control_stress_one, control_stress_two, control_stress_three)))) %>%
  ungroup()

overall_control_counts <- data_max_richness %>%
  filter(overall_control == "Yes") %>%
  select(ID, overall_control_count = control_count)


data_max_richness <- data_max_richness %>%
  left_join(overall_control_counts, by = "ID") %>%
  mutate(active_stressors = overall_control_count - control_count) %>%
  select(-overall_control_count)

#### Transform different measures of variance to 1SD ####
data_max_richness <- data_max_richness %>%
  mutate(
    sd_richness = case_when(
      unit_variationTGr == "1SD" ~ variationTGr,
      unit_variationTGr == "1SE" ~ variationTGr * sqrt(sampsizeTGr),
      unit_variationTGr == "2SE" ~ (variationTGr / 2) * sqrt(sampsizeTGr),
      unit_variationTGr == "95CI" ~ (variationTGr / 2) * sqrt(sampsizeTGr) / 1.96,
      TRUE ~ NA_real_
    ),
    sd_EF = case_when(
      unit_variationEF %in% c("1SD", NA) ~ variationEF,
      unit_variationEF == "1SE" ~ variationEF * sqrt(sampsizeEF),
      unit_variationEF == "2SE" ~ (variationEF / 2) * sqrt(sampsizeEF),
      unit_variationEF == "95CI" ~ (variationEF / 2) * sqrt(sampsizeEF) / 1.96,
      TRUE ~ NA_real_
    ),
    sd_richness = ifelse(sd_richness < 0.01, NA, sd_richness),
    sd_EF = ifelse(sd_EF < 0.01, NA, sd_EF)
  )

#### Replace 0 or very small non-negative values with 10% of the lowest positive value of the same ID warning can be ignored ####
data_max_richness <- data_max_richness %>%
  group_by(ID) %>%
  mutate(
    min_meanEF = min(meanEF[meanEF > 0], na.rm = TRUE),
    min_richness = min(richness[richness > 0], na.rm = TRUE),
    min_meanEF = ifelse(is.infinite(min_meanEF), NA, min_meanEF),
    min_richness = ifelse(is.infinite(min_richness), NA, min_richness),
    meanEF = ifelse(meanEF >= 0 & meanEF <= 1e-7, 0.1 * min_meanEF, meanEF),
    richness = ifelse(richness >= 0 & richness <= 1e-7, 0.1 * min_richness, richness)
  ) %>%
  ungroup() %>%
  select(-min_meanEF, -min_richness)

# adjust few negative EFmean values by adding 1.5*abs(lowest value)
adjust_negative_meanEF <- function(df) {
  df %>%
    group_by(ID) %>%
    mutate(
      most_negative = min(meanEF, na.rm = TRUE),
      adjustment = ifelse(most_negative < 0, abs(most_negative) * 1.5, 0),
      meanEF = meanEF + adjustment
    ) %>%
    select(-most_negative, -adjustment) %>%
    ungroup()
}

data_max_richness <- adjust_negative_meanEF(data_max_richness)

#### alternative: delete all values 0 and negative. ####
#data_max_richness <- data_max_richness %>%
#  group_by(ID) %>%
#  filter(meanEF > 1e-7 & richness > 1e-7) %>%
#  ungroup()

#### LRR calculation ####
control_values <- data_max_richness %>%
  filter(overall_control == "Yes") %>%
  group_by(ID) %>%
  slice_max(richness, with_ties = FALSE) %>%
  select(ID, richness, EF_identity, meanEF, sd_richness, sd_EF, sampsizeTGr, sampsizeEF) %>%
  rename(
    control_richness = richness,
    control_EF = meanEF,
    control_sd_richness = sd_richness,
    control_sd_EF = sd_EF,
    control_n_richness = sampsizeTGr,
    control_n_EF = sampsizeEF
  )

data_max_richness <- data_max_richness %>%
  left_join(control_values, by = "ID")

#### calculate number of 0 and NA variation information ####

# Count entries where either variationTGr or variationEF is below 0.00001 or NA
count_variation <- sum((data_max_richness$variationTGr < 0.00001 | is.na(data_max_richness$variationTGr)) |
                         (data_max_richness$variationEF < 0.00001 | is.na(data_max_richness$variationEF)), na.rm = TRUE)

# Print the result
cat("Number of entries in variationTGr or variationEF with value below 0.00001 or NA:", count_variation, "\n")

#### test for Change in Control over time ####
data_max_richness <- data_max_richness %>%
  mutate(ID1 = paste(study_ID, tax_group_class, tax_group, long, lat, start_month, Year, unit_stress_one, unit_stress_two, unit_stress_three, unit_stress_four, EF_identity.x, sep = "_"))

data_max_richness_filtered <- data_max_richness %>%
  group_by(ID1) %>%
  filter(n_distinct(time_point) > 1) %>%
  ungroup()

data_max_richness_control <- data_max_richness_filtered %>%
  filter(overall_control == "Yes")

richness_differences <- data_max_richness_control %>%
  group_by(ID1) %>%
  arrange(ID1, time_point) %>%
  mutate(
    min_time_point = min(time_point),
    min_richness = richness[which.min(time_point)]
  ) %>%
  filter(time_point != min_time_point) %>%
  mutate(
    richness_perc_change = ((richness - min_richness) / min_richness) * 100
  ) %>%
  filter(!is.na(richness_perc_change)) %>%
  ungroup()

median(richness_differences$richness_perc_change)
mean(richness_differences$richness_perc_change)

# Create a beanplot of the richness_diff column
png("bean_plot_richness_differences_full.png", width = 800, height = 600)
par(mar = c(2, 5, 4, 2) + 0.1)

# Create the bean plot
beanplot(richness_differences$richness_perc_change,
         main = "",
         ylab = "% Richness difference",
         col = c("#FFBAD2", "#6600CC", "#8B51A8", "black"),
         las = 1,
         cex.axis = 1.5,
         cex.lab = 1.5,
         cex.main = 2,
         ylim = c(-100, 300)
)

# Close the PNG device
dev.off()

#### Calculation of LRR and Variance based on the all case method of Nakagawa et al. (2022) ####
global_CV_richness <- data_max_richness %>%
  summarise(global_CV_richness = mean(sd_richness / richness, na.rm = TRUE)) %>%
  pull(global_CV_richness)

global_CV_control_richness <- data_max_richness %>%
  summarise(global_CV_control_richness = mean(control_sd_richness / control_richness, na.rm = TRUE)) %>%
  pull(global_CV_control_richness)

global_CV_EF <- data_max_richness %>%
  summarise(global_CV_EF = mean(sd_EF / meanEF, na.rm = TRUE)) %>%
  pull(global_CV_EF)

global_CV_control_EF <- data_max_richness %>%
  summarise(global_CV_control_EF = mean(control_sd_EF / control_EF, na.rm = TRUE)) %>%
  pull(global_CV_control_EF)

# loop
df_lrr <- data_max_richness %>%
  filter(overall_control != "Yes") %>%
  mutate(
    
    # Replace 0 and NA values in the sample size columns with 1
    control_n_EF = ifelse(is.na(control_n_EF) | control_n_EF == 0, 1, control_n_EF),
    control_n_richness = ifelse(is.na(control_n_richness) | control_n_richness == 0, 1, control_n_richness),
    sampsizeTGr = ifelse(is.na(sampsizeTGr) | sampsizeTGr == 0, 1, sampsizeTGr),
    sampsizeEF = ifelse(is.na(sampsizeEF) | sampsizeEF == 0, 1, sampsizeEF)
  ) %>%
  mutate(
    
    # Calculate the coefficients of variation for richness and EF
    CV_richness = ifelse(!is.na(sd_richness), sd_richness / richness, NA_real_),
    CV_control_richness = ifelse(!is.na(control_sd_richness), control_sd_richness / control_richness, NA_real_),
    CV_EF = ifelse(!is.na(sd_EF), sd_EF / meanEF, NA_real_),
    CV_control_EF = ifelse(!is.na(control_sd_EF), control_sd_EF / control_EF, NA_real_),
    
    # Handle missing and infinite CVs by using the global average CV across the entire dataset
    CV_richness = ifelse(is.na(CV_richness) | is.infinite(CV_richness), global_CV_richness, CV_richness),
    CV_control_richness = ifelse(is.na(CV_control_richness) | is.infinite(CV_control_richness), global_CV_control_richness, CV_control_richness),
    CV_EF = ifelse(is.na(CV_EF) | is.infinite(CV_EF), global_CV_EF, CV_EF),
    CV_control_EF = ifelse(is.na(CV_control_EF) | is.infinite(CV_control_EF), global_CV_control_EF, CV_control_EF),
    
    # Calculate LRR for richness and EFmean using formula 6
    LRR_richness = log(richness / control_richness) +
      0.5 * (
        (sum(sampsizeTGr[!is.na(CV_richness) & CV_richness < 5] * CV_richness[!is.na(CV_richness) & CV_richness < 5]) /
           sum(sampsizeTGr[!is.na(CV_richness) & CV_richness < 5]))^2 / sampsizeTGr -
          (sum(control_n_richness[!is.na(CV_control_richness) & CV_control_richness < 5] * CV_control_richness[!is.na(CV_control_richness) & CV_control_richness < 5]) /
             sum(control_n_richness[!is.na(CV_control_richness) & CV_control_richness < 5]))^2 / control_n_richness
      ),
    LRR_EFmean = log(meanEF / control_EF) +
      0.5 * (
        (sum(sampsizeEF[!is.na(CV_EF) & CV_EF < 5] * CV_EF[!is.na(CV_EF) & CV_EF < 5]) /
           sum(sampsizeEF[!is.na(CV_EF) & CV_EF < 5]))^2 / sampsizeEF -
          (sum(control_n_EF[!is.na(CV_control_EF) & CV_control_EF < 5] * CV_control_EF[!is.na(CV_control_EF) & CV_control_EF < 5]) /
             sum(control_n_EF[!is.na(CV_control_EF) & CV_control_EF < 5]))^2 / control_n_EF
      ),
    
    # Calculate the variance of LRR using formula 7
    var_LRR_richness =
      ((sum(sampsizeTGr[!is.na(CV_richness) & CV_richness < 5] * CV_richness[!is.na(CV_richness) & CV_richness < 5]) /
          sum(sampsizeTGr[!is.na(CV_richness) & CV_richness < 5]))^2 / sampsizeTGr) +
      ((sum(control_n_richness[!is.na(CV_control_richness) & CV_control_richness < 5] * CV_control_richness[!is.na(CV_control_richness) & CV_control_richness < 5]) /
          sum(control_n_richness[!is.na(CV_control_richness) & CV_control_richness < 5]))^2 / control_n_richness) +
      ((sum(sampsizeTGr[!is.na(CV_richness) & CV_richness < 5] * CV_richness[!is.na(CV_richness) & CV_richness < 5]) / sum(sampsizeTGr[!is.na(CV_richness) & CV_richness < 5]))^4 / (2 * sampsizeTGr^2)) +
      ((sum(control_n_richness[!is.na(CV_control_richness) & CV_control_richness < 5] * CV_control_richness[!is.na(CV_control_richness) & CV_control_richness < 5]) / sum(control_n_richness[!is.na(CV_control_richness) & CV_control_richness < 5]))^4 / (2 * control_n_richness^2)),
    var_LRR_EFmean =
      ((sum(sampsizeEF[!is.na(CV_EF) & CV_EF < 5] * CV_EF[!is.na(CV_EF) & CV_EF < 5]) /
          sum(sampsizeEF[!is.na(CV_EF) & CV_EF < 5]))^2 / sampsizeEF) +
      ((sum(control_n_EF[!is.na(CV_control_EF) & CV_control_EF < 5] * CV_control_EF[!is.na(CV_control_EF) & CV_control_EF < 5]) /
          sum(control_n_EF[!is.na(CV_control_EF) & CV_control_EF < 5]))^2 / control_n_EF) +
      ((sum(sampsizeEF[!is.na(CV_EF) & CV_EF < 5] * CV_EF[!is.na(CV_EF) & CV_EF < 5]) / sum(sampsizeEF[!is.na(CV_EF) & CV_EF < 5]))^4 / (2 * sampsizeEF^2)) +
      ((sum(control_n_EF[!is.na(CV_control_EF) & CV_control_EF < 5] * CV_control_EF[!is.na(CV_control_EF) & CV_control_EF < 5]) / sum(control_n_EF[!is.na(CV_control_EF) & CV_control_EF < 5]))^4 / (2 * control_n_EF^2))
  )

# Check for Inf or -Inf values in the resulting dataframe
cat(
  "Number of Inf/-Inf values in CV_EF, CV_control_EF, CV_control_richness, CV_richness:",
  sum(is.infinite(df_lrr$CV_EF) | is.infinite(df_lrr$CV_control_EF) | is.infinite(df_lrr$CV_control_richness) | is.infinite(df_lrr$CV_richness)), "\n"
)

#### create histograms of number of stressor levels per stressor ####
df_lrr_factor <- df_lrr %>%
  group_by(study_ID, tax_group, EF_identity.x, lat) %>%
  # Step 1: Transform the columns treat_stress_one, treat_stress_two, treat_stress_three to factors
  mutate(
    treat_stress_one = as.factor(treat_stress_one),
    treat_stress_two = as.factor(treat_stress_two),
    treat_stress_three = as.factor(treat_stress_three)
  ) %>%
  # Step 2: Calculate the number of factor levels for each stressor, excluding NA values
  summarise(
    levels_treat_stress_one = n_distinct(treat_stress_one, na.rm = TRUE),
    levels_treat_stress_two = n_distinct(treat_stress_two, na.rm = TRUE),
    levels_treat_stress_three = n_distinct(treat_stress_three, na.rm = TRUE)
  )

hist(df_lrr_factor$levels_treat_stress_one)
hist(df_lrr_factor$levels_treat_stress_two)
hist(df_lrr_factor$levels_treat_stress_three)

# Create an overall histogram
combined_data <- c(
  df_lrr_factor$levels_treat_stress_one,
  df_lrr_factor$levels_treat_stress_two,
  df_lrr_factor$levels_treat_stress_three
)

# frequency of each level

# Remove NA values from the combined data
combined_data_no_na_zero <- combined_data[!is.na(combined_data) & combined_data != 0]

frequency_table <- table(combined_data_no_na_zero)

percent_table <- prop.table(frequency_table) * 100

# Print the frequency table
print(frequency_table)

# Print the percentage table
print(percent_table)

png("levels_stressors_histogram.png", width = 720, height = 720)
par(cex = 1.6, las = 1)
hist(combined_data_no_na_zero,
     breaks = c(1:11 + 0.5), las = 1,
     main = "",
     xlab = "Number of treatment levels",
     col = "lightblue",
     border = "black",
     xlim = c(1.5, 12),
     ylim = c(0, 120),
     xaxt = "n"
)
axis(side = 1, at = seq(2, 12, 1))
dev.off()


png("levels_stressors_histogram.png", width = 1800, height = 1800, res = 300)  #
par(cex = 1.6, las = 1)

hist(combined_data_no_na_zero,
     breaks = c(1:11 + 0.5),
     main = "",
     xlab = "Number of treatment levels",
     col = "grey70",  
     border = "black",
     xlim = c(1.5, 12),
     ylim = c(0, 120),
     xaxt = "n"
)
axis(side = 1, at = seq(2, 12, 1))

dev.off()



#### Group Stressors to Stressor Groups ####

#Habitat and biotic: Disease, Predation, Artificial plant, Bed disturbance, Flow, Sediment, Turbulence, Light, Ultraviolet radiation, Drought, Precipitation
#Nutrients: Food, Nutrients
#Water quality and toxic: Antimicrobial, Insecticide, Micropollutant, Pesticide, Acidification, Metal, Nanoparticles, Sulphur, Oxygen, Salinity, CO2, Temperature

distinct_values <- lapply(df_lrr[, c("stress_one_cat", "stress_two_cat", "stress_three_cat")], unique)

#rename Microorganisms in Heterotrophic microorganisms
df_lrr_imp <- transform(df_lrr, tax_group_class = ifelse(tax_group_class == "Microorganisms", "Heterotrophic microorganisms", tax_group_class))

# Group these stressors 
habitat_biotic <- c("Disease", "Predation", "Artificial_plant", "Bed_disturbance", "Flow", "Sediment", "Light", "UVR", "Drought", "Precipitation", "Turbulence")
water_quality_and_toxic <- c("Acidification", "Metal", "Nanoparticles", "Sulphur", "Oxygen", "Salinity", "CO2", "Temperature", "Antimicrobial", "Insecticide", "Micropollutants", "Pesticide")    
nutrient <- c("Food", "Nutrient")

# loop also over stress four 
df_lrr_imp[, c("stress_one_cat", "stress_two_cat", "stress_three_cat", "stress_four_cat")] <- lapply(df_lrr_imp[, c("stress_one_cat", "stress_two_cat", "stress_three_cat", "stress_four_cat")], function(x) {
  x[x %in% habitat_biotic] <- "habitat_biotic"
  x[x %in% water_quality_and_toxic] <- "Water_quality_and_toxicant"
  x[x %in% nutrient] <- "Nutrient"
  return(x)
})

# function to count number of active stressors in a category
category_counting <- function(stress1, stress2, stress3, stress4, control1, control2, control3, control4, cat){
  .stress1 <- stress1 == cat & is.na(control1)
  .stress2 <- stress2 == cat & is.na(control2)
  # na values cause problems
  .stress3 <- if_else(is.na(stress3), F, stress3 == cat & is.na(control3))
  .stress4 <- if_else(is.na(stress4), F, stress4 == cat & is.na(control4))
  .stress1 + .stress2 + .stress3 + .stress4
}

df_lrr_imp <- df_lrr_imp |> 
  # create a count column for each stressor class 
  mutate(nutrient = category_counting(stress_one_cat, stress_two_cat, stress_three_cat, stress_four_cat,
                                      control_stress_one, control_stress_two, control_stress_three, control_stress_four, 
                                      "Nutrient"),
         habitat_biotic = category_counting(stress_one_cat, stress_two_cat, stress_three_cat, stress_four_cat,
                                            control_stress_one, control_stress_two, control_stress_three, control_stress_four, 
                                            "habitat_biotic"),
         water_quality_and_toxic = category_counting(stress_one_cat, stress_two_cat, stress_three_cat, stress_four_cat,
                                                     control_stress_one, control_stress_two, control_stress_three, control_stress_four, 
                                                     "Water_quality_and_toxicant")) |>
  mutate(n_stressors = habitat_biotic + water_quality_and_toxic + nutrient)


df_lrr_imp |> group_by(n_stressors) |> summarize(n = n()) 
# exclude cases with no stressors (caused by biofilm being regarded as no stressor) 
df_lrr_imp <- df_lrr_imp |>
  filter(n_stressors > 0)

# add information on combination of stressor categories
.nut <- sapply(df_lrr_imp$nutrient, function(n) paste(rep("nut", n), collapse = "_")) # pastes nutrient together
# for each time it occurs as an active stressor in a row
.hb <- sapply(df_lrr_imp$habitat_biotic, function(n) paste(rep("hb", n), collapse = "_"))
.wqt <- sapply(df_lrr_imp$water_quality_and_toxic, function(n) paste(rep("wqt", n), collapse = "_"))

df_lrr_imp$stressor_combination <- str_c(.nut, .hb, .wqt, sep = "_") |> 
  # remove _ if its at the start, end or followed by another _
  str_remove("^_+") |> 
  str_remove("_+$") |>
  str_remove("_(?=_)") 

# remove enzyme activity and collapse biomass to prediction for microbes
#df_lrr_imp <- df_lrr_imp |> 
#  filter(EF_class != "Enzyme_activity") |>
#  mutate(EF_class = if_else(EF_class == "Biomass" & tax_group_class == "Heterotrophic microorganisms", "Production", EF_class))

#### take mean LRR Richness and EF of highest treatments  ####

# keep only highest treatments
df_lrr_imp_highest_1 <- df_lrr_imp %>%
  mutate(
    # Count the number of "T" in the treatment columns
    treatment_T_count = rowSums(select(., treatment_stress_one, treatment_stress_two, treatment_stress_three, treatment_stress_four) == "T", na.rm = TRUE)
  ) %>%
  # Keep only rows where active_stressors matches the number of "T"
  filter(n_stressors == treatment_T_count)

# calculate the mean of these values (to group information from different time points)
df_lrr_imp_highest <- df_lrr_imp_highest_1 %>%
  group_by(study_ID, tax_group_class, lat, EF_identity.x, control_stress_one, control_stress_two, control_stress_four, control_stress_three, unit_stress_four, unit_stress_one, unit_stress_two, unit_stress_three) %>%
  summarize(
    across(everything(), first), # Keeps the first value of all other columns
    LRR_richness = mean(LRR_richness, na.rm = TRUE),
    LRR_EFmean = mean(LRR_EFmean, na.rm = TRUE)
  ) %>%
  ungroup()


## instead of mean LRR, take max LRR
#df_lrr_imp_highest <- df_lrr_imp_highest_1 %>%
# group_by(study_ID, tax_group_class, lat, EF_identity.x, control_stress_one, control_stress_two, control_stress_four, control_stress_three, unit_stress_four, unit_stress_one, unit_stress_two, unit_stress_three) %>%
# slice_max(abs(LRR_richness), with_ties = FALSE) %>% # Selects the row with the maximum absolute difference from 1
#  ungroup()


#save this version for the MDR calculation later 
df_lrr_MDR <- df_lrr_imp_highest
# get overview on number of cases
df_lrr_imp_highest |> 
  group_by(stressor_combination, n_stressors) |>
  summarize(n = n()) |>
  arrange(n_stressors) 

df_lrr_imp_highest |> 
  group_by(tax_group_class, EF_class) |>
  summarize(n = n()) 

#including number of unique studies
df_lrr_imp_highest |> 
  group_by(tax_group_class, EF_class) |> 
  summarize(
    n = n(), 
    n_studies = n_distinct(study_ID)  # Count unique study IDs
  )


table_s6 <- df_lrr_imp_highest |> 
  group_by(stressor_combination, tax_group_class) |>
  summarize(n = n())

# Model with combinations that have n > 4
df_lrr_imp_subset <- df_lrr_imp_highest |>
  filter(!(stressor_combination %in% c("nut_nut", "hb_hb_hb", "nut_wqt_wqt", "wqt_wqt_wqt"))) |>
  mutate(EF_class = factor(EF_class),
         tax_group_class = factor(tax_group_class),
         stressor_combination = factor(stressor_combination))

#rename stressor combinations
df_lrr_imp_subset <- df_lrr_imp_subset %>%
  mutate(stressor_combination = case_when(
    stressor_combination == "hb" ~ "Habitat",
    stressor_combination == "nut" ~ "Nutrient",
    stressor_combination == "wqt" ~ "Water quality",
    stressor_combination == "hb_hb" ~ "Habitat_Habitat",
    stressor_combination == "hb_wqt" ~ "Habitat_Water quality",
    stressor_combination == "nut_hb" ~ "Nutrient_Habitat",
    stressor_combination == "nut_wqt" ~ "Nutrient_Water quality",
    stressor_combination == "wqt_wqt" ~ "Water quality_Water quality",
    stressor_combination == "hb_wqt_wqt" ~ "Habitat_Water quality_Water quality",
    stressor_combination == "nut_hb_hb" ~ "Nutrient_Habitat_Habitat",
    stressor_combination == "nut_hb_wqt" ~ "Nutrient_Habitat_Water quality",
    TRUE ~ stressor_combination  # Keep other values unchanged
  ))


#### calculate cramers v ####

# Preprocess the dataframe: Select relevant columns and ensure factors
df_lrr_imp_subset_clean <- df_lrr_imp_subset %>%
  dplyr::select(EF_class, tax_group_class, stressor_combination) %>%
  na.omit() %>%
  dplyr::mutate(dplyr::across(where(is.character), as.factor))  # Convert character columns to factors

# Function to compute Cramér's V
cramers_v <- function(x, y) {
  tbl <- table(x, y)
  chi2 <- chisq.test(tbl)$statistic
  n <- sum(tbl)
  min_dim <- min(dim(tbl)) - 1
  v <- sqrt(chi2 / (n * min_dim))
  return(v)
}

# Get a list of factor columns
factor_columns <- names(df_lrr_imp_subset_clean)

# Create a matrix to store the results
results_matrix <- matrix(NA, nrow = length(factor_columns), ncol = length(factor_columns))
rownames(results_matrix) <- factor_columns
colnames(results_matrix) <- factor_columns

# Compute Cramér's V for each pair of factors
for (i in 1:length(factor_columns)) {
  for (j in 1:length(factor_columns)) {
    if (i != j) {
      results_matrix[i, j] <- cramers_v(df_lrr_imp_subset_clean[[factor_columns[i]]], df_lrr_imp_subset_clean[[factor_columns[j]]])
    }
  }
}

# View the results
results_matrix

#overview of cases per organism group
table(df_lrr_imp_subset_clean$tax_group_class, df_lrr_imp_subset_clean$stressor_combination)

#calculate the number of studies 
num_unique_study_IDs <- length(unique(df_lrr_imp_subset$study_ID))
num_unique_study_IDs
#### set up model ####
model2_imp <- lmer(LRR_EFmean ~ LRR_richness * (EF_class/tax_group_class + n_stressors/stressor_combination) + 
                     (1|study_ID),data = df_lrr_imp_subset)
Anova(model2_imp, type = "II") 
summary(model2_imp)


reduced_model <- lmer(LRR_EFmean ~ LRR_richness * (EF_class/tax_group_class + n_stressors/stressor_combination)-LRR_richness:n_stressors:stressor_combination -LRR_richness:EF_class:tax_group_class - LRR_richness:EF_class + 
                     (1|study_ID),data = df_lrr_imp_subset)
Anova(reduced_model, type = "II")
summary(reduced_model)
str(reduced_model)

# R²
r.squaredGLMM(reduced_model)
#### plot marginal effects ####


#### Main effect of LRR_richness ####
# Generate predictions
x_seq <- seq(-1.7, 1.2, length.out = 100)

# Step 1: Weights from actual data
weights <- df_lrr_imp_subset %>%
  count(n_stressors) %>%
  mutate(weight = n / sum(n))
# Marginal effects by stressor level
pred_stressors <- ggpredict(reduced_model, terms = c("LRR_richness [x_seq]", "n_stressors"), type = "fixed")
pred_stressors$group <- as.integer(as.character(pred_stressors$group))
# Merge weights
pred_stressors <- left_join(pred_stressors, weights, by = c("group" = "n_stressors"))
# Weighted average across stressor levels
pred_richness <- pred_stressors %>%
  group_by(x) %>%
  summarise(
    predicted = sum(predicted * weight),
    conf.low = sum(conf.low * weight),
    conf.high = sum(conf.high * weight),
    .groups = "drop"
  )

data_points <- data.frame(
  x = df_lrr_imp_subset$LRR_richness,
  y = df_lrr_imp_subset$LRR_EFmean
)

#number of stressors
nd_stressors <- expand.grid(
  LRR_richness = seq(min(df_lrr_imp_subset$LRR_richness), 
                     max(df_lrr_imp_subset$LRR_richness), 
                     length.out = 100),
  n_stressors = levels(df_lrr_imp_subset$n_stressors),
  EF_class = levels(df_lrr_imp_subset$EF_class)[1], # Reference level
  tax_group_class = levels(df_lrr_imp_subset$tax_group_class)[1], # Reference level
  stressor_combination = levels(df_lrr_imp_subset$stressor_combination)[1] # Reference level
)

# Use ggpredict to calculate marginal effects for n_stressors
pred_stressors <- ggpredict(reduced_model, terms = c("LRR_richness [x_seq]", "n_stressors"))

# Filter prediction data to the desired x range
x_range <- c(-1.7, 1.2)
pred_richness <- pred_richness[pred_richness$x >= x_range[1] & pred_richness$x <= x_range[2], ]
pred_stressors <- pred_stressors[pred_stressors$x >= x_range[1] & pred_stressors$x <= x_range[2], ]

# Shared axis settings
x_limits <- c(-1.8, 1.3)
x_breaks <- c(-1, 0, 1)
y_limits <- c(-3.65, 3.65)
y_breaks <- c(-2, 0, 2)

# --- Plot 1: Combined stressors (A) ---
plot1 <- ggplot(pred_richness, aes(x = x, y = predicted)) +
  geom_line(size = 0.6, color = "#8B4513") +
  geom_ribbon(aes(ymin = conf.low, ymax = conf.high), fill = "#8B4513", alpha = 0.2) +
  geom_point(
    data = data_points,
    aes(x = x, y = y),
    shape = 21, fill = "#8B4513", color = "white",
    size = 1.5, stroke = 0.4, alpha = 0.7
  ) +
  labs(x = "LRR richness", y = "LRR ecosystem function") +
  scale_x_continuous(limits = x_limits, breaks = x_breaks) +
  scale_y_continuous(limits = y_limits, breaks = y_breaks) +
  theme_bw(base_size = 9) +
  theme(
    axis.title = element_text(size = 10),
    axis.text = element_text(size = 8),
    plot.margin = margin(5, 5, 0, 5)
  ) +
  annotate("text", x = -1.8, y = 3.35, label = "A", fontface = "bold", size = 4)

# --- Plot 2: Stressor-specific lines (B) ---
plot2 <- ggplot(pred_stressors, aes(x = x, y = predicted, color = factor(group), fill = factor(group))) +
  geom_ribbon(aes(ymin = conf.low, ymax = conf.high), alpha = 0.2, color = NA, show.legend = FALSE) +
  geom_line(size = 0.6) +
  scale_color_manual(values = c("1" = "#1f78b4", "2" = "#c51b8a", "3" = "#d62728")) +
  scale_fill_manual(values = c("1" = "blue", "2" = "#c51b8a", "3" = "#d62728")) +
  labs(
    x = "LRR richness",
    y = "LRR ecosystem function",
    color = "Number of stressors",
    fill = "Number of stressors"
  ) +
  scale_x_continuous(limits = x_limits, breaks = x_breaks) +
  scale_y_continuous(limits = y_limits, breaks = y_breaks) +
  theme_bw(base_size = 9) +
  theme(
    legend.position = "bottom",
    legend.direction = "horizontal",
    legend.spacing = unit(0, "mm"),         
    legend.spacing.y = unit(0, "mm"),      
    legend.margin = margin(0, 0, 0, 0),     
    legend.key.height = unit(0, "mm"),      
    legend.text = element_text(margin = margin(t = 0, b = 0)),  
    axis.title = element_text(size = 10),
    axis.text = element_text(size = 8),
    plot.margin = margin(5, 5, 1, 5)        
  ) +
  annotate("text", x = -1.8, y = 3.35, label = "B", fontface = "bold", size = 4)

# Combine
combined_plot <- plot1 / plot2 +
  plot_layout(heights = c(1, 1), guides = "collect") &
  theme(legend.position = "bottom")

# Save combined figure
ggsave("combined_marginal_effects_A_B_updated.png", plot = combined_plot,
       width = 82, height = 130, units = "mm", dpi = 500)



# plot with observations
x_seq <- seq(-1.7, 1.2, length.out = 100)
# Generate predictions for different stressor levels
pred_stressors <- ggpredict(reduced_model, terms = c("LRR_richness [x_seq]", "n_stressors"))

# Create a dataset with original points, including n_stressors for coloring
data_points <- data.frame(
  x = df_lrr_imp_subset$LRR_richness,
  y = df_lrr_imp_subset$LRR_EFmean,
  n_stressors = df_lrr_imp_subset$n_stressors  
)

# Ensure n_stressors is a factor
data_points$n_stressors <- factor(data_points$n_stressors, levels = c("1", "2", "3"))

# Define shared axis settings
x_range <- c(-1.7, 1.2)  
x_limits <- c(-1.8, 1.3)  
x_breaks <- c(-1, 0, 1)    
y_limits <- c(-3.65, 3.65) 
y_breaks <- c(-2, 0, 2)    

# Filter prediction data to the desired x range
pred_richness <- pred_richness[pred_richness$x >= x_range[1] & pred_richness$x <= x_range[2], ]
pred_stressors <- pred_stressors[pred_stressors$x >= x_range[1] & pred_stressors$x <= x_range[2], ]

# Plot with updated axis limits for observations and predictions
combined_plot <- ggplot() +
  geom_ribbon(data = pred_stressors, aes(x = x, ymin = conf.low, ymax = conf.high, fill = group), 
              alpha = 0.2, color = NA, show.legend = FALSE) +
  geom_line(data = pred_stressors, aes(x = x, y = predicted, color = group), size = 0.6) +
  geom_point(data = data_points, aes(x = x, y = y, color = n_stressors), size = 1.5, alpha = 0.7) +
  scale_color_manual(
    values = c("1" = "#1f78b4", "2" = "#c51b8a", "3" = "#d62728"),
    name = "Number of stressors"
  ) +
  scale_fill_manual(
    values = c("1" = "#1f78b4", "2" = "#c51b8a", "3" = "#d62728"),
    name = "Number of stressors"
  ) +
  scale_x_continuous(limits = x_limits, breaks = x_breaks) +
  scale_y_continuous(limits = y_limits, breaks = y_breaks) +
  theme_bw(base_size = 9) +
  labs(
    x = "LRR richness", 
    y = "LRR ecosystem function"
  ) +
  theme(
    legend.position = "bottom",
    legend.direction = "horizontal",
    legend.spacing = unit(0, "mm"),         
    legend.spacing.y = unit(0, "mm"),       
    legend.margin = margin(0, 0, 0, 0),     
    legend.key.height = unit(0, "mm"),      
    legend.text = element_text(margin = margin(t = 0, b = 0)),  
    axis.title = element_text(size = 10),
    axis.text = element_text(size = 8),
    plot.margin = margin(5, 5, 3, 5)        
  ) 

# Save plot
ggsave("Number_stressors_with_observations_final.png", plot = combined_plot,
       width = 82, height = 65, units = "mm", dpi = 500)



#### Interaction_Effect_EFtype_Organisms ####


# Define consistent colors for organism groups
organism_colors <- c(
  "Heterotrophic microorganisms" = "#F8766D",
  "Zooplankton" = "#C77CFF",
  "Macroinvertebrates" = "#00BFC4",
  "Algae" = "#7CAE00"
)

# Calculate marginal effects for EF_class × tax_group_class interaction
pred_ef_tax <- ggpredict(reduced_model, terms = c("EF_class", "tax_group_class"))

# Keep only meaningful combinations
pred_ef_tax <- pred_ef_tax %>%
  filter(
    (x == "Biomass" & group %in% c("Zooplankton", "Heterotrophic microorganisms")) |
      (x == "Leaf_decomposition" & group %in% c("Macroinvertebrates", "Heterotrophic microorganisms")) |
      (x == "Photosynthesis" & group == "Algae") |
      (x == "Production" & group %in% c("Heterotrophic microorganisms", "Algae"))
  )

# Rename ecosystem function for plotting
pred_ef_tax$x <- gsub("Leaf_decomposition", "Decomposition", pred_ef_tax$x)

# Set legend order
pred_ef_tax$group <- factor(pred_ef_tax$group,
                            levels = c("Heterotrophic microorganisms", "Algae", "Zooplankton", "Macroinvertebrates"))
#plot
plot_ef_tax <- ggplot(pred_ef_tax, aes(x = x, y = predicted, color = group)) +
  geom_point(position = position_dodge(width = 0.8), size = 2.5) +
  geom_errorbar(aes(ymin = conf.low, ymax = conf.high),
                position = position_dodge(width = 0.8),
                width = 0.3, size = 0.7) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
  scale_color_manual(values = organism_colors, name = NULL) +
  labs(
    x = NULL,
    y = "LRR ecosystem function"
  ) +
  theme_bw(base_size = 9) +
  theme(
    axis.title = element_text(size = 10),
    axis.text.x = element_text(size = 10, color = "black"),  
    axis.text.y = element_text(size = 10, color = "black"),  
    legend.position = "top",
    legend.text = element_text(size = 8),
    legend.spacing = unit(0, "mm"),
    legend.margin = margin(0, 0, -5, 0),
    legend.spacing.x = unit(2, "mm"),
    plot.margin = margin(5, 5, 5, 5)
  )

# Save the updated version
ggsave("Interaction_Effect_EFtype_Organisms.png", plot = plot_ef_tax,
       dpi = 500, width = 130, height = 64, units = "mm")



#### stressor combinations ####

# Predict values
pred_stressor_comb <- ggpredict(reduced_model, terms = c("n_stressors", "stressor_combination"))

# Keep only valid stressor combinations (1 underscore = 2 stressors, etc.)
valid_pred_stressor_comb <- pred_stressor_comb %>%
  filter(str_count(as.character(group), "_") == (x - 1))

# Custom color scheme
colors_stressors <- c(
  # 1 stressor (blueish)
  "Habitat" = "#1f78b4",
  "Nutrient" = "#6baed6",
  "Water quality" = "#a6cee3",
  
  # 2 stressors (pinkish tones)
  "Habitat_Habitat" = "#e78ac3",
  "Habitat_Water quality" = "#fbb4ae",
  "Nutrient_Habitat" = "#fa9fb5",
  "Nutrient_Water quality" = "#fdbb84",
  "Water quality_Water quality" = "#f2b5d4",
  
  # 3 stressors (strong red tones)
  "Habitat_Water quality_Water quality" = "#b2182b",
  "Nutrient_Habitat_Habitat" = "#d73027",
  "Nutrient_Habitat_Water quality" = "#ef3b2c"
)

# Factor order
valid_pred_stressor_comb$group <- factor(valid_pred_stressor_comb$group, levels = names(colors_stressors))


# Plot
plot_stressor_comb <- ggplot(valid_pred_stressor_comb, aes(x = x, y = predicted, color = group)) +
  geom_point(position = position_dodge(width = 0.8), size = 2.5) +
  geom_errorbar(aes(ymin = conf.low, ymax = conf.high),
                position = position_dodge(width = 0.8),
                width = 0.3, size = 0.7) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
  scale_color_manual(values = colors_stressors, name = NULL) +
  labs(
    x = "Number of stressors",
    y = "LRR ecosystem function"
  ) +
  theme_bw(base_size = 10) +
  theme(
    axis.title = element_text(size = 11),
    axis.text = element_text(size = 9),
    
    # Legend placement and spacing
    legend.position = "top",
    legend.text = element_text(size = 6.5, margin = margin(r = -3)),
    legend.key.width = unit(0.6, "lines"),
    legend.key.height = unit(0.6, "lines"),
    legend.spacing.x = unit(0.5, "mm"),
    legend.spacing.y = unit(0, "mm"),
    legend.margin = margin(0, 0, 0, 0),
    legend.box.spacing = unit(0.5, "mm"),
    
    # Layout margins (← more space left & right)
    plot.margin = margin(t = 2, r = 5, b = 5, l = 5)
  )

# Save
ggsave("Interaction_Effect_StressorCombination.png", plot = plot_stressor_comb,
       dpi = 500, width = 130, height = 75, units = "mm")


#### model validation ####
# plot residuals
plot(reduced_model, type = c("p", "smooth")) #residuals look ok

# Extract residuals
residuals <- residuals(reduced_model)
# Histogram of residuals
hist(residuals, breaks = 30, main = "Histogram of Residuals", xlab = "Residuals") # looks okayish with light tail to negative residuals
# Q-Q plot
qqnorm(residuals)
qqline(residuals, col = "red") # looks okayish except for tails
# test for outliers
std_residuals <- rstudent(reduced_model)
# Plot standardized residuals
plot(std_residuals, main = "Standardized Residuals")
abline(h = c(-3, 3), col = "red", lty = 2)  # only few outliers

outliers <- which(abs(std_residuals) > 3)
df_lrr_imp_subset[outliers, ]  # study 118 critical... and maybe 62a..

#analysis without outliers yields similar results
df_lrr_imp_subset_clean <- df_lrr_imp_subset[-outliers, ]
model2_imp2 <- lmer(LRR_EFmean ~ LRR_richness * (EF_class/tax_group_class + n_stressors/stressor_combination) + 
                     (1|study_ID),data = df_lrr_imp_subset_clean)
Anova(model2_imp2, type = "II") 
reduced_model2 <- lmer(LRR_EFmean ~ LRR_richness * (EF_class/tax_group_class + n_stressors/stressor_combination)-LRR_richness:n_stressors:stressor_combination - LRR_richness:EF_class -LRR_richness:EF_class:tax_group_class + 
                        (1|study_ID),data = df_lrr_imp_subset_clean)
Anova(reduced_model2, type = "II")


# R²
r.squaredGLMM(reduced_model)

hist(df_lrr_imp_subset$LRR_richness)
hist(df_lrr_imp_subset$LRR_EFmean)



#### analysis for additive, antagonistic and synergistic effects ####

# preparation of data - calculation of deviance from additivity

# idea: all stressor combinations - for studies with 2 stressors, just stressor 1 and 2, for studies with 3 stressors, combination 1+2, 2+3, 1+3

# Function to identify the "status" of a stressor

#### create table for testing ####

# Function to identify the "status" of a stressor
identify_stressor_status <- function(control_col, treat_col) {
  ifelse(!is.na(control_col) & control_col == "C", "Control",
         ifelse(!is.na(treat_col), "Active", "Non-existent")
  )
}

# Apply the function to identify stressor status
df_lrr_MDR <- df_lrr_MDR %>%
  mutate(
    Stressor1_Status = identify_stressor_status(control_stress_one, treat_stress_one),
    Stressor2_Status = identify_stressor_status(control_stress_two, treat_stress_two),
    Stressor3_Status = identify_stressor_status(control_stress_three, treat_stress_three)
  )

# Create the new dataframe without Variance columns and with separate mean columns for each stressor
new_df <- data.frame(
  ID = character(), study_ID = character(), Combination = character(),
  Expected_richness_LRR = numeric(), Observed_richness_LRR = numeric(), Difference_richness = numeric(),
  Expected_EF_LRR = numeric(), Observed_EF_LRR = numeric(), Difference_EF = numeric(),
  Mean_LRR_richness_Stressor1 = numeric(), Mean_LRR_richness_Stressor2 = numeric(),
  Mean_LRR_richness_Stressor3 = numeric(), Mean_LRR_richness_Stressor1_2 = numeric(),
  Mean_LRR_richness_Stressor1_3 = numeric(), Mean_LRR_richness_Stressor2_3 = numeric(),
  Mean_LRR_EFmean_Stressor1 = numeric(), Mean_LRR_EFmean_Stressor2 = numeric(),
  Mean_LRR_EFmean_Stressor3 = numeric(), Mean_LRR_EFmean_Stressor1_2 = numeric(),
  Mean_LRR_EFmean_Stressor1_3 = numeric(), Mean_LRR_EFmean_Stressor2_3 = numeric(),
  stringsAsFactors = FALSE
)

# Process each ID
for (id in unique(df_lrr_MDR$ID)) {
  study_data <- df_lrr_MDR %>% filter(ID == id)
  
  # Extract study_ID
  study_id <- first(study_data$study_ID)
  
  # Calculate mean LRR for individual stressors
  mean_LRR_richness_Stressor1 <- study_data %>%
    filter(Stressor1_Status == "Active" & Stressor2_Status == "Control" & Stressor3_Status == "Control") %>%
    summarise(mean(LRR_richness, na.rm = TRUE)) %>%
    pull()
  
  mean_LRR_richness_Stressor2 <- study_data %>%
    filter(Stressor2_Status == "Active" & Stressor1_Status == "Control" & Stressor3_Status == "Control") %>%
    summarise(mean(LRR_richness, na.rm = TRUE)) %>%
    pull()
  
  mean_LRR_richness_Stressor3 <- study_data %>%
    filter(Stressor3_Status == "Active" & Stressor1_Status == "Control" & Stressor2_Status == "Control") %>%
    summarise(mean(LRR_richness, na.rm = TRUE)) %>%
    pull()
  
  # Calculate mean LRR for combinations of stressors
  mean_LRR_richness_Stressor1_2 <- study_data %>%
    filter(Stressor1_Status == "Active" & Stressor2_Status == "Active" & Stressor3_Status == "Control") %>%
    summarise(mean(LRR_richness, na.rm = TRUE)) %>%
    pull()
  
  mean_LRR_richness_Stressor1_3 <- study_data %>%
    filter(Stressor1_Status == "Active" & Stressor3_Status == "Active" & Stressor2_Status == "Control") %>%
    summarise(mean(LRR_richness, na.rm = TRUE)) %>%
    pull()
  
  mean_LRR_richness_Stressor2_3 <- study_data %>%
    filter(Stressor2_Status == "Active" & Stressor3_Status == "Active" & Stressor1_Status == "Control") %>%
    summarise(mean(LRR_richness, na.rm = TRUE)) %>%
    pull()
  
  # Similarly for EFmean
  mean_LRR_EFmean_Stressor1 <- study_data %>%
    filter(Stressor1_Status == "Active" & Stressor2_Status == "Control" & Stressor3_Status == "Control") %>%
    summarise(mean(LRR_EFmean, na.rm = TRUE)) %>%
    pull()
  
  mean_LRR_EFmean_Stressor2 <- study_data %>%
    filter(Stressor2_Status == "Active" & Stressor1_Status == "Control" & Stressor3_Status == "Control") %>%
    summarise(mean(LRR_EFmean, na.rm = TRUE)) %>%
    pull()
  
  mean_LRR_EFmean_Stressor3 <- study_data %>%
    filter(Stressor3_Status == "Active" & Stressor1_Status == "Control" & Stressor2_Status == "Control") %>%
    summarise(mean(LRR_EFmean, na.rm = TRUE)) %>%
    pull()
  
  mean_LRR_EFmean_Stressor1_2 <- study_data %>%
    filter(Stressor1_Status == "Active" & Stressor2_Status == "Active" & Stressor3_Status == "Control") %>%
    summarise(mean(LRR_EFmean, na.rm = TRUE)) %>%
    pull()
  
  mean_LRR_EFmean_Stressor1_3 <- study_data %>%
    filter(Stressor1_Status == "Active" & Stressor3_Status == "Active" & Stressor2_Status == "Control") %>%
    summarise(mean(LRR_EFmean, na.rm = TRUE)) %>%
    pull()
  
  mean_LRR_EFmean_Stressor2_3 <- study_data %>%
    filter(Stressor2_Status == "Active" & Stressor3_Status == "Active" & Stressor1_Status == "Control") %>%
    summarise(mean(LRR_EFmean, na.rm = TRUE)) %>%
    pull()
  
  # Check if the study has 2 or 3 stressors
  has_stressor3 <- any(study_data$Stressor3_Status != "Non-existent")
  
  if (!has_stressor3) {
    # 2 stressors
    observed_richness_LRR <- study_data %>%
      filter(Stressor1_Status == "Active" & Stressor2_Status == "Active") %>%
      summarise(Observed_richness_LRR = mean(LRR_richness, na.rm = TRUE)) %>%
      pull(Observed_richness_LRR)
    
    expected_richness_LRR <- sum(
      study_data %>% filter(Stressor1_Status == "Active" & Stressor2_Status == "Control") %>% summarise(mean(LRR_richness, na.rm = TRUE)) %>% pull(),
      study_data %>% filter(Stressor2_Status == "Active" & Stressor1_Status == "Control") %>% summarise(mean(LRR_richness, na.rm = TRUE)) %>% pull()
    )
    
    difference_richness <- observed_richness_LRR - expected_richness_LRR
    
    observed_EF_LRR <- study_data %>%
      filter(Stressor1_Status == "Active" & Stressor2_Status == "Active") %>%
      summarise(Observed_EF_LRR = mean(LRR_EFmean, na.rm = TRUE)) %>%
      pull(Observed_EF_LRR)
    
    expected_EF_LRR <- sum(
      study_data %>% filter(Stressor1_Status == "Active" & Stressor2_Status == "Control") %>% summarise(mean(LRR_EFmean, na.rm = TRUE)) %>% pull(),
      study_data %>% filter(Stressor2_Status == "Active" & Stressor1_Status == "Control") %>% summarise(mean(LRR_EFmean, na.rm = TRUE)) %>% pull()
    )
    
    difference_EF <- observed_EF_LRR - expected_EF_LRR
    
    # Calculate separate mean LRR values for each stressor
    mean_LRR_richness_Stressor1 <- study_data %>%
      filter(Stressor1_Status == "Active" & Stressor2_Status == "Control") %>%
      summarise(mean(LRR_richness, na.rm = TRUE)) %>%
      pull()
    
    mean_LRR_richness_Stressor2 <- study_data %>%
      filter(Stressor2_Status == "Active" & Stressor1_Status == "Control") %>%
      summarise(mean(LRR_richness, na.rm = TRUE)) %>%
      pull()
    
    mean_LRR_EFmean_Stressor1 <- study_data %>%
      filter(Stressor1_Status == "Active" & Stressor2_Status == "Control") %>%
      summarise(mean(LRR_EFmean, na.rm = TRUE)) %>%
      pull()
    
    mean_LRR_EFmean_Stressor2 <- study_data %>%
      filter(Stressor2_Status == "Active" & Stressor1_Status == "Control") %>%
      summarise(mean(LRR_EFmean, na.rm = TRUE)) %>%
      pull()
    
    # Add the new row to the dataframe
    new_df <- rbind(new_df, data.frame(
      ID = id, study_ID = study_id, Combination = "1+2",
      Expected_richness_LRR = expected_richness_LRR, Observed_richness_LRR = observed_richness_LRR, Difference_richness = difference_richness,
      Expected_EF_LRR = expected_EF_LRR, Observed_EF_LRR = observed_EF_LRR, Difference_EF = difference_EF,
      Mean_LRR_richness_Stressor1 = mean_LRR_richness_Stressor1, Mean_LRR_richness_Stressor2 = mean_LRR_richness_Stressor2,
      Mean_LRR_richness_Stressor3 = NA, # No Stressor 3 in this case
      Mean_LRR_richness_Stressor1_2 = NA, # No combination
      Mean_LRR_richness_Stressor1_3 = NA, # No combination
      Mean_LRR_richness_Stressor2_3 = NA, # No combination
      Mean_LRR_EFmean_Stressor1 = mean_LRR_EFmean_Stressor1, Mean_LRR_EFmean_Stressor2 = mean_LRR_EFmean_Stressor2,
      Mean_LRR_EFmean_Stressor3 = NA, # No Stressor 3 in this case
      Mean_LRR_EFmean_Stressor1_2 = NA, # No combination
      Mean_LRR_EFmean_Stressor1_3 = NA, # No combination
      Mean_LRR_EFmean_Stressor2_3 = NA
    )) # No combination
  } else {
    # 3 stressors, create three combinations
    combinations <- list(
      list(c("Stressor1_Status", "Stressor2_Status"), "1+2"),
      list(c("Stressor1_Status", "Stressor3_Status"), "1+3"),
      list(c("Stressor2_Status", "Stressor3_Status"), "2+3")
    )
    
    for (combo in combinations) {
      stressors <- combo[[1]]
      label <- combo[[2]]
      
      # Use pre-calculated combined mean LRR values for observed richness
      observed_richness_LRR <- case_when(
        label == "1+2" ~ mean_LRR_richness_Stressor1_2,
        label == "1+3" ~ mean_LRR_richness_Stressor1_3,
        label == "2+3" ~ mean_LRR_richness_Stressor2_3
      )
      
      observed_EF_LRR <- case_when(
        label == "1+2" ~ mean_LRR_EFmean_Stressor1_2,
        label == "1+3" ~ mean_LRR_EFmean_Stressor1_3,
        label == "2+3" ~ mean_LRR_EFmean_Stressor2_3
      )
      
      expected_richness_LRR <- case_when(
        label == "1+2" ~ sum(mean_LRR_richness_Stressor1, mean_LRR_richness_Stressor2, na.rm = TRUE),
        label == "1+3" ~ sum(mean_LRR_richness_Stressor1, mean_LRR_richness_Stressor3, na.rm = TRUE),
        label == "2+3" ~ sum(mean_LRR_richness_Stressor2, mean_LRR_richness_Stressor3, na.rm = TRUE)
      )
      
      expected_EF_LRR <- case_when(
        label == "1+2" ~ sum(mean_LRR_EFmean_Stressor1, mean_LRR_EFmean_Stressor2, na.rm = TRUE),
        label == "1+3" ~ sum(mean_LRR_EFmean_Stressor1, mean_LRR_EFmean_Stressor3, na.rm = TRUE),
        label == "2+3" ~ sum(mean_LRR_EFmean_Stressor2, mean_LRR_EFmean_Stressor3, na.rm = TRUE)
      )
      
      difference_richness <- observed_richness_LRR - expected_richness_LRR
      difference_EF <- observed_EF_LRR - expected_EF_LRR
      
      # Add the new row to the dataframe
      new_df <- rbind(new_df, data.frame(
        ID = paste0(id, "_", label), study_ID = study_id, Combination = label,
        Expected_richness_LRR = expected_richness_LRR, Observed_richness_LRR = observed_richness_LRR, Difference_richness = difference_richness,
        Expected_EF_LRR = expected_EF_LRR, Observed_EF_LRR = observed_EF_LRR, Difference_EF = difference_EF,
        Mean_LRR_richness_Stressor1 = mean_LRR_richness_Stressor1, Mean_LRR_richness_Stressor2 = mean_LRR_richness_Stressor2,
        Mean_LRR_richness_Stressor3 = mean_LRR_richness_Stressor3,
        Mean_LRR_richness_Stressor1_2 = mean_LRR_richness_Stressor1_2,
        Mean_LRR_richness_Stressor1_3 = mean_LRR_richness_Stressor1_3,
        Mean_LRR_richness_Stressor2_3 = mean_LRR_richness_Stressor2_3,
        Mean_LRR_EFmean_Stressor1 = mean_LRR_EFmean_Stressor1, Mean_LRR_EFmean_Stressor2 = mean_LRR_EFmean_Stressor2,
        Mean_LRR_EFmean_Stressor3 = mean_LRR_EFmean_Stressor3,
        Mean_LRR_EFmean_Stressor1_2 = mean_LRR_EFmean_Stressor1_2,
        Mean_LRR_EFmean_Stressor1_3 = mean_LRR_EFmean_Stressor1_3,
        Mean_LRR_EFmean_Stressor2_3 = mean_LRR_EFmean_Stressor2_3
      ))
    }
  }
}

# Add new columns for LRR_Richness_S1, LRR_Richness_S2, LRR_EF_S1, and LRR_EF_S2 based on combinations
new_df <- new_df %>%
  mutate(
    
    # For richness
    LRR_Richness_S1 = case_when(
      Combination == "1+2" ~ Mean_LRR_richness_Stressor1,
      Combination == "1+3" ~ Mean_LRR_richness_Stressor1,
      Combination == "2+3" ~ Mean_LRR_richness_Stressor2
    ),
    LRR_Richness_S2 = case_when(
      Combination == "1+2" ~ Mean_LRR_richness_Stressor2,
      Combination == "1+3" ~ Mean_LRR_richness_Stressor3,
      Combination == "2+3" ~ Mean_LRR_richness_Stressor3
    ),
    
    # For EFmean
    LRR_EF_S1 = case_when(
      Combination == "1+2" ~ Mean_LRR_EFmean_Stressor1,
      Combination == "1+3" ~ Mean_LRR_EFmean_Stressor1,
      Combination == "2+3" ~ Mean_LRR_EFmean_Stressor2
    ),
    LRR_EF_S2 = case_when(
      Combination == "1+2" ~ Mean_LRR_EFmean_Stressor2,
      Combination == "1+3" ~ Mean_LRR_EFmean_Stressor3,
      Combination == "2+3" ~ Mean_LRR_EFmean_Stressor3
    )
  )

# Remove rows with NaN values
new_df <- new_df %>%
  filter(!is.na(Expected_richness_LRR) & !is.na(Observed_richness_LRR) & !is.na(LRR_Richness_S1))

colnames(new_df)

# Remove the old 'Mean_LRR' columns as they are no longer needed
new_df <- new_df %>%
  select(
    -Mean_LRR_richness_Stressor1, -Mean_LRR_richness_Stressor2, -Mean_LRR_richness_Stressor3,
    -Mean_LRR_EFmean_Stressor1, -Mean_LRR_EFmean_Stressor2, -Mean_LRR_EFmean_Stressor3, -Mean_LRR_richness_Stressor1_2, -Mean_LRR_richness_Stressor1_3, -Mean_LRR_richness_Stressor2_3, -Mean_LRR_EFmean_Stressor1_2, -Mean_LRR_EFmean_Stressor1_3, -Mean_LRR_EFmean_Stressor2_3
  )

# Display the updated dataframe
new_df <- new_df %>%
  mutate(
    global_CV_richness = global_CV_richness,
    global_CV_control_richness = global_CV_control_richness,
    global_CV_EF = global_CV_EF,
    global_CV_control_EF = global_CV_control_EF
  )

unique(new_df$study_ID)
unique(df_lrr$study_ID)
colnames(new_df)

# Clean the dataframe by removing rows with NA/NaN values
clean_df <- new_df

# Extract additional information and merge it
additional_info <- df_lrr %>%
  group_by(ID) %>%
  summarise(
    country = first(country),
    system = first(system),
    habitat = first(habitat),
    Year = first(Year),
    EF_class = first(EF_class),
    stress_one = first(stress_one),
    stress_one_cat = first(stress_one_cat),
    stress_two = first(stress_two),
    stress_two_cat = first(stress_two_cat),
    stress_three = first(stress_three),
    stress_three_cat = first(stress_three_cat),
    tax_group_class = first(tax_group_class)
  )

# Extract the ID from clean_df
clean_df <- clean_df %>%
  mutate(Base_ID = gsub("(_1\\+2|_1\\+3|_2\\+3)$", "", ID))

# Merge the additional information
final_df <- clean_df %>%
  left_join(additional_info, by = c("Base_ID" = "ID"))

# Create the Stressor1_new and Stressor2_new columns
final_results <- final_df %>%
  mutate(
    Stressor1_new = case_when(
      Combination == "1+2" ~ stress_one_cat,
      Combination == "1+3" ~ stress_one_cat,
      Combination == "2+3" ~ stress_two_cat,
      TRUE ~ NA_character_
    ),
    Stressor2_new = case_when(
      Combination == "1+2" ~ stress_two_cat,
      Combination == "1+3" ~ stress_three_cat,
      Combination == "2+3" ~ stress_three_cat,
      TRUE ~ NA_character_
    )
  ) %>%
  select(-starts_with("stress_")) # Remove merged columns if no longer needed


#### create MDR_corrected (for synergism and antagonism categorization) and MDR (for correlation) + filter rows so that we use only cases where at least 1 stressor has a level of 1/4 of the CV ####
final_results <- final_results %>%
  mutate(
    # Calculate MDR_richness_corrected
    MDR_richness_corrected = ifelse(
      (abs(LRR_Richness_S1) > 0.25 * global_CV_richness | abs(LRR_Richness_S2) > 0.25 * global_CV_richness) |
        (abs(LRR_Richness_S1) <= 0.25 * global_CV_richness & abs(LRR_Richness_S2) <= 0.25 * global_CV_richness & sign(LRR_Richness_S1) == sign(LRR_Richness_S2)),
      ifelse(
        pmax(abs(LRR_Richness_S1), abs(LRR_Richness_S2)) == abs(LRR_Richness_S1) & LRR_Richness_S1 >= 0 |
          pmax(abs(LRR_Richness_S1), abs(LRR_Richness_S2)) == abs(LRR_Richness_S2) & LRR_Richness_S2 >= 0,
        exp(Observed_richness_LRR - (LRR_Richness_S1 + LRR_Richness_S2)),
        exp((Observed_richness_LRR - (LRR_Richness_S1 + LRR_Richness_S2)) * -1)
      ),
      NA
    ),
    
    # Calculate MDR_richness
    MDR_richness = ifelse(
      (abs(LRR_Richness_S1) > 0.25 * global_CV_richness | abs(LRR_Richness_S2) > 0.25 * global_CV_richness) |
        (abs(LRR_Richness_S1) <= 0.25 * global_CV_richness & abs(LRR_Richness_S2) <= 0.25 * global_CV_richness & sign(LRR_Richness_S1) == sign(LRR_Richness_S2)),
      exp(Observed_richness_LRR - (LRR_Richness_S1 + LRR_Richness_S2)),
      NA
    ),
    
    # Calculate MDR_EF_corrected
    MDR_EF_corrected = ifelse(
      (abs(LRR_EF_S1) > 0.25 * global_CV_EF | abs(LRR_EF_S2) > 0.25 * global_CV_EF) |
        (abs(LRR_EF_S1) <= 0.25 * global_CV_EF & abs(LRR_EF_S2) <= 0.25 * global_CV_EF & sign(LRR_EF_S1) == sign(LRR_EF_S2)),
      ifelse(
        pmax(abs(LRR_EF_S1), abs(LRR_EF_S2)) == abs(LRR_EF_S1) & LRR_EF_S1 >= 0 |
          pmax(abs(LRR_EF_S1), abs(LRR_EF_S2)) == abs(LRR_EF_S2) & LRR_EF_S2 >= 0,
        exp(Observed_EF_LRR - (LRR_EF_S1 + LRR_EF_S2)),
        exp((Observed_EF_LRR - (LRR_EF_S1 + LRR_EF_S2)) * -1)
      ),
      NA
    ),
    
    # Calculate MDR_EF
    MDR_EF = ifelse(
      (abs(LRR_EF_S1) > 0.25 * global_CV_EF | abs(LRR_EF_S2) > 0.25 * global_CV_EF) |
        (abs(LRR_EF_S1) <= 0.25 * global_CV_EF & abs(LRR_EF_S2) <= 0.25 * global_CV_EF & sign(LRR_EF_S1) == sign(LRR_EF_S2)),
      exp(Observed_EF_LRR - (LRR_EF_S1 + LRR_EF_S2)),
      NA
    )
  )


# percental share above 2 and below 0.5
colnames(final_results)

# Filter out rows with NA values in MDR_EF_corrected
non_na_final_results <- final_results %>%
  filter(!is.na(MDR_EF_corrected))

# Calculate the percentage above 2
percent_above_2_EF <- sum(non_na_final_results$MDR_EF_corrected > 2) / nrow(non_na_final_results) * 100

# Calculate the percentage below 0.5
percent_below_0.5_EF <- sum(non_na_final_results$MDR_EF_corrected < 0.5) / nrow(non_na_final_results) * 100

# Display the results
percent_above_2_EF
percent_below_0.5_EF

# Filter out rows with NA values in MDR_richness_corrected
non_na_final_results_rich <- final_results %>%
  filter(!is.na(MDR_richness_corrected))

# Calculate the percentage above 2 for MDR_richness_corrected
percent_above_2_rich <- sum(non_na_final_results_rich$MDR_richness_corrected > 2) / nrow(non_na_final_results_rich) * 100

# Calculate the percentage below 0.5 for MDR_richness_corrected
percent_below_0.5_rich <- sum(non_na_final_results_rich$MDR_richness_corrected < 0.5) / nrow(non_na_final_results_rich) * 100

# Display the results
percent_above_2_rich
percent_below_0.5_rich

#### Create the bean plot of MDR richness and MRD Ecosystem function ####
png("bean_plot_MDR_richness_EF_final.png", width = 1700, height = 1300, res = 300)

par(mar = c(4, 5.5, 2, 2), mgp = c(2.8, 0.8, 0), 
    cex.axis = 1.3,  # Slightly reduced from 1.5
    cex.lab = 1.5)

beanplot(final_results$MDR_richness_corrected, final_results$MDR_EF_corrected,
         names = "",
         col = list(
           c("#FFD580", "#F4A259", "#E69F00", "black"),
           c("#B3E5FC", "#81D4FA", "#56B4E9", "black")
         ),
         main = "",
         ylab = "MDR",
         side = "both",
         horizontal = FALSE,
         what = c(TRUE, TRUE, TRUE, TRUE),
         las = 1,
         yaxt = "n"
)

axis(2, at = c(0.1, 0.25, 0.5, 1, 2, 5, 10), las = 1)

abline(h = c(0.5, 2), lty = 2, col = "black", lwd = 1)

dev.off()



#### filter cases with MDR richness and MDR EF ####

# Create column Stressor_combination
# Define stressor groups
habitat_biotic <- c("Disease", "Predation", "Artificial_plant", "Bed_disturbance", "Flow", 
                    "Sediment", "Light", "UVR", "Drought", "Precipitation", "Turbulence")
water_quality_and_toxic <- c("Acidification", "Metal", "Nanoparticles", "Sulphur", "Oxygen", 
                             "Salinity", "CO2", "Temperature", "Antimicrobial", "Insecticide", 
                             "Micropollutants", "Pesticide")
nutrient <- c("Food", "Nutrient")

# Group stressors in all relevant columns
df_lrr_imp[, c("stress_one_cat", "stress_two_cat", "stress_three_cat", "stress_four_cat")] <- 
  lapply(df_lrr_imp[, c("stress_one_cat", "stress_two_cat", "stress_three_cat", "stress_four_cat")], function(x) {
    x[x %in% habitat_biotic] <- "habitat_biotic"
    x[x %in% water_quality_and_toxic] <- "Water_quality_and_toxicant"
    x[x %in% nutrient] <- "Nutrient"
    return(x)
  })

# Repeat for final_results, grouping "Stressor1_new" and "Stressor2_new"
final_results[, c("Stressor1_new", "Stressor2_new")] <- 
  lapply(final_results[, c("Stressor1_new", "Stressor2_new")], function(x) {
    x[x %in% habitat_biotic] <- "habitat_biotic"
    x[x %in% water_quality_and_toxic] <- "Water_quality_and_toxicant"
    x[x %in% nutrient] <- "Nutrient"
    return(x)
  })

# Combine and count stressor combinations
final_results$Stressor_combination <- apply(final_results[, c("Stressor1_new", "Stressor2_new")], 1, function(x) {
  paste(sort(na.omit(x)), collapse = "_+_")
})

stressor_combination_counts <- final_results %>%
  dplyr::count(Stressor_combination, sort = TRUE)

# Print results
print(stressor_combination_counts)



final_results_omit <- final_results %>%
  filter(!is.na(MDR_EF) & !is.na(MDR_richness))


#### manual backward selection MDR_EF and MDR_Richness as response ####
#replace Microorganisms with Heterotrophic microorganisms
final_results_omit$tax_group_class <- gsub(
  "Microorganisms", 
  "Heterotrophic microorganisms", 
  final_results_omit$tax_group_class
)
# EF
mod_EF <- lmer(MDR_EF_corrected ~ EF_class/tax_group_class + Stressor_combination  + (1 | study_ID),
               data = final_results_omit
)
Anova(mod_EF, type = "II")         

mod_EF_reduced <- lmer(MDR_EF_corrected ~  Stressor_combination + EF_class + (1 | study_ID),
               data = final_results_omit
)
Anova(mod_EF_reduced, type = "II")

mod_EF_reduced_2 <- lmer(MDR_EF_corrected ~  EF_class + (1 | study_ID),
               data = final_results_omit
)
Anova(mod_EF_reduced_2, type = "II")
summary(mod_EF_reduced_2)
r.squaredGLMM(mod_EF_reduced_2)

#plot ef_class effect

# Generate marginal effects for EF_class
marginal_effects <- ggpredict(mod_EF_reduced_2, terms = "EF_class")
marginal_effects$x <- gsub("Leaf_decomposition", "Leaf decomposition", marginal_effects$x)

# Create dot plot

# Rename levels if needed
marginal_effects$x <- gsub("Leaf decomposition", "Decomposition", marginal_effects$x)


# Define custom colors for each ecosystem function
ef_colors <- c(
  "Biomass" = "#8B4513",        
  "Decomposition" = "#DAA520",  
  "Photosynthesis" = "#2E8B57", 
  "Production" = "#619CFF"      
)

# Create the plot
final_plot <- ggplot(marginal_effects, aes(x = x, y = predicted, color = x)) +
  geom_point(size = 2.5) +
  geom_errorbar(aes(ymin = conf.low, ymax = conf.high), width = 0.2) +
  scale_color_manual(values = ef_colors) +
  labs(
    x = NULL,
    y = "MDR ecosystem function"
  ) +
  theme_bw(base_size = 9) +
  theme(
    legend.position = "none",
    axis.title = element_text(size = 10),
    axis.text = element_text(size = 8),
    axis.text.x = element_text(size = 8, color = "black"),
    axis.text.y = element_text(size = 8, color = "black"),
    plot.margin = margin(5, 5, 3, 5)
  )

# Save with proper journal dimensions and resolution
ggsave("MDR_EF_type_plot_final.png", plot = final_plot,
       width = 100, height = 64, units = "mm", dpi = 500)


# richness
mod_Rich <- lmer(MDR_richness_corrected ~ EF_class/tax_group_class + Stressor_combination  + (1 | study_ID),
                 data = final_results_omit
)
Anova(mod_Rich, type = "II")

mod_Rich_reduced <- lmer(MDR_richness_corrected ~ Stressor_combination +  (1 | study_ID),
                 data = final_results_omit
)
Anova(mod_Rich_reduced, type = "II")


##### three level meta-analysis ####


# Create column effect_size_ID
df_lrr_imp_subset <- df_lrr_imp_subset %>%
  group_by(study_ID) %>%
  mutate(effect_size_ID = row_number()) %>%
  ungroup()
# Prepare meta-analysis dataset
meta_data <- df_lrr_imp_subset %>%
  select(study_ID, effect_size_ID, LRR_EFmean, var_LRR_EFmean)

# Run Three-Level Meta-Analysis Model
meta_model_3L <- rma.mv(yi = LRR_EFmean, 
                        V = var_LRR_EFmean, 
                        random = list(~1 | study_ID, ~1 | effect_size_ID),  
                        data = meta_data, 
                        method = "REML")

summary(meta_model_3L)

# Compute standard errors
meta_data$SE <- sqrt(meta_data$var_LRR_EFmean)

# Run Egger’s Test for Three-Level Model
egger_test_3L <- rma.mv(yi = LRR_EFmean, 
                        V = var_LRR_EFmean, 
                        random = list(~1 | study_ID, ~1 | effect_size_ID), 
                        mods = ~ SE,  
                        data = meta_data, 
                        method = "REML")

summary(egger_test_3L)

# Extract variance components
var_between <- meta_model_3L$sigma2[1]  # Between-study variance
var_within <- meta_model_3L$sigma2[2]  # Within-study variance
var_residual <- mean(meta_model_3L$vi, na.rm = TRUE)  # Residual variance

# Calculate I²
I2_between <- var_between / (var_between + var_within + var_residual) * 100
I2_within <- var_within / (var_between + var_within + var_residual) * 100

cat("I² Between-study =", round(I2_between, 2), "%\n")
cat("I² Within-study =", round(I2_within, 2), "%\n")




# Prepare meta-analysis dataset
meta_data1 <- df_lrr_imp_subset %>%
  select(study_ID, effect_size_ID, LRR_richness, var_LRR_richness)

# Run Three-Level Meta-Analysis Model
meta_model1_3L <- rma.mv(yi = LRR_richness, 
                         V = var_LRR_richness, 
                         random = list(~1 | study_ID, ~1 | effect_size_ID), 
                         data = meta_data1, 
                         method = "REML")

summary(meta_model1_3L)

# Compute standard errors
meta_data1$SE <- sqrt(meta_data1$var_LRR_richness)

# Run Egger’s Test for Three-Level Model
egger_test1_3L <- rma.mv(yi = LRR_richness, 
                         V = var_LRR_richness, 
                         random = list(~1 | study_ID, ~1 | effect_size_ID),
                         mods = ~ SE,
                         data = meta_data1, 
                         method = "REML")

summary(egger_test1_3L)

# Extract variance components
var_between1 <- meta_model1_3L$sigma2[1]
var_within1 <- meta_model1_3L$sigma2[2]
var_residual1 <- mean(meta_model1_3L$vi, na.rm = TRUE)

# Calculate I²
I2_between1 <- var_between1 / (var_between1 + var_within1 + var_residual1) * 100
I2_within1 <- var_within1 / (var_between1 + var_within1 + var_residual1) * 100

cat("I² Between-study =", round(I2_between1, 2), "%\n")
cat("I² Within-study =", round(I2_within1, 2), "%\n")


# Create side-by-side funnel plots 
png("funnel_plots_side_by_side.png", width = 5000, height = 2000, res = 300)

par(mfrow = c(1, 2), mar = c(5, 5, 3, 2), cex = 1.3, mgp = c(3.5, 1, 0))
# ↑ mgp[1] = move axis label away from axis (e.g., from 3 to 3.5)

# Plot (a) - Richness
funnel(meta_model1_3L,
       xlab = "Effect size (LRR taxon richness)",
       ylab = "Standard error",
       xlim = c(-3, 3),
       las = 1,
       cex.lab = 1.6)  # ↑ Larger axis labels
mtext("A", side = 3, adj = -0.1, line = 1.5, font = 2, cex = 2.5)

# Plot (b) - Ecosystem Function
funnel(meta_model_3L,
       xlab = "Effect size (LRR ecosystem function)",
       ylab = "Standard error",
       xlim = c(-3, 3),
       las = 1,
       cex.lab = 1.6)
mtext("B", side = 3, adj = -0.1, line = 1.5, font = 2, cex = 2.5)

dev.off()



#### Richness vs Ecosystem Function ####


# Colors
organism_colors <- c(
  "Heterotrophic microorganisms" = "#F8766D",
  "Zooplankton" = "#C77CFF",
  "Macroinvertebrates" = "#00BFC4",
  "Algae" = "#7CAE00"
)

# Correct EF order
correct_ef_order <- c("Production", "Photosynthesis", "Biomass", "Leaf_decomposition")
df_lrr_imp_subset$EF_class <- factor(df_lrr_imp_subset$EF_class, levels = correct_ef_order)
df_lrr_imp_subset$tax_group_class <- factor(df_lrr_imp_subset$tax_group_class, 
                                            levels = c("Heterotrophic microorganisms", "Algae", "Zooplankton", "Macroinvertebrates"))

# Y-axis labels
y_labels <- c("Photosynthesis" = "LRR photosynthesis",
              "Production" = "LRR production",
              "Biomass" = "LRR biomass",
              "Leaf_decomposition" = "LRR decomposition")

# Final plot
ef_plot <- ggplot(df_lrr_imp_subset, 
                  aes(x = LRR_richness, y = LRR_EFmean, color = tax_group_class)) +
  geom_point(alpha = 0.7, size = 1.5, stroke = 0.2) +
  geom_smooth(method = "lm", se = FALSE, formula = y ~ x, linewidth = 0.6) +
  scale_color_manual(values = organism_colors, name = NULL) +
  facet_wrap(facets = vars(EF_class),
             strip.position = "left", 
             labeller = as_labeller(y_labels)) +
  labs(x = "LRR richness", y = NULL) +
  theme_bw(base_size = 9) +
  theme(
    axis.title = element_text(size = 10),
    axis.text = element_text(size = 8),
    strip.text.y.left = element_text(size = 10),
    strip.placement = "outside",
    strip.background = element_blank(),
    panel.spacing = unit(1, "lines"),
    legend.position = "bottom",
    legend.direction = "horizontal",
    legend.spacing = unit(0, "mm"),
    legend.margin = margin(0, 0, 0, 0),
    legend.key.height = unit(0, "mm"),
    legend.text = element_text(size = 9, margin = margin(t = 0, b = 0)),
    legend.justification = c(0, 0.5),              
    legend.box.margin = margin(0, 0, 0, -25),      
    plot.margin = margin(5, 5, 3, 5)
  )

ggsave("EF_Richness_plot_final.png", plot = ef_plot,
       width = 130, height = 90, units = "mm", dpi = 500)

