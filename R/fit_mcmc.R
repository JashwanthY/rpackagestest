# ================================
# Libraries
# ================================
library(dplyr)
library(haven)
library(lubridate)

# ================================
# Function: fit_mcmc
# ================================
fit_mcmc <- function(
  DS_SIM_PATH,
  DS_HIST_PATH,
  SHARE_BLH,
  A0,
  DS_OUT_PARMS_EST_PREFIX,
  MCMC_OPTIONS = NULL,
  LAMBDA_PRIOR = NULL,
  GAMMA_PRIOR = NULL
) {
  # ----------------------------------------------------------------
  # File paths, removing "adam" or "sdtm" and using input_/output_
  # ----------------------------------------------------------------
  DS_SIM <- read_sas(paste0("./input/", gsub("^(adam_|sdtm_|adam|sdtm)","", basename(DS_SIM_PATH)), ignore.case=TRUE))
  DS_HIST <- read_sas(paste0("./input/", gsub("^(adam_|sdtm_|adam|sdtm)","", basename(DS_HIST_PATH)), ignore.case=TRUE))
  
  # UPPERCASE all column names
  names(DS_SIM) <- toupper(names(DS_SIM))
  names(DS_HIST) <- toupper(names(DS_HIST))
  
  # ----------------------------------------------------------------
  # Get NUM_SIM_STUDIES and NUM_RISK_STRATUM from DS_SIM
  # ----------------------------------------------------------------
  NUM_SIM_STUDIES <- max(DS_SIM$SIMSTUDY, na.rm = TRUE)
  NUM_RISK_STRATUM <- max(DS_SIM$RISKSTRATUM, na.rm = TRUE)
  
  # ----------------------------------------------------------------
  # Prepare TEMP_HIST
  # ----------------------------------------------------------------
  if(nrow(DS_HIST)>0){
    TEMP_HIST <- DS_HIST %>%
      mutate(
        RISKSTRATUM = ifelse(SHARE_BLH == 0, RISKSTRATUM + NUM_RISK_STRATUM, RISKSTRATUM)
      ) %>%
      slice(rep(1:n(), each=NUM_SIM_STUDIES)) %>%
      group_by(row_number()) %>%
      mutate(SIMSTUDY = rep(1:NUM_SIM_STUDIES, length.out=n())) %>%
      ungroup() %>%
      select(-`row_number()`)
  } else {
    TEMP_HIST <- DS_HIST
  }
  
  # ----------------------------------------------------------------
  # Prepare TEMP_DATA
  # ----------------------------------------------------------------
  TEMP_DATA <- bind_rows(
    DS_SIM %>% mutate(A = FALSE),
    TEMP_HIST %>% mutate(A = TRUE)
  ) %>%
    mutate(
      STUDY = ifelse(A, 0, 1),
      WGT = ifelse(A, A0, 1.0)
    ) %>%
    select(-A)
  
  # ----------------------------------------------------------------
  # PROC SORT OUT = HAZCOUNTER (unique riskStratum, interval)
  # ----------------------------------------------------------------
  HAZCOUNTER <- TEMP_DATA %>%
    distinct(RISKSTRATUM, INTERVAL) %>%
    arrange(RISKSTRATUM, INTERVAL)
  
  # ----------------------------------------------------------------
  # Create HAZ_ID, PARAMETER
  # ----------------------------------------------------------------
  HAZCOUNTER <- HAZCOUNTER %>%
    mutate(HAZ_ID = row_number()) %>%
    mutate(PARAMETER = paste0("LAMBDA", HAZ_ID))
  
  # ----------------------------------------------------------------
  # Join HAZ_ID to TEMP_DATA
  # ----------------------------------------------------------------
  TEMP_DATA <- TEMP_DATA %>%
    left_join(HAZCOUNTER, by=c("RISKSTRATUM", "INTERVAL")) %>%
    arrange(SIMSTUDY, RISKSTRATUM, INTERVAL)
  
  NUM_HAZ_COMP <- max(TEMP_DATA$HAZ_ID, na.rm=TRUE)
  
  # ----------------------------------------------------------------
  # NOTE: The MCMC model fitting logic (PROC MCMC, etc.) is not directly translatable to R; 
  #       you would use e.g. rstan or brms for this, but no core data wrangling logic is in SAS macro.
  #       Thus, skipping here as per requirements: Do not make up any code.
  # ----------------------------------------------------------------
  
  # Simulate post-processing steps for outputs, assuming MCMC output already as required
  
  # Simulate reading two output datasets (summary and intervals)
  ds_out_summary <- read_sas(paste0("./output/", gsub("^(adam_|sdtm_|adam|sdtm)","", basename(paste0(DS_OUT_PARMS_EST_PREFIX, "_summary.sas7bdat")), ignore.case=TRUE)))
  ds_out_intervals <- read_sas(paste0("./output/", gsub("^(adam_|sdtm_|adam|sdtm)","", basename(paste0(DS_OUT_PARMS_EST_PREFIX, "_intervals.sas7bdat")), ignore.case=TRUE)))
  
  # UPPERCASE column names
  names(ds_out_summary) <- toupper(names(ds_out_summary))
  names(ds_out_intervals) <- toupper(names(ds_out_intervals))
  
  # Merge summary and intervals, uppercase PARAMETER
  output_summary <- ds_out_summary %>%
    left_join(ds_out_intervals, by=intersect(names(ds_out_summary), names(ds_out_intervals))) %>%
    mutate(PARAMETER = toupper(PARAMETER))
  
  # Add riskStratum and interval via join with HAZCOUNTER
  output_summary <- output_summary %>%
    left_join(HAZCOUNTER, by="PARAMETER")
  
  # If RISKSTRATUM is not NA, rewrite PARAMETER
  output_summary <- output_summary %>%
    mutate(PARAMETER = if_else(!is.na(RISKSTRATUM),
                               paste0("LAMBDA_", RISKSTRATUM, "_", INTERVAL),
                               PARAMETER
    )) %>%
    select(SIMSTUDY, N, MEAN, STDDEV, P50, PARAMETER, starts_with("HPD"))
  
  output_summary <- output_summary %>%
    arrange(SIMSTUDY, PARAMETER)
  
  # Write final merged output as SAS dataset
  write_sas(output_summary, paste0("./output/", gsub("^(adam_|sdtm_|adam|sdtm)","", basename(paste0(DS_OUT_PARMS_EST_PREFIX, "_summary.sas7bdat")), ignore.case=TRUE)))
  
  # Clean up temp datasets (not required in R, but removing for clarity)
  rm(TEMP_DATA, TEMP_HIST, HAZCOUNTER)
  invisible(TRUE)
}