# ============================================================
# Libraries
library(dplyr)
library(haven)
library(lubridate)

# ============================================================
# Function to fit the PH model using the power prior via weighted maximum likelihood approximation

fit_approx <- function(
  DSSIM_PATH,
  DSHIST_PATH,
  SHAREBLH,
  A0,
  DSOUTPARMEST_PATH
) {
  # --- Define input/output paths ---
  input_dssim_path <- DSSIM_PATH
  input_dshist_path <- DSHIST_PATH
  output_dsoutparmest_path <- DSOUTPARMEST_PATH

  # --- Read input datasets with error handling ---
  DSSIM <- tryCatch(
    haven::read_sas(input_dssim_path),
    error = function(e) stop("Failed to read dsSim dataset: ", input_dssim_path)
  )
  DSHIST <- tryCatch(
    haven::read_sas(input_dshist_path),
    error = function(e) stop("Failed to read dsHist dataset: ", input_dshist_path)
  )

  # --- Ensure all columns are uppercase ---
  names(DSSIM) <- toupper(names(DSSIM))
  names(DSHIST) <- toupper(names(DSHIST))

  # --- Create numSimStudies, numRiskStratum ---
  NUMSIMSTUDIES <- max(DSSIM$SIMSTUDY, na.rm = TRUE)
  NUMRISKSTRATUM <- max(DSSIM$RISKSTRATUM, na.rm = TRUE)

  # --- Prepare historical data ---
  if (nrow(DSHIST) > 0) {
    if (SHAREBLH == 0) {
      DSHIST <- DSHIST %>%
        mutate(RISKSTRATUM = RISKSTRATUM + NUMRISKSTRATUM)
    }
    DSHIST <- DSHIST %>%
      tidyr::uncount(NUMSIMSTUDIES, .id = "SIMSTUDY_HELPER") %>%
      mutate(SIMSTUDY = rep(1:NUMSIMSTUDIES, each = nrow(DSHIST)/NUMSIMSTUDIES))
    DSHIST <- DSHIST %>% select(-SIMSTUDY_HELPER)
  }

  # --- Combine simulated and historical data ---
  DSSIM$SOURCE_HIST <- FALSE
  if (nrow(DSHIST) > 0) {
    DSHIST$SOURCE_HIST <- TRUE
    TEMPDATA <- bind_rows(DSSIM, DSHIST)
  } else {
    TEMPDATA <- DSSIM
    TEMPDATA$SOURCE_HIST <- FALSE
  }

  # --- Mark by SIMSTUDY for historical ---
  TEMPDATA <- TEMPDATA %>%
    group_by(SIMSTUDY) %>%
    mutate(
      WGT = ifelse(SOURCE_HIST, A0, 1.0),
      RISKTIME = ifelse(is.na(RISKTIME), 0, RISKTIME),
      NUMEVENTS = ifelse(is.na(NUMEVENTS), 0, NUMEVENTS),
      RISKTIME = ifelse(RISKTIME == 0, 1e-7, RISKTIME),
      NUMEVENTS = ifelse(NUMEVENTS == 0, 1e-7, NUMEVENTS),
      LOGRISKTIME = log(RISKTIME),
      RISKINT = sprintf("%03d-%03d", RISKSTRATUM, INTERVAL)
    ) %>%
    ungroup()

  # --- Fit GLM (PROC GENMOD analog) by SIMSTUDY ---
  # Will fit model for each SIMSTUDY, store results, concatenate

  OUTPUT_LIST <- list()
  simstudies_vec <- sort(unique(TEMPDATA$SIMSTUDY))
  for (simstudy_value in simstudies_vec) {
    dat_sub <- TEMPDATA %>% filter(SIMSTUDY == simstudy_value)
    dat_sub$RISKINT <- as.factor(dat_sub$RISKINT)
    dat_sub$RISKINT <- relevel(dat_sub$RISKINT, ref = "001-001")
    # X1 may or may not exist, but we will allow for "x:" effect
    x_vars <- names(dat_sub)
    x_effects <- x_vars[grepl("^X", x_vars)]
    fmla_rhs <- paste(
      c(if ("RISKINT" %in% names(dat_sub)) "RISKINT", x_effects),
      collapse = " + "
    )
    formula_str <- paste0("NUMEVENTS ~ ", fmla_rhs, " + offset(LOGRISKTIME)")
    suppressWarnings({
      fit <- tryCatch(
        glm(
          as.formula(formula_str),
          family = poisson(link = "log"),
          data = dat_sub,
          weights = dat_sub$WGT
        ),
        error = function(e) NULL
      )
    })
    if (is.null(fit)) next

    est_df <- summary(fit)$coefficients
    param_names <- rownames(est_df)
    # Parse Level1 (for RISKINT), assign others NA.
    Level1 <- rep(NA_character_, length(param_names))
    for (i in seq_along(param_names)) {
      if (grepl("^RISKINT", param_names[i])) {
        spl <- strsplit(param_names[i], "RISKINT")[[1]][2]
        lvl <- gsub("^", "", spl)
        lvl <- gsub("\\)", "", lvl)
        lvl <- gsub("\\(", "", lvl)
        lvl <- gsub(")", "", lvl)
        lvl <- gsub("^\\s*","",lvl)
        lvl <- gsub(":","",lvl)
        Level1[i] <- lvl
      }
    }
    result <- tibble::tibble(
      SIMSTUDY = simstudy_value,
      PARAMETER = param_names,
      ESTIMATE = as.numeric(est_df[,1]),
      STDERR = as.numeric(est_df[,2]),
      LEVEL1 = Level1
    )
    OUTPUT_LIST[[as.character(simstudy_value)]] <- result
  }

  OUTPARM <- dplyr::bind_rows(OUTPUT_LIST)

  OUTPARM <- OUTPARM %>%
    mutate(
      PARAMETER = toupper(PARAMETER)
    ) %>%
    arrange(SIMSTUDY)

  OUTPARM <- OUTPARM %>%
    group_by(SIMSTUDY) %>%
    mutate(
      INT = ESTIMATE[PARAMETER == "INTERCEPT"][1]
    ) %>%
    ungroup() %>%
    mutate(
      HAZCOUNTER = ifelse(grepl("RISKINT", PARAMETER), row_number(), NA_integer_),
      PARAMETER = ifelse(
        grepl("RISKINT", PARAMETER),
        paste0(
          "LAMBDA_",
          sub(".*([0-9]{3})-([0-9]{3}).*", "\\1", LEVEL1),
          "_",
          sub(".*([0-9]{3})-([0-9]{3}).*", "\\2", LEVEL1)
        ),
        PARAMETER
      ),
      ESTIMATE = ifelse(grepl("^LAMBDA_", PARAMETER), exp(ESTIMATE + INT), ESTIMATE)
    )

  OUTPARM <- OUTPARM %>%
    mutate(
      PARAMETER = ifelse(PARAMETER == "X1", "GAMMA", PARAMETER)
    ) %>%
    filter(!PARAMETER %in% c("SCALE", "INTERCEPT")) %>%
    select(SIMSTUDY, ESTIMATE, STDERR, PARAMETER)

  GAMMA_ROWS <- OUTPARM %>% filter(PARAMETER == "GAMMA")

  if (nrow(GAMMA_ROWS) > 0) {
    add_hr_postprob <- GAMMA_ROWS %>%
      mutate(
        EST = ESTIMATE,
        STD = STDERR,
        PARAMETER = "HR",
        ESTIMATE = exp(EST),
        STDERR = sqrt(STD^2 * EST^2)
      ) %>%
      select(SIMSTUDY, ESTIMATE, STDERR, PARAMETER)

    add_postprob <- GAMMA_ROWS %>%
      mutate(
        EST = ESTIMATE,
        STD = STDERR,
        PARAMETER = "POSTPROB",
        ESTIMATE = 1 - pnorm(EST / STD),
        STDERR = as.numeric(NA)
      ) %>%
      select(SIMSTUDY, ESTIMATE, STDERR, PARAMETER)
    OUTPARM <- dplyr::bind_rows(OUTPARM, add_hr_postprob, add_postprob)
  }

  OUTPARM <- OUTPARM %>% arrange(SIMSTUDY, PARAMETER)

  # --- Write output dataset with error handling ---
  tryCatch(
    haven::write_sas(OUTPARM, output_dsoutparmest_path),
    error = function(e) stop("Failed to write output parameter estimates dataset: ", output_dsoutparmest_path)
  )
}

# ============================================================
# Example call:
# fit_approx(
#   DSSIM_PATH = "./input/input_dssim.sas7bdat",
#   DSHIST_PATH = "./input/input_dshist.sas7bdat",
#   SHAREBLH = 0,
#   A0 = 0.5,
#   DSOUTPARMEST_PATH = "./output/output_dsoutparmest.sas7bdat"
# )
# ============================================================