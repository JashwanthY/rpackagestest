# ---------------------------------
# collapse.R  (clean fixed version)
# ---------------------------------
suppressPackageStartupMessages({
  library(dplyr)
  library(haven)
})

# Collapse subject-level data to sufficient stats by piecewise-constant hazards
collapse <- function(
  fitHazComp,     # e.g., "4|3"
  fitHazBreaks,   # e.g., "0.1 0.3 1.0 | 0.5 2.0"
  stratLevels,    # e.g., 2
  dsIN,           # e.g., "output_e1684_stage4.sas7bdat"
  dsOUT,          # e.g., "stage4_condensed.sas7bdat"
  writeBreaks = 1,# 1 to also write breaks table
  dsBreaks = "hazard_breaks.sas7bdat"
) {
  # ---- locate input, write outputs to same folder ----
  candidates <- c(
  file.path("converted_code/converted_code_519b8e55/output", dsIN),
  file.path("converted_code/converted_code_519b8e55/input",  dsIN),
  file.path("./output", dsIN),
  file.path("./input",  dsIN),
  dsIN
)

  exists_vec <- file.exists(candidates)
  if (!any(exists_vec)) {
    stop(sprintf("Input file not found. Tried:\n  - %s", paste(candidates, collapse = "\n  - ")))
  }
  in_file <- candidates[which(exists_vec)[1]]
  out_dir <- dirname(in_file)
  out_file <- file.path(out_dir, dsOUT)
  breaks_file <- file.path(out_dir, dsBreaks)

  # ---- parse hazard structure ----
  fitHazComp_vec <- as.integer(trimws(unlist(strsplit(fitHazComp, "\\|"))))
  fitHazBreaks_l <- strsplit(fitHazBreaks, "\\|")[[1]]
  maxComp <- max(fitHazComp_vec, na.rm = TRUE)

  # breaks per stratum as character vectors (may be empty)
  breaks_by_stratum <- lapply(seq_along(fitHazComp_vec), function(i) {
    b <- trimws(fitHazBreaks_l[i])
    if (is.na(b) || b == "") character(0) else unlist(strsplit(b, "\\s+"))
  })

  # ---- build breaks table: TPT0..TPTmaxComp per stratum ----
  breaks_rows <- lapply(seq_along(fitHazComp_vec), function(s_idx) {
    nComp <- fitHazComp_vec[s_idx]
    tParms <- breaks_by_stratum[[s_idx]]

    t_vec <- numeric(maxComp + 1)
    t_vec[1] <- 0
    if (!is.na(nComp) && nComp > 1) {
      for (k in 2:nComp) {
        t_vec[k] <- as.numeric(tParms[k - 1])
      }
    }
    t_vec[nComp + 1] <- 1e10
    if ((nComp + 1) < length(t_vec)) t_vec[(nComp + 2):length(t_vec)] <- NA_real_

    tpt_names <- paste0("TPT", 0:maxComp)
    df <- as.data.frame(t(t_vec), stringsAsFactors = FALSE)
    colnames(df) <- tpt_names
    df %>%
      mutate(RISKSTRATUM = s_idx, NSTRATCOMP = nComp) %>%
      select(RISKSTRATUM, NSTRATCOMP, all_of(tpt_names))
  })
  breaks_tbl <- bind_rows(breaks_rows)

  # ---- read input & uppercase names ----
  tempData <- tryCatch(
    read_sas(in_file),
    error = function(e) stop(sprintf("Unable to read input file '%s': %s", in_file, e$message))
  )
  colnames(tempData) <- toupper(colnames(tempData))

  # sanity: required columns
  required_cols <- c("RISKSTRATUM", "OBSTIME", "CENSOR")
  missing_cols <- setdiff(required_cols, names(tempData))
  if (length(missing_cols)) {
    stop(sprintf("Input is missing required columns: %s", paste(missing_cols, collapse = ", ")))
  }

  # ---- merge with breaks by stratum ----
  merged <- tempData %>% inner_join(breaks_tbl, by = "RISKSTRATUM")

  # ---- expand into intervals ----
  expand_one <- function(row) {
    nStratComp <- as.integer(row[["NSTRATCOMP"]])
    tpt_vals <- as.numeric(row[paste0("TPT", 0:maxComp)])
    OBSTIME <- as.numeric(row[["OBSTIME"]])
    CENSOR  <- as.numeric(row[["CENSOR"]])

    res <- vector("list", nStratComp)
    n_out <- 0L

    for (i in seq_len(nStratComp)) {
      t_i  <- tpt_vals[i]
      t_i1 <- tpt_vals[i + 1]
      if (is.na(t_i) || is.na(t_i1)) next

      if (t_i < OBSTIME && OBSTIME <= t_i1) {
        # event/censor occurs in this interval
        R <- OBSTIME - t_i
        V <- 1 - CENSOR
        n_out <- n_out + 1L
        res[[n_out]] <- data.frame(R = R, V = V, INTERVAL = i, stringsAsFactors = FALSE)
        break
      } else if (OBSTIME > t_i1) {
        # fully at risk during the interval
        R <- t_i1 - t_i
        V <- 0
        n_out <- n_out + 1L
        res[[n_out]] <- data.frame(R = R, V = V, INTERVAL = i, stringsAsFactors = FALSE)
      }
    }

    if (n_out == 0L) return(NULL)
    out <- do.call(rbind, res[seq_len(n_out)])
    cbind(row[ , setdiff(names(row), c(paste0("TPT", 0:maxComp), "NSTRATCOMP")), drop = FALSE], out)
  }

  expanded_list <- lapply(seq_len(nrow(merged)), function(ii) expand_one(merged[ii, , drop = FALSE]))
  expanded <- bind_rows(expanded_list)
  if (is.null(expanded) || nrow(expanded) == 0) {
    stop("No records after interval expansion.")
  }

  # ---- aggregate to sufficient statistics ----
  out_df <- expanded %>%
    mutate(
      SIMSTUDY = if ("SIMSTUDY" %in% names(.)) SIMSTUDY else NA_integer_,
      X1 = if ("X1" %in% names(.)) X1 else NA_real_
    ) %>%
    group_by(SIMSTUDY, RISKSTRATUM, X1, INTERVAL) %>%
    summarise(RISKTIME = sum(as.numeric(R), na.rm = TRUE),
              NUMEVENTS = sum(as.numeric(V), na.rm = TRUE),
              .groups = "drop") %>%
    select(SIMSTUDY, RISKSTRATUM, X1, INTERVAL, RISKTIME, NUMEVENTS)

  # ---- write outputs ----
  tryCatch(write_sas(out_df, out_file),
           error = function(e) stop(sprintf("Unable to write output '%s': %s", out_file, e$message)))

  if (isTRUE(writeBreaks == 1L)) {
    # classic “t{s}{j}” layout: T11,T12,... per stratum up to maxComp
    n_s <- stratLevels
    t_mat <- matrix(NA_real_, nrow = 1, ncol = n_s * maxComp)
    col_names <- character(0)
    idx <- 0L
    for (s in seq_len(n_s)) {
      col_names <- c(col_names, sprintf("T%d%d", s, seq_len(maxComp)))
      nComp <- fitHazComp_vec[s]
      bks <- breaks_by_stratum[[s]]
      # fill j = 1..(nComp-1)
      if (!is.na(nComp) && nComp > 1) {
        for (j in seq_len(nComp - 1L)) {
          idx <- idx + 1L
          t_mat[1, idx] <- as.numeric(bks[j])
        }
        # pad remainder
        if (maxComp - (nComp - 1L) > 0) {
          idx <- idx + (maxComp - (nComp - 1L))
        }
      } else {
        # stratum with only one component: all NA for its maxComp slots
        idx <- idx + maxComp
      }
    }
    colnames(t_mat) <- col_names
    breaks_out <- as.data.frame(t_mat)
    tryCatch(write_sas(breaks_out, breaks_file),
             error = function(e) stop(sprintf("Unable to write breaks '%s': %s", breaks_file, e$message)))
  }

  invisible(list(in_file = in_file, out_file = out_file, breaks_file = if (writeBreaks == 1L) breaks_file else NA))
}
