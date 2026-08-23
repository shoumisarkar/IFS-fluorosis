# Read MC seed and age
args <- commandArgs(trailingOnly = TRUE)
mc_seed <- as.numeric(args[1])
age <- as.numeric(args[2])

start <- Sys.time()

# Load libraries
library(readxl)
library(dplyr)
library(MASS)

# Simulation settings
N <- 200

corstr_pres <- "exchangeable"
corstr_sev <- "exchangeable"

exch_rho_pres <- 0.3
exch_rho_sev <- 0.8

print(paste0(
  corstr_pres, ",", corstr_sev, ",",
  exch_rho_pres, ",", exch_rho_sev
))

# Working directory and functions
base_dir <- "/blue/somnath.datta/shoumisarkar/Fluorosis-Revision"

setwd(base_dir)

source(file.path(base_dir, "Codes/functions.R"))

print(paste0("Running with MC seed ", mc_seed))

############################
# Create output directory  #
############################

mode <- "severity"

output_dir <- file.path(
  base_dir,
  "Results",
  "Simulation",
  paste0("N", N),
  mode,
  paste0(corstr_pres, ",", corstr_sev),
  paste0("age", age)
)

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# Check whether output already exists
path <- file.path(
  output_dir,
  paste0("coef_sev_MC_", mc_seed, ".Rdata")
)

if (file.exists(path)) {
  
  print("Output already generated")
  
} else {
  
  ######################################
  # Load data for the selected age    #
  ######################################
  
  dat <- read_excel(
    paste0(
      "Results/02_preprocess_data/preprocessed_IFS_data_age",
      age,
      ".xlsx"
    )
  )
  
  # Keep selected columns
  dat <- dat %>%
    dplyr::select(
      SUBJECT_ID,
      FRI_Score,
      dental_age,
      Avg_homeppm,
      Tooth8,
      Tooth9,
      Tooth10,
      ZoneM,
      ZoneI,
      ZoneO
    )
  
  ######################################
  # Keep complete subjects             #
  ######################################
  
  complete_dat <- dat %>%
    group_by(SUBJECT_ID) %>%
    filter(n() == 16) %>%
    ungroup()
  
  ids <- unique(complete_dat$SUBJECT_ID)
  
  ######################################
  # Generate MC dataset                #
  ######################################
  
  set.seed(mc_seed)
  
  # Sample N subjects with replacement
  sampled_ids <- sample(
    ids,
    size = N,
    replace = TRUE
  )
  
  # Initialize empty dataset
  MC_dataset <- complete_dat[0, ]
  
  # Add the sampled subjects and relabel IDs as 1,...,N
  for (i in seq_len(N)) {
    
    subdat <- complete_dat %>%
      filter(SUBJECT_ID == sampled_ids[i])
    
    subdat$SUBJECT_ID <- i
    
    MC_dataset <- rbind(
      MC_dataset,
      subdat
    )
  }
  
  ######################################
  # Set true simulation parameters     #
  ######################################
  
  sim_varnames <- c(
    "gamma",
    "alpha",
    "alpha_1|2",
    "alpha_2|3",
    colnames(MC_dataset)[-c(1:2)]
  )
  
  obj <- load(
    "Results/05a_cpm_ee_wdb/coefs_pres_age9.RData"
  )
  
  coef_obj <- get(obj)
  
  true_params <- coef_obj[
    coef_obj$Variables %in% sim_varnames,
    2
  ]
  
  names(true_params) <- sim_varnames
  
  ######################################
  # Generate non-proportional data     #
  ######################################
  
  temp <- update_MC_dataset_np(
    MC_dataset,
    mc_seed
  )
  
  ######################################
  # Check severity categories          #
  ######################################
  
  if (all(c(1, 2) %in% unique(temp$FRI_Score))) {
    
    MC_dataset <- temp
    
    ######################################
    # Fit severity GEE                  #
    ######################################
    
    MC_output <- fit_GEE_severity(
      dat = MC_dataset,
      corstr_sev = corstr_sev,
      kappa = 0.25,
      maxIter = 10
    )
    
    coef_sev <- MC_output$coefs
    
    rho_sev <- 1
    JK_corr_mat_sev <- NA
    
    if (corstr_sev %in% c("ar1", "exchangeable")) {
      
      rho_sev <- MC_output$rho_sev
      
    } else if (corstr_sev == "jackknifed") {
      
      JK_corr_mat_sev <- MC_output$JK_corr_mat_sev
    }
    
    ######################################
    # Jackknife estimates                #
    ######################################
    
    coef_sev_JK <- matrix(
      NA,
      nrow = length(true_params),
      ncol = N
    )
    
    rownames(coef_sev_JK) <- names(true_params)
    
    count <- 1
    
    for (ID in unique(MC_dataset$SUBJECT_ID)) {
      
      MC_dataset_JK <- MC_dataset %>%
        filter(SUBJECT_ID != ID)
      
      # Only retain valid jackknife fits
      if (all(c(1, 2) %in% unique(MC_dataset_JK$FRI_Score))) {
        
        MC_output_JK <- fit_GEE_severity(
          dat = MC_dataset_JK,
          corstr_sev = corstr_sev,
          kappa = 0.25,
          maxIter = 10,
          reuse = TRUE,
          rho_sev = rho_sev,
          JK_corr_mat_sev = JK_corr_mat_sev
        )
        
        # Store jackknife coefficient estimates
        coef_sev_JK[-c(1, 2), count] <-
          MC_output_JK$coefs$Estimates
      }
      
      count <- count + 1
      
      print(ID)
    }
    
    ######################################
    # Jackknife standard errors          #
    ######################################
    
    JK_SD_sev <- data.frame(
      apply(
        coef_sev_JK,
        MARGIN = 1,
        FUN = compute_JK_SE
      )
    )
    
    colnames(JK_SD_sev) <- "SD"
    
    JK_SD_sev <- JK_SD_sev[
      -c(1, 2),
      ,
      drop = FALSE
    ]
    
    ######################################
    # Standardized estimates             #
    ######################################
    
    std_coef_sev <- coef_sev[, 2] / JK_SD_sev
    
    colnames(std_coef_sev) <- "Standardized Estimate"
    
    ######################################
    # Save results                       #
    ######################################
    
    save(
      coef_sev,
      file = file.path(
        output_dir,
        paste0("coef_sev_MC_", mc_seed, ".Rdata")
      )
    )
    
    save(
      JK_SD_sev,
      file = file.path(
        output_dir,
        paste0("JK_SD_MC_", mc_seed, ".Rdata")
      )
    )
    
    save(
      std_coef_sev,
      file = file.path(
        output_dir,
        paste0("std_coef_sev_MC_", mc_seed, ".Rdata")
      )
      
      if (corstr_sev %in% c("ar1", "exchangeable")) {
        
        save(
          rho_sev,
          file = file.path(
            output_dir,
            paste0("rho_sev_MC_", mc_seed, ".Rdata")
          )
        )
      }
      
  } else {
    
    print("MC dataset lacks both 1/2 FRI Scores.")
  }
}

end <- Sys.time()

elapsed <- end - start
elapsed