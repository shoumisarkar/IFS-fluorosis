#############################################
### Severity model
### Dropout simulation - N = 200
#############################################

### Read MC seed and age
args <- commandArgs(trailingOnly = TRUE)

mc_seed <- as.numeric(args[1])
age <- as.numeric(args[2])

start <- Sys.time()


#############################################
### Libraries
#############################################

library(readxl)
library(dplyr)
library(MASS)


#############################################
### Simulation settings
#############################################

N <- 200

realdata_N <- c(425, 419, 341, 253)
all_ages <- c(9, 13, 17, 23)

age_ind <- which(all_ages %in% age)

prop_post_dropout <- realdata_N[age_ind] / realdata_N[1]
N_post_dropout <- N * prop_post_dropout

print(prop_post_dropout)
print(N_post_dropout)


#############################################
### Correlation structures
#############################################

corstr_pres <- "exchangeable"
corstr_sev <- "exchangeable"

exch_rho_pres <- 0.3
exch_rho_sev <- 0.8

print(
  paste0(
    corstr_pres, ", ",
    corstr_sev, ", ",
    exch_rho_pres, ", ",
    exch_rho_sev
  )
)


#############################################
### Working directory and functions
#############################################

setwd("/blue/somnath.datta/shoumisarkar/Fluorosis-Revision")

source(
  "/blue/somnath.datta/shoumisarkar/Fluorosis-Revision/Codes/functions.R"
)

print(paste0("Running with MC seed ", mc_seed))


#############################################
### Create output directories
#############################################

mode <- "severity"

base_dir <- "/blue/somnath.datta/shoumisarkar/Fluorosis-Revision"

results_dir <- file.path(
  base_dir,
  "Results",
  "DropoutSimulation"
)

output_dir <- file.path(
  results_dir,
  paste0("N", N),
  mode,
  paste0(corstr_pres, ",", corstr_sev),
  paste0("age", age)
)

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)


#############################################
### Check whether output already exists
#############################################

output_file <- file.path(
  output_dir,
  paste0("coef_sev_MC_", mc_seed, ".Rdata")
)

if (file.exists(output_file)) {
  
  print("Output already generated")
  
} else {
  
  
  #############################################
  ### Load data for the selected age
  #############################################
  
  dat <- read_excel(
    paste0(
      "Results/02_preprocess_data/preprocessed_IFS_data_age",
      age,
      ".xlsx"
    )
  )
  
  
  #############################################
  ### Keep required variables
  #############################################
  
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
  
  
  #############################################
  ### Retain subjects with complete information
  #############################################
  
  complete_dat <- dat %>%
    group_by(SUBJECT_ID) %>%
    filter(n() == 16) %>%
    ungroup()
  
  ids <- unique(complete_dat$SUBJECT_ID)
  
  
  #############################################
  ### Generate MC dataset
  #############################################
  
  set.seed(mc_seed)
  
  sampled_ids <- sample(
    ids,
    size = N,
    replace = TRUE
  )
  
  MC_dataset <- complete_dat[0, ]
  
  for (i in seq_len(N)) {
    
    subdat <- complete_dat %>%
      filter(SUBJECT_ID == sampled_ids[i])
    
    subdat$SUBJECT_ID <- i
    
    MC_dataset <- rbind(
      MC_dataset,
      subdat
    )
  }
  
  
  #############################################
  ### Set true parameters
  #############################################
  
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
  
  
  #############################################
  ### Generate outcomes
  #############################################
  
  temp <- update_MC_dataset(
    MC_dataset,
    mc_seed
  )
  
  
  #############################################
  ### Apply dropout
  #############################################
  
  IDs_post_dropout <- sort(
    sample(
      unique(temp$SUBJECT_ID),
      size = ceiling(N_post_dropout),
      replace = FALSE
    )
  )
  
  temp <- temp %>%
    filter(SUBJECT_ID %in% IDs_post_dropout)
  
  print(
    paste0(
      "Subjects after dropout: ",
      length(unique(temp$SUBJECT_ID))
    )
  )
  
  print(
    paste0(
      "Number of sampled IDs: ",
      length(IDs_post_dropout)
    )
  )
  
  
  #############################################
  ### Fit severity model
  #############################################
  
  # The severity model requires at least categories 1 and 2.
  
  if (all(c(1, 2) %in% unique(temp$FRI_Score))) {
    
    MC_dataset <- temp
    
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
    
    
    #############################################
    ### Jackknife estimates for SE
    #############################################
    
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
      
      # Retain only jackknife samples containing
      # both severity categories 1 and 2.
      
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
        
        coef_sev_JK[-c(1, 2), count] <-
          MC_output_JK$coefs$Estimates
      }
      
      count <- count + 1
      
      print(ID)
    }
    
    
    #############################################
    ### Jackknife SEs
    #############################################
    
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
    
    
    #############################################
    ### Standardized estimates
    #############################################
    
    std_coef_sev <- coef_sev[, 2] / JK_SD_sev
    
    colnames(std_coef_sev) <- "Standardized Estimate"
    
    
    #############################################
    ### Save results
    #############################################
    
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
    )
    
    
    #############################################
    ### Save correlation estimate
    #############################################
    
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
    
    print(
      "MC dataset lacks both 1 and 2 FRI Scores."
    )
  }
}


#############################################
### Elapsed time
#############################################

end <- Sys.time()

elapsed <- end - start
elapsed