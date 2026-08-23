#############################################
### Combined model
### Dropout scenario - N = 200
#############################################

### Read MC seed and age
args <- commandArgs(trailingOnly = TRUE)

mc_seed <- as.numeric(args[1])
age <- as.numeric(args[2])

start <- Sys.time()


#############################################
### Load libraries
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

corstr_pres <- "exchangeable"
corstr_sev <- "exchangeable"

exch_rho_pres <- 0.3
exch_rho_sev <- 0.8

mode <- "combined"


#############################################
### Print simulation settings
#############################################

print(paste0(
  "Correlation structures: ",
  corstr_pres, ", ", corstr_sev,
  "; exchangeable correlations: ",
  exch_rho_pres, ", ", exch_rho_sev
))

print(paste0(
  "Post-dropout proportion: ",
  prop_post_dropout
))

print(paste0(
  "Post-dropout N: ",
  N_post_dropout
))

print(paste0(
  "Available cores: ",
  parallel::detectCores()
))

print(paste0(
  "Running with MC seed ",
  mc_seed
))


#############################################
### Set working directory and load functions
#############################################

base_dir <- "/blue/somnath.datta/shoumisarkar/Fluorosis-Revision"

setwd(base_dir)

source(
  file.path(base_dir, "Codes/functions.R")
)


#############################################
### Create output directories
#############################################

output_dir <- file.path(
  base_dir,
  "Results/DropoutSimulation",
  paste0("N", N),
  mode,
  paste0(corstr_pres, ",", corstr_sev),
  paste0("age", age)
)

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)


#############################################
### Define output path
#############################################

path <- file.path(
  output_dir,
  paste0("coef_pres_MC_", mc_seed, ".Rdata")
)


#############################################
### Run simulation if output does not exist
#############################################

if (file.exists(path)) {
  
  print("Output already generated")
  
} else {
  
  
  #############################################
  ### Load data for selected age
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
  ### Keep subjects with complete information
  ### 16 observations per subject
  #############################################
  
  complete_dat <- dat %>%
    group_by(SUBJECT_ID) %>%
    filter(n() == 16) %>%
    ungroup()
  
  ids <- unique(complete_dat$SUBJECT_ID)
  
  
  #############################################
  ### Generate Monte Carlo dataset
  #############################################
  
  set.seed(mc_seed)
  
  sampled_ids <- sample(
    ids,
    N,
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
  ### Set true simulation parameters
  #############################################
  
  sim_varnames <- c(
    "gamma",
    "alpha",
    "alpha_1|2",
    "alpha_2|3",
    colnames(MC_dataset)[-c(1:2)]
  )
  
  coef_file <- paste0(
    "Results/05a_cpm_ee_wdb/coefs_pres_age9.RData"
  )
  
  obj <- load(coef_file)
  coef_obj <- get(obj)
  
  true_params <- coef_obj[
    coef_obj$Variables %in% sim_varnames,
    2
  ]
  
  names(true_params) <- sim_varnames
  
  
  #############################################
  ### Generate simulated responses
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
  
  temp <- temp[
    temp$SUBJECT_ID %in% IDs_post_dropout,
  ]
  
  
  #############################################
  ### Check whether both presence and severity
  ### categories are available
  #############################################
  
  if (all(c(1, 2) %in% unique(temp$FRI_Score))) {
    
    MC_dataset <- temp
    
    
    #############################################
    ### Load separate presence estimates
    #############################################
    
    path_pres <- file.path(
      base_dir,
      "Results/DropoutSimulation",
      paste0("N", N),
      "presence",
      paste0(corstr_pres, ",", corstr_sev),
      paste0("age", age),
      paste0("coef_pres_MC_", mc_seed, ".Rdata")
    )
    
    pres_obj <- load(path_pres)
    sep_pres_coef <- get(pres_obj)$Estimates
    
    
    #############################################
    ### Load separate severity estimates
    #############################################
    
    path_sev <- file.path(
      base_dir,
      "Results/DropoutSimulation",
      paste0("N", N),
      "severity",
      paste0(corstr_pres, ",", corstr_sev),
      paste0("age", age),
      paste0("coef_sev_MC_", mc_seed, ".Rdata")
    )
    
    sev_obj <- load(path_sev)
    sep_sev_coef <- get(sev_obj)$Estimates
    
    
    #############################################
    ### Fit combined GEE model
    #############################################
    
    MC_output <- fit_GEE_combined(
      dat = MC_dataset,
      corstr_pres = corstr_pres,
      corstr_sev = corstr_sev,
      sep_pres_coef = sep_pres_coef,
      sep_sev_coef = sep_sev_coef,
      kappa = 0.25
    )
    
    coef_pres <- MC_output$pres_coefs
    coef_sev <- MC_output$sev_coefs
    
    gamma <- coef_pres[1, 2]
    
    
    #############################################
    ### Extract correlation parameters
    #############################################
    
    rho_pres <- 1
    rho_sev <- 1
    
    JK_corr_mat_pres <- NA
    JK_corr_mat_sev <- NA
    
    if (corstr_pres %in% c("ar1", "exchangeable")) {
      
      rho_pres <- MC_output$rho_pres
      
    } else if (corstr_pres == "jackknifed") {
      
      JK_corr_mat_pres <- MC_output$JK_corrmat_pres
    }
    
    
    if (corstr_sev %in% c("ar1", "exchangeable")) {
      
      rho_sev <- MC_output$rho_sev
      
    } else if (corstr_sev == "jackknifed") {
      
      JK_corr_mat_sev <- MC_output$JK_corrmat_sev
    }
    
    
    #############################################
    ### Jackknife estimates
    #############################################
    
    coef_pres_JK <- matrix(
      NA,
      nrow = length(true_params),
      ncol = N
    )
    
    rownames(coef_pres_JK) <- names(true_params)
    
    coef_sev_JK <- coef_pres_JK
    
    count <- 1
    
    for (ID in unique(MC_dataset$SUBJECT_ID)) {
      
      MC_dataset_JK <- MC_dataset %>%
        filter(SUBJECT_ID != ID)
      
      
      ###########################################
      ### Keep only valid jackknife samples
      ###########################################
      
      if (all(c(1, 2) %in% unique(MC_dataset_JK$FRI_Score))) {
        
        MC_output_JK <- fit_GEE_combined(
          dat = MC_dataset_JK,
          corstr_pres = corstr_pres,
          sep_pres_coef = sep_pres_coef,
          sep_sev_coef = sep_sev_coef,
          kappa = 0.25,
          reuse = TRUE,
          rho_pres = rho_pres,
          rho_sev = rho_sev,
          JK_corr_mat_pres = JK_corr_mat_pres,
          JK_corr_mat_sev = JK_corr_mat_sev
        )
        
        
        #########################################
        ### Store jackknife estimates
        #########################################
        
        coef_pres_JK[
          -c(1, 3, 4),
          count
        ] <- MC_output_JK$pres_coefs$Estimates[
          -c(1, 3, 4)
        ]
        
        coef_sev_JK[
          -c(1, 2),
          count
        ] <- MC_output_JK$sev_coefs$Estimates[
          -c(1, 2)
        ]
      }
      
      count <- count + 1
      
      print(ID)
    }
    
    
    #############################################
    ### Calculate jackknife standard errors
    #############################################
    
    JK_SD_pres <- data.frame(
      apply(
        coef_pres_JK,
        MARGIN = 1,
        FUN = compute_JK_SE
      )
    )
    
    colnames(JK_SD_pres) <- "SD"
    
    JK_SD_pres <- JK_SD_pres[
      -c(1, 3, 4),
      ,
      drop = FALSE
    ]
    
    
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
    ### Calculate standardized estimates
    #############################################
    
    std_coef_pres <- coef_pres[, 2] / JK_SD_pres
    colnames(std_coef_pres) <- "Standardized Estimate"
    
    std_coef_sev <- coef_sev[, 2] / JK_SD_sev
    colnames(std_coef_sev) <- "Standardized Estimate"
    
    
    #############################################
    ### Save results
    #############################################
    
    setwd(output_dir)
    
    save(
      gamma,
      file = paste0("gamma_MC_", mc_seed, ".Rdata")
    )
    
    save(
      coef_pres,
      file = paste0("coef_pres_MC_", mc_seed, ".Rdata")
    )
    
    save(
      coef_sev,
      file = paste0("coef_sev_MC_", mc_seed, ".Rdata")
    )
    
    if (corstr_pres %in% c("ar1", "exchangeable")) {
      
      save(
        rho_pres,
        file = paste0("rho_pres_MC_", mc_seed, ".Rdata")
      )
      
      save(
        rho_sev,
        file = paste0("rho_sev_MC_", mc_seed, ".Rdata")
      )
    }
    
    save(
      JK_SD_pres,
      file = paste0("pres_JK_SD_MC_", mc_seed, ".Rdata")
    )
    
    save(
      JK_SD_sev,
      file = paste0("sev_JK_SD_MC_", mc_seed, ".Rdata")
    )
    
    save(
      std_coef_pres,
      file = paste0("std_coef_pres_MC_", mc_seed, ".Rdata")
    )
    
    save(
      std_coef_sev,
      file = paste0("std_coef_sev_MC_", mc_seed, ".Rdata")
    )
    
  } else {
    
    print(
      "MC dataset lacks both 1/2 FRI Scores."
    )
  }
}


#############################################
### Elapsed time
#############################################

end <- Sys.time()

elapsed <- end - start

elapsed