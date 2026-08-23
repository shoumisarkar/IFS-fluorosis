# Read the MC seed and age
args = commandArgs(trailingOnly = TRUE)
mc_seed = as.numeric(args[1])
age = as.numeric(args[2])

start = Sys.time()

# Load libraries
library(readxl)
library(dplyr)
library(MASS)

N = 200

realdata_N = c(425, 419, 341, 253)
all_ages = c(9, 13, 17, 23)

age_ind = which(all_ages %in% age)
prop_post_dropout = realdata_N[age_ind] / realdata_N[1]
N_post_dropout = N * prop_post_dropout

print(prop_post_dropout)
print(N_post_dropout)

corstr_pres = "exchangeable"
corstr_sev = "exchangeable"

exch_rho_pres = 0.3
exch_rho_sev = 0.8

print(
  paste0(
    corstr_pres, ",", corstr_sev, ",",
    exch_rho_pres, ",", exch_rho_sev
  )
)

setwd("/path/to/Fluorosis")
source("Codes/functions.R")

print(paste0("Running with MC seed ", mc_seed))

########################
### Create directories
########################

mode = "presence"

dir.create("Results", showWarnings = FALSE)
dir.create("Results/DropoutSimulation", showWarnings = FALSE)
dir.create(
  paste0("Results/DropoutSimulation/N", N),
  showWarnings = FALSE
)
dir.create(
  paste0("Results/DropoutSimulation/N", N, "/", mode),
  showWarnings = FALSE
)
dir.create(
  paste0(
    "Results/DropoutSimulation/N", N, "/",
    mode, "/", corstr_pres, ",", corstr_sev
  ),
  showWarnings = FALSE
)
dir.create(
  paste0(
    "Results/DropoutSimulation/N", N, "/",
    mode, "/", corstr_pres, ",", corstr_sev,
    "/age", age
  ),
  showWarnings = FALSE
)

path = paste0(
  "Results/DropoutSimulation/N", N, "/", mode, "/",
  corstr_pres, ",", corstr_sev, "/age", age,
  "/coef_pres_MC_", mc_seed, ".Rdata"
)

if (file.exists(path)) {
  
  print("Output already generated")
  
} else {
  
  # Load the data for the chosen age group
  dat <- read_excel(
    paste0(
      "Results/02_preprocess_data/preprocessed_IFS_data_age",
      age, ".xlsx"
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
  
  # Filter to keep only SUBJECT_IDs with full information (16 rows)
  complete_dat <- dat %>%
    group_by(SUBJECT_ID) %>%
    filter(n() == 16) %>%
    ungroup()
  
  # Get the superset of SUBJECT_IDs corresponding to complete information
  ids = unique(complete_dat$SUBJECT_ID)
  
  ########################################################################
  ### Create an MC dataset of size N by sampling IDs with replacement
  ########################################################################
  
  set.seed(mc_seed)
  sampled_ids <- sample(ids, N, replace = TRUE)
  
  MC_dataset = complete_dat[-c(1:nrow(complete_dat)), ]
  
  for (i in 1:N) {
    
    subdat = complete_dat %>%
      filter(SUBJECT_ID == sampled_ids[i])
    
    subdat$SUBJECT_ID = i
    
    MC_dataset = rbind(MC_dataset, subdat)
  }
  
  # Set true parameters
  sim_varnames = c(
    "gamma",
    "alpha",
    "alpha_1|2",
    "alpha_2|3",
    colnames(MC_dataset)[-c(1:2)]
  )
  
  obj = load("Results/05a_cpm_ee_wdb/coefs_pres_age9.RData")
  assign("coef_obj", get(obj))
  
  true_params = coef_obj[
    coef_obj$Variables %in% sim_varnames,
    2
  ]
  
  names(true_params) = sim_varnames
  
  temp = update_MC_dataset(MC_dataset, mc_seed)
  
  ######################
  ### Apply dropout
  ######################
  
  IDs_post_dropout = sort(
    sample(
      unique(temp$SUBJECT_ID),
      size = ceiling(N_post_dropout),
      replace = FALSE
    )
  )
  
  temp = temp[temp$SUBJECT_ID %in% IDs_post_dropout, ]
  
  print(length(unique(temp$SUBJECT_ID)))
  print(length(IDs_post_dropout))
  
  if (all(c(0, 1) %in% unique(temp$FRI_Score))) {
    
    MC_dataset = temp
    
    MC_output = fit_GEE_presence(
      dat = MC_dataset,
      corstr_pres = corstr_pres,
      kappa = 0.25,
      maxIter = 10
    )
    
    coef_pres = MC_output$coefs
    rho_pres = 1
    JK_corr_mat_pres = NA
    
    if (corstr_pres == "ar1" || corstr_pres == "exchangeable") {
      
      rho_pres = MC_output$rho_pres
      
    } else if (corstr_pres == "jackknifed") {
      
      JK_corr_mat_pres = MC_output$JK_corr_mat_pres
    }
    
    ##########################################################
    ## Get jackknifed estimates
    ##########################################################
    
    coef_pres_JK = matrix(
      ,
      nrow = length(true_params),
      ncol = N
    )
    
    rownames(coef_pres_JK) = names(true_params)
    
    count = 1
    
    for (ID in unique(MC_dataset$SUBJECT_ID)) {
      
      MC_dataset_JK = MC_dataset %>%
        filter(SUBJECT_ID != ID)
      
      if (all(c(0, 1) %in% unique(MC_dataset_JK$FRI_Score))) {
        
        MC_output_JK = fit_GEE_presence(
          dat = MC_dataset_JK,
          corstr_pres = corstr_pres,
          kappa = 0.25,
          maxIter = 10,
          reuse = TRUE,
          rho_pres = rho_pres,
          JK_corr_mat_pres = JK_corr_mat_pres
        )
        
        coef_pres_JK[-c(1, 3, 4), count] =
          MC_output_JK$coefs$Estimates
      }
      
      count = count + 1
      
      print(ID)
    }
    
    # Get standard errors
    JK_SD_pres = data.frame(
      apply(
        coef_pres_JK,
        MARGIN = 1,
        FUN = compute_JK_SE
      )
    )
    
    colnames(JK_SD_pres) = "SD"
    JK_SD_pres = JK_SD_pres[
      -c(1, 3, 4),
      ,
      drop = FALSE
    ]
    
    # Get standardized estimates
    std_coef_pres = coef_pres[, 2] / JK_SD_pres
    colnames(std_coef_pres) = "Standardized Estimate"
    
    mode = "presence"
    
    setwd(
      paste0(
        "Results/DropoutSimulation/N", N, "/",
        mode, "/", corstr_pres, ",", corstr_sev,
        "/age", age
      )
    )
    
    save(
      coef_pres,
      file = paste0("coef_pres_MC_", mc_seed, ".Rdata")
    )
    
    save(
      JK_SD_pres,
      file = paste0("JK_SD_MC_", mc_seed, ".Rdata")
    )
    
    save(
      std_coef_pres,
      file = paste0("std_coef_pres_MC_", mc_seed, ".Rdata")
    )
    
    if (corstr_pres == "ar1" || corstr_pres == "exchangeable") {
      
      save(
        rho_pres,
        file = paste0("rho_pres_MC_", mc_seed, ".Rdata")
      )
    }
    
  } else {
    
    print("MC dataset lacks both 1/2 FRI Scores.")
  }
}

end = Sys.time()
elapsed = end - start
elapsed