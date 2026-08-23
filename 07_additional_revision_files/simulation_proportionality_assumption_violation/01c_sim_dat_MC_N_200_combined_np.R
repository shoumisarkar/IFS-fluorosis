#############################################
### Read command-line arguments
#############################################

args <- commandArgs(trailingOnly = TRUE)

mc_seed <- as.numeric(args[1])
age     <- as.numeric(args[2])

start <- Sys.time()


#############################################
### Load libraries and functions
#############################################

library(readxl)
library(dplyr)
library(MASS)

N <- 200

corstr_pres <- "exchangeable"
corstr_sev  <- "exchangeable"

base_dir <- "/blue/somnath.datta/shoumisarkar/Fluorosis-Revision"

setwd(base_dir)

source(file.path(base_dir, "Codes/functions.R"))

print(paste0("Running with MC seed ", mc_seed))
print(paste0("Age: ", age))
print(paste0("Correlation structures: ", corstr_pres, ", ", corstr_sev))


#############################################
### Define output directories
#############################################

mode <- "combined"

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


#############################################
### Check whether output already exists
#############################################

output_file <- file.path(
  output_dir,
  paste0("coef_pres_MC_", mc_seed, ".Rdata")
)

if (file.exists(output_file)) {
  
  print("Output already generated")
  
} else {
  
  
  #############################################
  ### Load data for the selected age
  #############################################
  
  dat <- read_excel(
    file.path(
      "Results",
      "02_preprocess_data",
      paste0("preprocessed_IFS_data_age", age, ".xlsx")
    )
  )
  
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
    size = N,
    replace = TRUE
  )
  
  MC_dataset <- complete_dat[0, ]
  
  for (i in seq_len(N)) {
    
    subdat <- complete_dat %>%
      filter(SUBJECT_ID == sampled_ids[i])
    
    subdat$SUBJECT_ID <- i
    
    MC_dataset <- rbind(MC_dataset, subdat)
  }
  
  
  #############################################
  ### Set true parameter values
  #############################################
  
  sim_varnames <- c(
    "gamma",
    "alpha",
    "alpha_1|2",
    "alpha_2|3",
    colnames(MC_dataset)[-c(1:2)]
  )
  
  coef_obj <- get(
    load("Results/05a_cpm_ee_wdb/coefs_pres_age9.RData")
  )
  
  true_params <- coef_obj[
    coef_obj$Variables %in% sim_varnames,
    2
  ]
  
  names(true_params) <- sim_varnames
  
  
  #############################################
  ### Generate simulated outcomes
  #############################################
  
  temp <- update_MC_dataset_np(
    dataset = MC_dataset,
    seed = mc_seed
  )
  
  
  #############################################
  ### Check whether severity categories exist
  #############################################
  
  if (all(c(1, 2) %in% unique(temp$FRI_Score))) {
    
    MC_dataset <- temp
    
    
    ###########################################
    ### Load separate-model estimates
    ###########################################
    
    path_pres <- file.path(
      base_dir,
      "Results",
      "Simulation",
      paste0("N", N),
      "presence",
      paste0(corstr_pres, ",", corstr_sev),
      paste0("age", age),
      paste0("coef_pres_MC_", mc_seed, ".Rdata")
    )
    
    sep_pres_coef <- get(load(path_pres))$Estimates
    
    
    path_sev <- file.path(
      base_dir,
      "Results",
      "Simulation",
      paste0("N", N),
      "severity",
      paste0(corstr_pres, ",", corstr_sev),
      paste0("age", age),
      paste0("coef_sev_MC_", mc_seed, ".Rdata")
    )
    
    sep_sev_coef <- get(load(path_sev))$Estimates
    
    
    ###########################################
    ### Fit combined GEE
    ###########################################
    
    MC_output <- fit_GEE_combined(
      dat = MC_dataset,
      corstr_pres = corstr_pres,
      corstr_sev = corstr_sev,
      sep_pres_coef = sep_pres_coef,
      sep_sev_coef = sep_sev_coef,
      kappa = 0.25
    )
    
    coef_pres <- MC_output$pres_coefs
    coef_sev  <- MC_output$sev_coefs
    
    gamma <- coef_pres[1, 2]
    
    
    ###########################################
    ### Extract correlation parameters
    ###########################################
    
    rho_pres <- 1
    rho_sev  <- 1
    
    JK_corr_mat_pres <- NA
    JK_corr_mat_sev  <- NA
    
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
    
    
    ###########################################
    ### Jackknife estimates
    ###########################################
    
    coef_pres_JK <- matrix(
      NA,
      nrow = length(true_params),
      ncol = N,
      dimnames = list(names(true_params), NULL)
    )
    
    coef_sev_JK <- coef_pres_JK
    
    count <- 1
    
    for (ID in unique(MC_dataset$SUBJECT_ID)) {
      
      MC_dataset_JK <- MC_dataset %>%
        filter(SUBJECT_ID != ID)
      
      if (all(c(1, 2) %in% unique(MC_dataset_JK$FRI_Score))) {
        
        MC_output_JK <- fit_GEE_combined(
          dat = MC_dataset_JK,
          corstr_pres = corstr_pres,
          corstr_sev = corstr_sev,
          sep_pres_coef = sep_pres_coef,
          sep_sev_coef = sep_sev_coef,
          kappa = 0.25,
          reuse = TRUE,
          rho_pres = rho_pres,
          rho_sev = rho_sev,
          JK_corr_mat_pres = JK_corr_mat_pres,
          JK_corr_mat_sev = JK_corr_mat_sev
        )
        
        coef_pres_JK[-c(1, 3, 4), count] <-
          MC_output_JK$pres_coefs$Estimates[-c(1, 3, 4)]
        
        coef_sev_JK[-c(1, 2), count] <-
          MC_output_JK$sev_coefs$Estimates[-c(1, 2)]
      }
      
      print(ID)
      
      count <- count + 1
    }
    
    
    ###########################################
    ### Calculate jackknife standard errors
    ###########################################
    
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
    
    
    ###########################################
    ### Calculate standardized estimates
    ###########################################
    
    std_coef_pres <- coef_pres[, 2] / JK_SD_pres
    std_coef_sev  <- coef_sev[, 2] / JK_SD_sev
    
    
    ###########################################
    ### Save results
    ###########################################
    
    save(
      gamma,
      file = file.path(
        output_dir,
        paste0("gamma_MC_", mc_seed, ".Rdata")
      )
    )
    
    save(
      coef_pres,
      file = file.path(
        output_dir,
        paste0("coef_pres_MC_", mc_seed, ".Rdata")
      )
    )
    
    save(
      coef_sev,
      file = file.path(
        output_dir,
        paste0("coef_sev_MC_", mc_seed, ".Rdata")
      )
    )
    
    if (corstr_pres %in% c("ar1", "exchangeable")) {
      
      save(
        rho_pres,
        file = file.path(
          output_dir,
          paste0("rho_pres_MC_", mc_seed, ".Rdata")
        )
      )
      
      save(
        rho_sev,
        file = file.path(
          output_dir,
          paste0("rho_sev_MC_", mc_seed, ".Rdata")
        )
      )
    }
    
    save(
      JK_SD_pres,
      file = file.path(
        output_dir,
        paste0("pres_JK_SD_MC_", mc_seed, ".Rdata")
      )
    )
    
    save(
      JK_SD_sev,
      file = file.path(
        output_dir,
        paste0("sev_JK_SD_MC_", mc_seed, ".Rdata")
      )
    )
    
    save(
      std_coef_pres,
      file = file.path(
        output_dir,
        paste0("std_coef_pres_MC_", mc_seed, ".Rdata")
      )
    )
    
    save(
      std_coef_sev,
      file = file.path(
        output_dir,
        paste0("std_coef_sev_MC_", mc_seed, ".Rdata")
      )
    )
    
    print("Combined model completed successfully.")
    
  } else {
    
    print("MC dataset lacks both 1/2 FRI Scores.")
  }
}


#############################################
### End
#############################################

end <- Sys.time()

elapsed <- end - start

print(elapsed)