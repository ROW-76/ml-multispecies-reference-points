# Bootstrap simulation of the Rceattle model for Bering Sea groundfish.
# Fits single-species, single-species with estimated M, and multi-species
# models, applies the F40 harvest control rule, then generates 500 bootstrap
# replicates by resampling historical recruitment deviations.
#
# Data: BS2017SS, BS2017MS. Species: pollock, Pacific cod, arrowtooth flounder.

library(Rceattle)

data(BS2017SS) 
BS2017SS$projyr <- 2060
BS2017SS$fleet_control$proj_F_prop <-rep(1,7)
data("BS2017MS") # Note: the only difference is the residual mortality (M1_base) is lower
BS2017MS$projyr <- 2060
BS2017MS$fleet_control$proj_F_prop <-rep(1,7)
ss_run <- Rceattle::fit_mod(data_list = BS2017SS,
                            file = NULL,
                            phase = TRUE, # Phase the model
                            inits = NULL, # Initial parameters = 0
                            estimateMode = 0, # Estimate
                            random_rec = FALSE, # No random recruitment
                            msmMode = 0, # Single species mode
                            verbose = 1)

#  Single-species with estimated M
ss_run_M <- Rceattle::fit_mod(data_list = BS2017SS,
                              inits = ss_run$estimated_params, # Initial parameters = 0
                              file = NULL, # Don't save
                              estimateMode = 1, # Estimate hindcast only
                              random_rec = FALSE, # No random recruitment
                              M1Fun = build_M1(M1_model = 1),
                              msmMode = 0, # Single species mode
                              phase = TRUE,
                              verbose = 1)


ms_run <- Rceattle::fit_mod(data_list = BS2017MS,
                            inits = ss_run_M$estimated_params, # Initial parameters from single species ests
                            file = NULL, # Don't save
                            estimateMode = 1, # Estimate hindcast only
                            niter = 3, # 10 iterations around population and predation dynamics
                            random_rec = FALSE, # No random recruitment
                            M1Fun = build_M1(updateM1 = TRUE), # Fix residual M to values in data
                            msmMode = 1, # MSVPA based
                            suitMode = 0, # empirical suitability
                            verbose = 1)

# -- F that acheives 40% of SB0, where SB0 is derived from projecting all species simultaneously under no fishing
ms_run_fb40 <- Rceattle::fit_mod(data_list = BS2017MS,
                                 inits = ss_run_M$estimated_params, # Initial parameters from single species ests
                                 file = NULL, # Don't save
                                 estimateMode = 0, # Estimate hindcast only
                                 niter = 3, # 10 iterations around population and predation dynamics
                                 random_rec = FALSE, # No random recruitment
                                 HCR = build_hcr(HCR = 3, # Constant F HCR
                                                 DynamicHCR = FALSE, # Use dynamic reference points
                                                 Ftarget = 0.4), # F that achieves 40% SB0
                                 msmMode = 1, # MSVPA based
                                 suitMode = 0, # empirical suitability
                                 verbose = 1)

# -- F that acheives 40% of SB0, where SB0 is derived from first projecting arrowtooth and cod under no fishing, then projecting pollock under no fishing and cod/arrowtooth at SB40.
ms_run_fb40iter <- Rceattle::fit_mod(data_list = BS2017MS,
                                     inits = ss_run_M$estimated_params, # Initial parameters from single species ests
                                     file = NULL, # Don't save
                                     estimateMode = 0, # Estimate hindcast only
                                     niter = 3, # 10 iterations around population and predation dynamics
                                     random_rec = FALSE, # No random recruitment
                                     HCR = build_hcr(HCR = 3, # Constant F HCR
                                                     DynamicHCR = FALSE, # Use dynamic reference points
                                                     Ftarget = 0.4,
                                                     HCRorder = c(2,1,1)), # F that achieves 40% SB0
                                     msmMode = 1, # MSVPA based
                                     suitMode = 0, # empirical suitability
                                     verbose = 1)

library(parallel)

ms_model <- ms_run
original_model_fit <- ms_model
retro_data_list <- BS2017MS
lcol <- which(colnames(ms_model$estimated_params$rec_dev) == "2017")
Nsim <- 500

cores <- min(detectCores() - 2, Nsim)
cl <- makeCluster(cores)

clusterExport(cl, c("original_model_fit", "retro_data_list", "lcol", "Nsim"))
clusterEvalQ(cl, library(Rceattle))

model_object <- parLapply(cl, 1:Nsim, function(isim) {
  
  set.seed(8675309 + isim)
  
  sim_model <- original_model_fit
  
  for (isp in 1:3) {
    sim_model$estimated_params$rec_dev[isp, 1:lcol] <-
      sample(as.numeric(original_model_fit$estimated_params$rec_dev[isp, 1:lcol]),
             size = lcol,
             replace = TRUE)
  }
  
  sim_inits <- sim_model$estimated_params
  
  result <- tryCatch({
    fit <- Rceattle::fit_mod(
      data_list    = retro_data_list,
      inits        = sim_inits,
      file         = NULL,
      estimateMode = 2,
      niter        = 3,
      random_rec   = FALSE,
      HCR          = Rceattle::build_hcr(   # explicit namespace so workers find it
        HCR        = 3,
        DynamicHCR = FALSE,
        Ftarget    = 0.4,
        HCRorder   = c(2, 1, 1)),
      msmMode      = 1,
      suitMode     = 0,
      verbose      = 0    # suppress per-worker noise
    )
    cat(sprintf("Sim %d of %d completed successfully\n", isim, Nsim))
    fit
  }, error = function(e) {
    message(sprintf("Sim %d failed: %s", isim, e$message))
    NULL
  })
  
  result
})

stopCluster(cl)

# Summarise Ftargets, returning NA for any failed sims
ftargets <- sapply(model_object, function(m) {
  if (is.null(m)) return(NA)
  m$quantities$Ftarget
})

n_failed <- sum(is.na(ftargets))
cat(sprintf("\n%d of %d sims succeeded\n", Nsim - n_failed, Nsim))

print(summary(ftargets))