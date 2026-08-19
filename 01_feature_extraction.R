# Feature extraction from bootstrap simulation output.
# Collapses each of the 500 simulations (model_object, from
# 00_bootstrap_simulation.R) into fixed-length per-simulation feature
# tables: scalar reference points, species-level state and rate summaries,
# age-structured mortality and abundance, predator-prey consumption,
# fleet-level catch and index fit, and diet composition.
#
# Output: sim_extracted_final.xlsx, one sheet per feature table.

library(dplyr)
library(tidyr)
library(openxlsx)

SPP    <- c("Pollock", "Cod", "Arrowtooth")
FLEETS <- c("Pollock", "Cod", "ATF", "BT_Pollock", "BT_Cod", "BT_ATF", "EIT_Pollock")
SURVEY_FLEETS <- c("BT_Pollock", "BT_Cod", "BT_ATF", "EIT_Pollock")
STYR   <- 1979
ENDYR  <- 2017
PROJYR <- 2060
NYRS   <- PROJYR - STYR + 1
HIST   <- seq_len(ENDYR - STYR + 1)
YR2017 <- length(HIST)
LAST   <- NYRS
NAGES  <- 21
NSPP   <- 3
NFLEET <- 7
FLEET_SPP <- c(1, 2, 3, 1, 2, 3, 1)

cat("Extracting from", sum(!sapply(model_object, is.null)), "valid sims\n\n")

m_ref      <- Filter(Negate(is.null), model_object)[[1]]
comp_meta  <- m_ref$data_list$comp_data[, c("Fleet_name", "Fleet_code", "Species", "Year")]
diet_meta  <- m_ref$data_list$diet_data[, c("Pred", "Prey", "Pred_age", "Prey_age")]
NAGE_COMP  <- ncol(m_ref$quantities$comp_hat)

cat("Sheet 1/9: sim_scalar...\n")

sim_scalar <- do.call(rbind, lapply(seq_along(model_object), function(i) {
  m <- model_object[[i]]
  if (is.null(m)) return(NULL)
  q <- m$quantities
  
  row <- data.frame(Sim = i, jnll = q$jnll)
  
  spp_vecs <- c("R_sd", "steepness", "gam_a", "gam_b", "avg_R", "R_init", "R0",
                "vulnerability_other", "SPRtarget", "SPRlimit", "SPR0",
                "SPRFinit", "Flimit", "Ftarget")
  for (v in spp_vecs)
    for (s in 1:NSPP)
      row[[paste0(SPP[s], "_", v)]] <- as.numeric(q[[v]])[s]
  
  for (s in 1:NSPP) {
    row[[paste0(SPP[s], "_SB40")]]          <- q$SBF[s, LAST]
    row[[paste0(SPP[s], "_DynamicSBF_2060")]] <- q$DynamicSBF[s, LAST]
    row[[paste0(SPP[s], "_DynamicSB0_2060")]] <- q$DynamicSB0[s, LAST]
    row[[paste0(SPP[s], "_DynamicB0_2060")]]  <- q$DynamicB0[s,  LAST]
    row[[paste0(SPP[s], "_B0")]]              <- q$B0[s, 1]
    row[[paste0(SPP[s], "_SB0")]]             <- q$SB0[s, 1]
    row[[paste0(SPP[s], "_proj_F_2060")]]     <- q$proj_F[s, LAST]
  }
  
  for (f in 1:NFLEET)
    row[[paste0(FLEETS[f], "_flt_sel_maxage")]] <- q$flt_sel_maxage[f]
  
  for (pred in 1:NSPP)
    for (prey in 1:NSPP)
      row[[paste0("vuln_", SPP[pred], "_eats_", SPP[prey])]] <- q$vulnerability[pred, prey]
  
  for (f in 1:NFLEET)
    row[[paste0(FLEETS[f], "_comp_n_mean")]] <- mean(
      q$comp_n[comp_meta$Fleet_code == f, 1], na.rm = TRUE)
  
  ln_isd <- names(q$ln_index_sd)
  for (sf in SURVEY_FLEETS)
    row[[paste0(sf, "_ln_index_sd_mean")]] <- mean(
      q$ln_index_sd[ln_isd == sf], na.rm = TRUE)
  
  ln_csd <- names(q$ln_catch_sd)
  spp_map <- c("Pollock" = "Pollock", "Cod" = "Cod", "ATF" = "Arrowtooth")
  for (sn in names(spp_map))
    row[[paste0(spp_map[[sn]], "_ln_catch_sd_mean")]] <- mean(
      q$ln_catch_sd[ln_csd == sn], na.rm = TRUE)
  
  for (f in 1:NFLEET) {
    row[[paste0(FLEETS[f], "_jnll_comp_total")]]      <- sum(as.numeric(q$jnll_comp[, f]),             na.rm = TRUE)
    row[[paste0(FLEETS[f], "_unwt_jnll_comp_total")]] <- sum(as.numeric(q$unweighted_jnll_comp[, f]),  na.rm = TRUE)
  }
  
  row
}))
cat(sprintf("  %d rows x %d cols\n", nrow(sim_scalar), ncol(sim_scalar)))

cat("Sheet 2/9: sim_spp...\n")

sim_spp <- do.call(rbind, lapply(seq_along(model_object), function(i) {
  m <- model_object[[i]]
  if (is.null(m)) return(NULL)
  q <- m$quantities
  
  do.call(rbind, lapply(1:NSPP, function(s) {
    row <- data.frame(Sim = i, Species = SPP[s])
    
    state_2017 <- c("ssb", "log_ssb", "biomass", "exploitable_biomass",
                    "ssb_depletion", "biomass_depletion",
                    "DynamicSBF", "DynamicSB0", "DynamicB0")
    for (v in state_2017)
      row[[v]] <- q[[v]][s, YR2017]
    
    regime_mean <- c("F_spp", "R", "R_hat", "fT")
    for (v in regime_mean)
      row[[v]] <- mean(q[[v]][s, HIST], na.rm = TRUE)
    
    row[["SB0"]] <- q$SB0[s, 1]
    row[["B0"]]  <- q$B0[s, 1]
    
    row[["NByageF_2017"]] <- sum(q$NByageF[s, 1, , YR2017], na.rm = TRUE)
    row[["NByage0_2017"]] <- sum(q$NByage0[s, 1, , YR2017], na.rm = TRUE)
    row[["avgN_2017"]]    <- sum(q$avgN_at_age[s, 1, , YR2017], na.rm = TRUE)
    
    catch_idx_hist <- ((s - 1) * NYRS) + HIST
    row[["catch_hat_mean"]]     <- mean(q$catch_hat[catch_idx_hist],     na.rm = TRUE)
    row[["max_catch_hat_mean"]] <- mean(q$max_catch_hat[catch_idx_hist], na.rm = TRUE)
    
    row
  }))
}))
cat(sprintf("  %d rows x %d cols\n", nrow(sim_spp), ncol(sim_spp)))

cat("Sheet 3/9: sim_spp_age...\n")

sim_spp_age <- do.call(rbind, lapply(seq_along(model_object), function(i) {
  m <- model_object[[i]]
  if (is.null(m)) return(NULL)
  q <- m$quantities
  
  do.call(rbind, lapply(1:NSPP, function(s) {
    do.call(rbind, lapply(1:NAGES, function(a) {
      row <- data.frame(Sim = i, Species = SPP[s], Age = a)
      
      row[["N_at_age_2017"]]       <- q$N_at_age[s, 1, a, YR2017]
      row[["biomass_at_age_2017"]] <- q$biomass_at_age[s, 1, a, YR2017]
      row[["NByageF_2017"]]        <- q$NByageF[s, 1, a, YR2017]
      row[["NByage0_2017"]]        <- q$NByage0[s, 1, a, YR2017]
      row[["avgN_at_age_2017"]]    <- q$avgN_at_age[s, 1, a, YR2017]
      
      N_vec <- q$N_at_age[s, 1, a, HIST]
      wt    <- N_vec + 1e-10
      
      rate_vars <- c("F_spp_at_age", "M_at_age", "M1_at_age", "M2_at_age",
                     "Z_at_age", "ration", "suit_other")
      for (v in rate_vars)
        row[[paste0(v, "_Nwtd")]] <- weighted.mean(q[[v]][s, 1, a, HIST], w = wt, na.rm = TRUE)
      
      row[["consumption_at_age_mean"]] <- mean(q$consumption_at_age[s, 1, a, HIST], na.rm = TRUE)
      row[["B_eaten_as_prey_mean"]]    <- mean(q$B_eaten_as_prey[s, 1, a, HIST],    na.rm = TRUE)
      row[["avail_food_mean"]]         <- mean(q$avail_food[s, 1, a, HIST],          na.rm = TRUE)
      
      row[["pop_scalar"]]   <- q$pop_scalar[s, a]
      row[["NbyageSPR_s1"]] <- q$NbyageSPR[1, s, a]
      row[["NbyageSPR_s2"]] <- q$NbyageSPR[2, s, a]
      row[["NbyageSPR_s3"]] <- q$NbyageSPR[3, s, a]
      row[["NbyageSPR_s4"]] <- q$NbyageSPR[4, s, a]
      
      row
    }))
  }))
}))
cat(sprintf("  %d rows x %d cols\n", nrow(sim_spp_age), ncol(sim_spp_age)))

cat("Sheet 4/9: sim_spp_age_collapsed...\n")

sim_spp_age_collapsed <- sim_spp_age %>%
  group_by(Sim, Species) %>%
  summarise(
    N_total_2017              = sum(N_at_age_2017,           na.rm = TRUE),
    biomass_total_2017        = sum(biomass_at_age_2017,     na.rm = TRUE),
    NByageF_total_2017        = sum(NByageF_2017,            na.rm = TRUE),
    NByage0_total_2017        = sum(NByage0_2017,            na.rm = TRUE),
    avgN_total_2017           = sum(avgN_at_age_2017,        na.rm = TRUE),
    consumption_total         = sum(consumption_at_age_mean, na.rm = TRUE),
    B_eaten_as_prey_total     = sum(B_eaten_as_prey_mean,    na.rm = TRUE),
    F_wmean                   = weighted.mean(F_spp_at_age_Nwtd, w = N_at_age_2017 + 1e-10, na.rm = TRUE),
    M_wmean                   = weighted.mean(M_at_age_Nwtd,     w = N_at_age_2017 + 1e-10, na.rm = TRUE),
    M1_wmean                  = weighted.mean(M1_at_age_Nwtd,    w = N_at_age_2017 + 1e-10, na.rm = TRUE),
    M2_wmean                  = weighted.mean(M2_at_age_Nwtd,    w = N_at_age_2017 + 1e-10, na.rm = TRUE),
    Z_wmean                   = weighted.mean(Z_at_age_Nwtd,     w = N_at_age_2017 + 1e-10, na.rm = TRUE),
    ration_wmean              = weighted.mean(ration_Nwtd,       w = N_at_age_2017 + 1e-10, na.rm = TRUE),
    suit_other_wmean          = weighted.mean(suit_other_Nwtd,   w = N_at_age_2017 + 1e-10, na.rm = TRUE),
    avail_food_mean           = mean(avail_food_mean,            na.rm = TRUE),
    mean_age                  = weighted.mean(Age, w = N_at_age_2017 + 1e-10, na.rm = TRUE),
    .groups = "drop"
  )

m2_wide <- sim_spp_age %>%
  select(Sim, Species, Age, M2_at_age_Nwtd) %>%
  pivot_wider(id_cols = c(Sim, Species), names_from = Age,
              values_from = M2_at_age_Nwtd, names_glue = "M2_age{Age}")

sim_spp_age_collapsed <- sim_spp_age_collapsed %>%
  left_join(m2_wide, by = c("Sim", "Species"))

cat(sprintf("  %d rows x %d cols\n", nrow(sim_spp_age_collapsed), ncol(sim_spp_age_collapsed)))

cat("Sheet 5/9: sim_pred_prey...\n")

sim_pred_prey <- do.call(rbind, lapply(seq_along(model_object), function(i) {
  m <- model_object[[i]]
  if (is.null(m)) return(NULL)
  q <- m$quantities
  
  do.call(rbind, lapply(1:NSPP, function(pred) {
    do.call(rbind, lapply(1:NSPP, function(prey) {
      b_ts   <- sapply(HIST, function(t) sum( q$B_eaten[pred, prey, , , t],      na.rm = TRUE))
      s_ts   <- sapply(HIST, function(t) mean(q$suitability[pred, prey, , , t],  na.rm = TRUE))
      sd_ts  <- sapply(HIST, function(t) mean(q$stom_div_bio[pred, prey, , , t], na.rm = TRUE))
      
      data.frame(
        Sim              = i,
        Predator         = SPP[pred],
        Prey             = SPP[prey],
        B_eaten_mean     = mean(b_ts,  na.rm = TRUE),
        suitability_mean = mean(s_ts,  na.rm = TRUE),
        stom_div_bio_mean= mean(sd_ts, na.rm = TRUE)
      )
    }))
  }))
}))
cat(sprintf("  %d rows x %d cols\n", nrow(sim_pred_prey), ncol(sim_pred_prey)))

cat("Sheet 6/9: sim_fleet...\n")

survey_offsets <- list(BT_Pollock=1, BT_Cod=40, BT_ATF=79, EIT_Pollock=118)
survey_lengths <- list(BT_Pollock=39, BT_Cod=39, BT_ATF=39, EIT_Pollock=11)

sim_fleet <- do.call(rbind, lapply(seq_along(model_object), function(i) {
  m <- model_object[[i]]
  if (is.null(m)) return(NULL)
  q <- m$quantities
  
  do.call(rbind, lapply(1:NFLEET, function(f) {
    row <- data.frame(Sim = i, Fleet = FLEETS[f], Fleet_id = f)
    
    row[["F_flt_mean"]]  <- mean(q$F_flt[f, HIST], na.rm = TRUE)
    row[["index_q_mean"]]<- mean(q$index_q[f, ],   na.rm = TRUE)
    
    sp <- FLEET_SPP[f]
    catch_idx <- ((sp - 1) * NYRS) + HIST
    row[["catch_hat_mean"]]     <- mean(q$catch_hat[catch_idx],     na.rm = TRUE)
    row[["max_catch_hat_mean"]] <- mean(q$max_catch_hat[catch_idx], na.rm = TRUE)
    
    ln_isd <- names(q$ln_index_sd)
    if (FLEETS[f] %in% SURVEY_FLEETS) {
      off <- survey_offsets[[FLEETS[f]]]
      len <- survey_lengths[[FLEETS[f]]]
      idx <- off:(off + len - 1)
      row[["index_hat_mean"]]     <- mean(q$index_hat[idx],     na.rm = TRUE)
      row[["log_index_hat_mean"]] <- mean(q$log_index_hat[idx], na.rm = TRUE)
      row[["ln_index_sd_mean"]]   <- mean(q$ln_index_sd[ln_isd == FLEETS[f]], na.rm = TRUE)
    } else {
      row[["index_hat_mean"]]     <- NA_real_
      row[["log_index_hat_mean"]] <- NA_real_
      row[["ln_index_sd_mean"]]   <- NA_real_
    }
    
    row
  }))
}))
cat(sprintf("  %d rows x %d cols\n", nrow(sim_fleet), ncol(sim_fleet)))

cat("Sheet 7/9: sim_fleet_age...\n")

sim_fleet_age <- do.call(rbind, lapply(seq_along(model_object), function(i) {
  m <- model_object[[i]]
  if (is.null(m)) return(NULL)
  q <- m$quantities
  
  do.call(rbind, lapply(1:NFLEET, function(f) {
    row <- data.frame(Sim = i, Fleet = FLEETS[f], Fleet_id = f)
    for (a in 1:NAGES) {
      row[[paste0("sel_age",       a)]] <- mean(q$sel[f,       1, a, HIST], na.rm = TRUE)
      row[[paste0("F_flt_age_age", a)]] <- mean(q$F_flt_age[f, 1, a, HIST], na.rm = TRUE)
    }
    row
  }))
}))
cat(sprintf("  %d rows x %d cols\n", nrow(sim_fleet_age), ncol(sim_fleet_age)))

cat("Sheet 8/9: sim_comp...\n")

sim_comp <- do.call(rbind, lapply(seq_along(model_object), function(i) {
  m <- model_object[[i]]
  if (is.null(m)) return(NULL)
  q <- m$quantities
  
  df_all <- cbind(
    comp_meta,
    as.data.frame(q$comp_hat),
    as.data.frame(q$comp_obs),
    as.data.frame(q$true_age_comp_hat),
    as.data.frame(q$age_obs_hat),
    as.data.frame(q$age_hat))
  
  names(df_all) <- c("Fleet_name", "Fleet_code", "Species", "Year",
                     paste0("comp_hat_age",      1:NAGE_COMP),
                     paste0("comp_obs_age",      1:NAGE_COMP),
                     paste0("true_comp_hat_age", 1:NAGE_COMP),
                     paste0("age_obs_hat_age",   1:NAGE_COMP),
                     paste0("age_hat_age",        1:NAGE_COMP))
  
  age_cols <- setdiff(names(df_all), c("Fleet_name", "Fleet_code", "Species", "Year"))
  safe_mean <- function(x) {
    v <- mean(x, na.rm = TRUE)
    if (is.nan(v) || is.infinite(v)) NA_real_ else v
  }
  collapsed <- df_all %>%
    group_by(Fleet_name, Fleet_code, Species) %>%
    summarise(across(all_of(age_cols), safe_mean), .groups = "drop")
  
  cbind(data.frame(Sim = i), collapsed)
}))
cat(sprintf("  %d rows x %d cols\n", nrow(sim_comp), ncol(sim_comp)))

cat("Sheet 9/9: sim_diet...\n")

sim_diet <- do.call(rbind, lapply(seq_along(model_object), function(i) {
  m <- model_object[[i]]
  if (is.null(m)) return(NULL)
  q <- m$quantities
  
  df <- cbind(diet_meta,
              diet_hat_prop = q$diet_hat[, 2],
              diet_obs_prop = q$diet_obs[, 2],
              diet_obs_n    = q$diet_obs[, 1])
  
  collapsed <- df %>%
    group_by(Pred, Prey) %>%
    summarise(
      diet_hat_prop_mean = mean(tapply(diet_hat_prop, Pred_age, sum, na.rm = TRUE), na.rm = TRUE),
      diet_obs_prop_mean = mean(tapply(diet_obs_prop, Pred_age, sum, na.rm = TRUE), na.rm = TRUE),
      diet_obs_n_mean    = mean(diet_obs_n, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    mutate(Predator = SPP[Pred], Prey_spp = SPP[Prey])
  
  cbind(data.frame(Sim = i), collapsed)
}))
cat(sprintf("  %d rows x %d cols\n", nrow(sim_diet), ncol(sim_diet)))

cat("\nWriting sim_extracted_final.xlsx...\n")

wb <- createWorkbook()
sheets <- list(
  sim_scalar             = sim_scalar,
  sim_spp                = sim_spp,
  sim_spp_age            = sim_spp_age,
  sim_spp_age_collapsed  = sim_spp_age_collapsed,
  sim_pred_prey          = sim_pred_prey,
  sim_fleet              = sim_fleet,
  sim_fleet_age          = sim_fleet_age,
  sim_comp               = sim_comp,
  sim_diet               = sim_diet
)

for (nm in names(sheets)) {
  addWorksheet(wb, nm)
  writeData(wb, nm, sheets[[nm]])
}

saveWorkbook(wb, "sim_extracted_final.xlsx", overwrite = TRUE)
cat("\n=== Done: sim_extracted_final.xlsx ===\n")
for (nm in names(sheets))
  cat(sprintf("  %-26s %6d rows x %3d cols\n", nm, nrow(sheets[[nm]]), ncol(sheets[[nm]])))