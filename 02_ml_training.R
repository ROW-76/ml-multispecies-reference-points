# XGBoost surrogate models for F40 and SB40.
# Reads the feature tables produced by 01_feature_extraction.R, assembles a
# wide per-simulation feature matrix per species, and trains a species- and
# target-specific XGBoost model under 5-fold cross-validation.
#
# Input: sim_extracted_cleaned.xlsx.
# Targets: F40 and SB40 for pollock, Pacific cod, and arrowtooth flounder.


library(readxl); library(dplyr); library(tidyr)
library(xgboost); library(caret)
library(ggplot2); library(gridExtra)

FILE    <- "sim_extracted_cleaned.xlsx"
SPECIES <- c("Pollock", "Cod", "Arrowtooth")
set.seed(42)

SPP_COLORS <- c(Pollock = "#1565C0", Cod = "#E65100", Arrowtooth = "#2E7D32")

#  Load
scalar <- read_excel(FILE, sheet = "sim_scalar")
spp    <- read_excel(FILE, sheet = "sim_spp")
age    <- read_excel(FILE, sheet = "sim_spp_age_collapsed")
pred   <- read_excel(FILE, sheet = "sim_pred_prey")
fleet  <- read_excel(FILE, sheet = "sim_fleet")
diet   <- read_excel(FILE, sheet = "sim_diet")

# feature blocks
wide_spp <- function(df, sp) {
  df %>% filter(Species == sp) %>% select(-Species) %>%
    rename_with(~ paste0(sp, "_", .), -Sim)
}
wide_age <- function(df, sp) {
  df %>% filter(Species == sp) %>% select(-Species) %>%
    rename_with(~ paste0(sp, "_age_", .), -Sim)
}
wide_pred <- function(df, sp) {
  df %>% filter(Predator == sp) %>%
    pivot_wider(id_cols = Sim, names_from = Prey,
                values_from = c(B_eaten_mean, suitability_mean, stom_div_bio_mean),
                names_glue = paste0(sp, "_pred_{.value}_{Prey}"))
}
wide_diet <- function(df, sp) {
  df %>% filter(Pred == sp) %>%
    pivot_wider(id_cols = Sim, names_from = Prey,
                values_from = diet_obs_prop_mean,
                names_glue = paste0(sp, "_diet_{Prey}"))
}
wide_fleet <- function(df) {
  df %>% pivot_wider(id_cols = Sim, names_from = Fleet,
                     values_from = c(F_flt_mean, catch_hat_mean, max_catch_hat_mean,
                                     index_q_mean, index_hat_mean),
                     names_glue = "fleet_{.value}_{Fleet}")
}

blocks <- setNames(lapply(SPECIES, function(sp) {
  wide_spp(spp, sp) %>%
    left_join(wide_age(age, sp),   by = "Sim") %>%
    left_join(wide_pred(pred, sp), by = "Sim") %>%
    left_join(wide_diet(diet, sp), by = "Sim")
}), SPECIES)

full <- scalar
for (sp in SPECIES) full <- left_join(full, blocks[[sp]], by = "Sim")
full <- left_join(full, wide_fleet(fleet), by = "Sim")
full[sapply(full, is.infinite)] <- NA

TARGET_COLS <- c(paste0(SPECIES, "_Ftarget"), paste0(SPECIES, "_SB40"))

#Feature column helper
feature_cols <- function(target_sp, target_type) {
  setdiff(names(full), c("Sim", TARGET_COLS))
}

#  Train, 5-fold CV 
run_model <- function(target_sp, target_type) {
  tcol  <- paste0(target_sp, if (target_type == "F40") "_Ftarget" else "_SB40")
  fcols <- feature_cols(target_sp, target_type)
  sub   <- full %>% select(all_of(c(fcols, tcol))) %>% drop_na(all_of(tcol)) %>%
    mutate(across(all_of(fcols), ~ ifelse(is.na(.), median(., na.rm=TRUE), .)))
  X <- as.matrix(sub[, fcols]);  y <- sub[[tcol]];  n <- nrow(sub)
  
  oof   <- numeric(n)
  folds <- createFolds(y, k = 5, list = TRUE, returnTrain = FALSE)
  params <- list(objective="reg:squarederror", eta=0.05,
                 max_depth=6, subsample=0.8, colsample_bytree=0.8)
  for (fold in folds) {
    m <- xgb.train(params, xgb.DMatrix(X[-fold,], label=y[-fold]), nrounds=500, verbose=0)
    oof[fold] <- predict(m, xgb.DMatrix(X[fold,]))
  }
  
  final <- xgb.train(params, xgb.DMatrix(X, label=y), nrounds=500, verbose=0)
  imp   <- xgb.importance(model=final) %>% head(10) %>% mutate(Target=tcol)
  
  list(target=tcol, species=target_sp, type=target_type,
       r2=cor(y,oof)^2, rmse=sqrt(mean((y-oof)^2)), mae=mean(abs(y-oof)),
       n=n, actual=y, predicted=oof, importance=imp)
}

cat("Running models...\n")
results <- list()
for (ttype in c("F40","SB40")) for (sp in SPECIES) {
  key <- paste0(sp,"_",ttype)
  cat("  Fitting", key, "...\n")
  results[[key]] <- run_model(sp, ttype)
}

# Metrics table 
metrics_df <- do.call(rbind, lapply(results, function(r)
  data.frame(Target=r$target, Species=r$species, Type=r$type,
             R2=round(r$r2,4), RMSE=round(r$rmse,4), MAE=round(r$mae,4), N=r$n)))
cat("\n CV Metrics (5-fold) \n"); print(metrics_df, row.names=FALSE)

#  Plot 
theme_fish <- theme_bw(base_size=11) +
  theme(plot.title=element_text(face="bold", size=11),
        plot.subtitle=element_text(size=9, color="grey40"),
        strip.background=element_rect(fill="grey92"))

filter_type <- function(type) Filter(function(r) r$type == type, results)

#  R² bar: F40 & SB40 separately 
r2_plot <- function(type) {
  df <- metrics_df %>% filter(Type == type)
  ggplot(df, aes(x=Species, y=R2, fill=Species)) +
    geom_col(width=0.55, show.legend=FALSE) +
    geom_text(aes(label=round(R2,3)), vjust=-0.4, size=3.8, fontface="bold") +
    scale_fill_manual(values=SPP_COLORS) +
    scale_y_continuous(limits=c(0,1.1), breaks=seq(0,1,0.2)) +
    labs(title=paste0(type, " — R² (5-fold CV)"), x=NULL, y="R²") +
    theme_fish
}

# Actual vs Predicted: F40 & SB40 
avp_panel <- function(r) {
  df <- data.frame(actual=r$actual, predicted=r$predicted)
  ggplot(df, aes(x=actual, y=predicted)) +
    geom_point(alpha=0.4, size=1.2, color=SPP_COLORS[r$species]) +
    geom_abline(slope=1, intercept=0, color="red", linetype="dashed", linewidth=0.8) +
    labs(title=r$species,
         subtitle=paste0("R²=",round(r$r2,3),"  RMSE=",round(r$rmse,4)),
         x="Actual", y="Predicted") +
    theme_fish
}

avp_grid <- function(type) {
  panels <- lapply(filter_type(type), avp_panel)
  grid.arrange(grobs=panels, ncol=3,
               top=grid::textGrob(paste0(type," — Actual vs Predicted"),
                                  gp=grid::gpar(fontface="bold", fontsize=13)))
}

# Feature importance: F40 & SB40 
imp_panel <- function(r) {
  df <- r$importance
  ggplot(df, aes(x=reorder(Feature, Gain), y=Gain)) +
    geom_col(show.legend=FALSE, fill=SPP_COLORS[r$species]) +
    coord_flip() +
    labs(title=r$species, x=NULL, y="Gain") +
    theme_fish
}

imp_grid <- function(type) {
  panels <- lapply(filter_type(type), imp_panel)
  grid.arrange(grobs=panels, ncol=3,
               top=grid::textGrob(paste0(type," — Top 10 Feature Importances"),
                                  gp=grid::gpar(fontface="bold", fontsize=13)))
}

#  Display
# R² bars
grid.arrange(r2_plot("F40"), r2_plot("SB40"), ncol=2)

# Actual vs Predicted
avp_grid("F40")
avp_grid("SB40")

# Feature Importance
imp_grid("F40")
imp_grid("SB40")