release = "2.1.0"
library(splines)
library(dplyr)
library(tidyr)
library(parallel)
library(zoo)

args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) >= 4)
cohort <- match.arg(args[1], c("mimic","eicu"))
hours <- as.integer(args[2])
stopifnot(hours %in% c(72,96))
out <- file.path(args[4], paste0(cohort, "_", hours))
dir.create(out, recursive=TRUE, showWarnings=FALSE)
name <- switch(cohort, mimic="mimic_lab_level_all.csv", eicu="eicu_lab_level_enlarge.csv")
raw_data <- read.csv(file.path(args[3],name),na.strings=c("NULL","NA",""))
raw_data <- subset(raw_data, time_hours >= 0 & time_hours <= hours)
safe_min <- function(x) { if(all(is.na(x))) NA_real_ else min(x, na.rm = TRUE) }
safe_max <- function(x) { if(all(is.na(x))) NA_real_ else max(x, na.rm = TRUE) }

clean_df <- raw_data %>%

  mutate(
    time_bin = floor(time_hours / 6) * 6,
    value = suppressWarnings(as.numeric(value))
  ) %>%
  group_by(stay_id, time_bin, variable_name) %>%
  summarise(

    value = if (first(variable_name) == "PLT") {
      safe_min(value)
    } else {
      safe_max(value)
    },
    .groups = "drop"
  ) %>%
  pivot_wider(names_from = variable_name, values_from = value) %>%
  group_by(stay_id) %>%

  complete(time_bin = seq(min(time_bin, na.rm = TRUE),
                          max(time_bin, na.rm = TRUE),
                          by = 6)) %>%
  arrange(stay_id, time_bin) %>%
  mutate(

    PLT = na.locf(PLT, na.rm = FALSE, maxgap = 2),
    INR = na.locf(INR, na.rm = FALSE, maxgap = 2),
    mSOFA = na.locf(mSOFA, na.rm = FALSE, maxgap = 2)
  ) %>%
  filter(!is.na(PLT) & !is.na(INR) & !is.na(mSOFA)) %>%
  filter(n() >= 3) %>%
  mutate(
    score_plt = case_when(PLT < 100 ~ 2, PLT < 150 ~ 1, TRUE ~ 0),
    score_inr = case_when(INR > 1.4 ~ 2, INR > 1.2 ~ 1, TRUE ~ 0),
    score_sofa = case_when(mSOFA >= 2 ~ 2, mSOFA == 1 ~ 1, TRUE ~ 0),
    SIC = score_plt + score_inr + score_sofa
  ) %>%
  ungroup()

cat("Aligned stays", n_distinct(clean_df$stay_id), "\n")
write.csv(clean_df, file.path(out,"aligned.csv"),row.names=FALSE)
message("Aligned observations saved.")
if (!("--align-only" %in% args)) {
  library(lcmm)

  obs_min <- floor(min(clean_df$time_bin))
  obs_max <- ceiling(max(clean_df$time_bin))
  spline_model <- ns(clean_df$time_bin, df = 3, Boundary.knots = c(obs_min, obs_max))

  clean_df$T1 <- spline_model[, 1]
  clean_df$T2 <- spline_model[, 2]
  clean_df$T3 <- spline_model[, 3]

  clean_df_df <- as.data.frame(clean_df)

  m1_sic <- lcmm(
    SIC ~ T1 + T2 + T3,
    random = ~ 1,
    subject = "stay_id",
    link = "thresholds",
    data = clean_df_df
  )

  n_cores <- max(1L, as.integer(Sys.getenv("LCMM_WORKERS", "1")))
  candidate_classes <- 2:4
  models <- list()

  for (k in candidate_classes) {
    cat(sprintf("   -> Fitting k=%d...\n", k))
    set.seed(2026)

    gs_call <- bquote(gridsearch(
      rep = 30, maxiter = 100, minit = m1_sic,
      lcmm(
        SIC ~ T1 + T2 + T3,
        mixture = ~ T1 + T2 + T3,
        random = ~ 1,
        subject = "stay_id",
        classmb = ~ 1,
        ng = .(k),
        link = "thresholds",
        data = clean_df_df,
        verbose = FALSE
      ),
      cl = if(n_cores > 1L) n_cores else NULL
    ))

    models[[paste0("k", k)]] <- eval(gs_call)
    model_filename <- sprintf("refit_k%d.rds", k)
    saveRDS(models[[paste0("k", k)]], file = file.path(out, model_filename))
  }



  eval_results <- data.frame(
    K = candidate_classes,
    BIC = NA,
    SABIC = NA,
    Entropy = NA,
    Min_Class_Pct = NA,
    Mean_PostProb = NA,
    Convergence = NA
  )

  for (i in seq_along(candidate_classes)) {
    k <- candidate_classes[i]
    m <- models[[paste0("k", k)]]

    eval_results$Convergence[i] <- m$conv

    eval_results$BIC[i] <- m$BIC
    n_subjects <- m$ns
    eval_results$SABIC[i] <- -2 * m$logli + length(m$best) * log((n_subjects + 2) / 24)

    pprob <- m$pprob[, 3:(2 + k)]
    entropy_num <- sum(-pprob * log(pprob + 1e-10))
    eval_results$Entropy[i] <- 1 - (entropy_num / (n_subjects * log(k)))

    class_counts <- table(m$pprob$class)
    eval_results$Min_Class_Pct[i] <- min(class_counts) / n_subjects

    max_probs <- apply(pprob, 1, max)
    eval_results$Mean_PostProb[i] <- mean(max_probs)
  }

  print(eval_results)
  write.csv(eval_results, file.path(out,"fit.csv"), row.names = FALSE)

  best_k <- 3L
  if (models$k3$conv != 1) stop("Check convergence before interpreting the three-class refit.")
  best_model <- models[[paste0("k", best_k)]]



  pred_times <- data.frame(time_bin = seq(obs_min, obs_max, length.out = 50))
  pred_splines <- predict(spline_model, pred_times$time_bin)
  pred_times$T1 <- pred_splines[, 1]
  pred_times$T2 <- pred_splines[, 2]
  pred_times$T3 <- pred_splines[, 3]

  preds <- predictY(best_model, pred_times, var.time = "time_bin")

  plot_data <- as.data.frame(preds$pred) %>%
    mutate(Time = pred_times$time_bin) %>%
    pivot_longer(
      cols = starts_with("Ypred_class"),
      names_to = "Original_Class",
      names_prefix = "Ypred_class",
      values_to = "SIC_Score"
    )

  class_mapping <- plot_data %>%
    group_by(Original_Class) %>%
    summarise(mean_score = mean(SIC_Score), .groups = "drop") %>%
    arrange(mean_score) %>%
    mutate(

      Stable_Class = paste("Pattern", row_number())
    )

  plot_data <- plot_data %>%
    left_join(class_mapping, by = "Original_Class")

  write.csv(plot_data, file.path(out,"fitted_curves.csv"),row.names=FALSE)
  raw_pprob <- best_model$pprob %>%
    mutate(Original_Class = as.character(class))

  stable_pprob <- raw_pprob %>%
    left_join(class_mapping, by = "Original_Class") %>%

    mutate(
      Final_Clinical_Class = as.numeric(gsub("Pattern ", "", Stable_Class))
    ) %>%

    select(stay_id, Final_Clinical_Class, Stable_Class, class, everything())

  write.csv(stable_pprob,file.path(out,"refit_labels.csv"),row.names=FALSE)
  capture.output(sessionInfo(),file=file.path(out,"session.txt"))

}
