# ============================================================
# Climate Model Evaluation and Ranking — France Average (R script)
#
# Compares CHELSA V2.1 CMIP6 GCM outputs with Météo-France station
# observations (2015–2023) and ranks the GCMs.
#
# Outputs (CSV, written to the working directory):
#   1. model_metrics_france_average_<date>.csv
#        Bias, RMSE, correlation and RMSE-based rank for each
#        Variable × Scenario (× Season) and GCM  (Table 2 of the paper)
#   2. model_scores_france_average_<date>.csv
#        Normalised scores per Variable × Scenario and GCM (Figure 2)
#   3. model_overall_ranking_<date>.csv
#        Temperature score, precipitation score, overall score and
#        rank-based points (sensitivity test) per GCM (Table 1)
#
# Variable codes (observational side):
#   TM = mean temperature (°C)
#   TN = minimum temperature (°C)
#   TX = maximum temperature (°C)
#   RR = monthly precipitation total (mm)
#
# Model variable names (CHELSA V2.1, monthly):
#   tas     = mean near-surface air temperature (K)    → TM
#   tasmin  = minimum near-surface air temperature (K) → TN
#   tasmax  = maximum near-surface air temperature (K) → TX
#   pr      = monthly precipitation total (mm/month)   → RR
#
# Expected input structure:
#   extractions_points/<GCM>/<ssp>/<var>/<var>_<GCM>_<ssp>.csv
#       columns: POSTE, DATE, X_L93, Y_L93, VALEUR  (CHELSA values at stations)
#   variables_separees/donnees_<TM|TN|TX|RR>.csv
#       columns: POSTE, DATE, VALEUR, X_L93, Y_L93, ALTI, ...
#
# Scoring method (see Section 2.2 of the paper):
#   - For each Variable × Scenario, RMSE and |Bias| are min–max normalised
#     across GCMs (0 = best, 1 = worst) and averaged → variable score.
#   - tas, tasmin and tasmax scores are averaged into a temperature score,
#     so that temperature and precipitation receive equal weight.
#   - Overall score = mean(temperature score, precipitation score),
#     averaged over both scenarios. Lower = better.
#   - Sensitivity test: RMSE ranks converted to points (4 = best ... 1 = worst)
#     and summed over the 8 Variable × Scenario combinations.
# ============================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(purrr)
  library(readr)
  library(stringr)
  library(tibble)
  library(lubridate)
})

# ---------- CONFIG ----------
mod_dir <- "extractions_points"
obs_dir <- "variables_separees"

var_map <- tibble(
  variable = c("TM",             "TN",             "TX",             "RR"),
  var_mod  = c("tas",            "tasmin",         "tasmax",         "pr"),
  obs_file = c("donnees_TM.csv", "donnees_TN.csv", "donnees_TX.csv", "donnees_RR.csv"),
  group    = c("Temperature",    "Temperature",    "Temperature",    "Precipitation")
)

# Global filters
date_start   <- as.Date("2015-01-01")
date_end     <- as.Date("2023-12-31")
alt_range    <- c(0, 4000)            # station altitude range (m)
seasons_keep <- c("All")              # add "Winter", "Spring", ... for seasonal metrics

today <- Sys.Date()
out_metrics <- file.path(getwd(), sprintf("model_metrics_france_average_%s.csv", today))
out_scores  <- file.path(getwd(), sprintf("model_scores_france_average_%s.csv", today))
out_overall <- file.path(getwd(), sprintf("model_overall_ranking_%s.csv", today))

# ---------- UTILITY FUNCTIONS ----------
label_season <- function(d) {
  m <- month(d)
  case_when(
    m %in% c(12, 1, 2) ~ "Winter",
    m %in% 3:5         ~ "Spring",
    m %in% 6:8         ~ "Summer",
    m %in% 9:11        ~ "Autumn",
    TRUE               ~ NA_character_
  )
}

minmax <- function(x) {
  rng <- range(x, na.rm = TRUE)
  if (diff(rng) == 0) return(rep(0, length(x)))
  (x - rng[1]) / diff(rng)
}

# Observations: national average per date (after altitude filter)
make_obs_nat <- function(obs_path, alt_rng) {
  obs_full <- read_csv(obs_path, show_col_types = FALSE) %>%
    mutate(DATE = ymd(DATE), OBS = VALEUR)

  valid_stations <- obs_full %>%
    distinct(POSTE, ALTI) %>%
    filter(ALTI >= alt_rng[1], ALTI <= alt_rng[2]) %>%
    pull(POSTE)

  list(
    obs_nat = obs_full %>%
      filter(POSTE %in% valid_stations) %>%
      group_by(DATE) %>%
      summarise(OBS = mean(OBS, na.rm = TRUE), .groups = "drop"),
    valid_stations = valid_stations
  )
}

# Observed vs modelled national-average series for one variable
build_var_df <- function(vm, mod_dir, obs_dir, date_rng, alt_rng) {
  obs_path <- file.path(obs_dir, vm$obs_file)
  if (!file.exists(obs_path)) {
    message("Observation file not found: ", obs_path)
    return(tibble())
  }

  o <- make_obs_nat(obs_path, alt_rng)

  # NOTE: the pattern must end with "_" so that "tas" does not also match
  # "tasmin_..." and "tasmax_..." files.
  files_var <- list.files(
    mod_dir,
    pattern = paste0("^", vm$var_mod, "_.*\\.csv$"),
    full.names = TRUE, recursive = TRUE
  )
  if (length(files_var) == 0) {
    message("No model file found for ", vm$var_mod)
    return(tibble())
  }

  map_dfr(files_var, function(file) {
    scenario <- str_extract(file, "ssp[0-9]+")
    model_id <- basename(file) %>% str_remove(paste0("^", vm$var_mod, "_")) %>%
      str_remove(paste0("_", scenario, "\\.csv$"))

    dfm <- read_csv(file, show_col_types = FALSE) %>%
      mutate(DATE = ymd(DATE), MODEL = VALEUR) %>%
      filter(POSTE %in% o$valid_stations) %>%
      group_by(DATE) %>%
      summarise(MODEL = mean(MODEL, na.rm = TRUE), .groups = "drop")

    if (vm$var_mod %in% c("tas", "tasmin", "tasmax")) {
      dfm <- dfm %>% mutate(MODEL = MODEL - 273.15)   # K -> °C
    }

    inner_join(o$obs_nat, dfm, by = "DATE") %>%
      filter(DATE >= date_rng[1], DATE <= date_rng[2]) %>%
      mutate(ERROR = MODEL - OBS, Variable = vm$variable, Group = vm$group,
             SCENARIO = scenario, MODEL_ID = model_id)
  })
}

# ---------- 1. METRICS ----------
message("Computing national-average errors ...")

df_all <- var_map %>%
  split(.$variable) %>%
  map_dfr(~ build_var_df(.x, mod_dir, obs_dir, c(date_start, date_end), alt_range))

if (nrow(df_all) == 0) stop("No combined data produced. Check paths and files.")

# safety check: one value per date, model and scenario
dup <- df_all %>% count(Variable, SCENARIO, MODEL_ID, DATE) %>% filter(n > 1)
if (nrow(dup) > 0) stop("Duplicated dates found: check the model file selection.")

summarise_metrics <- function(d) {
  d %>% summarise(
    BIAS = mean(ERROR, na.rm = TRUE),
    RMSE = sqrt(mean(ERROR^2, na.rm = TRUE)),
    R    = cor(MODEL, OBS, use = "complete.obs"),
    N    = n(),
    .groups = "drop"
  )
}

stats <- bind_rows(
  df_all %>% mutate(SEASON = label_season(DATE)) %>%
    group_by(Variable, Group, SCENARIO, SEASON, MODEL_ID) %>% summarise_metrics(),
  df_all %>% group_by(Variable, Group, SCENARIO, MODEL_ID) %>%
    summarise_metrics() %>% mutate(SEASON = "All")
) %>%
  filter(SEASON %in% seasons_keep) %>%
  group_by(Variable, SCENARIO, SEASON) %>%
  mutate(Rank_RMSE = rank(RMSE, ties.method = "first")) %>%
  ungroup()

write_csv(
  stats %>%
    transmute(Variable, Scenario = SCENARIO, Season = SEASON, GCM = MODEL_ID,
              BIAS = round(BIAS, 2), RMSE = round(RMSE, 2), R = round(R, 3), N, Rank_RMSE) %>%
    arrange(Variable, Scenario, Season, Rank_RMSE),
  out_metrics
)

# ---------- 2. NORMALISED SCORES (all-season metrics) ----------
scores <- stats %>%
  filter(SEASON == "All") %>%
  group_by(Variable, SCENARIO) %>%
  mutate(
    RMSE_norm    = minmax(RMSE),
    AbsBias_norm = minmax(abs(BIAS)),
    Score        = (RMSE_norm + AbsBias_norm) / 2,
    Points       = 5 - Rank_RMSE                 # 4 = best ... 1 = worst
  ) %>%
  ungroup()

write_csv(
  scores %>%
    transmute(Variable, Group, Scenario = SCENARIO, GCM = MODEL_ID,
              RMSE = round(RMSE, 2), BIAS = round(BIAS, 2),
              RMSE_norm = round(RMSE_norm, 3), AbsBias_norm = round(AbsBias_norm, 3),
              Score = round(Score, 3), Rank_RMSE) %>%
    arrange(Variable, Scenario, Score),
  out_scores
)

# ---------- 3. OVERALL RANKING ----------
overall <- scores %>%
  group_by(MODEL_ID, Group) %>%
  summarise(Score = mean(Score), .groups = "drop") %>%      # temperature = mean of 3 vars x 2 SSPs
  pivot_wider(names_from = Group, values_from = Score) %>%
  rename(Temperature_score = Temperature, Precipitation_score = Precipitation) %>%
  mutate(Overall_score = (Temperature_score + Precipitation_score) / 2) %>%  # equal weight
  left_join(
    scores %>% group_by(MODEL_ID) %>% summarise(Rank_based_points = sum(Points), .groups = "drop"),
    by = "MODEL_ID"
  ) %>%
  arrange(Overall_score) %>%
  mutate(Overall_rank = row_number(),
         across(ends_with("_score"), ~ round(.x, 3))) %>%
  rename(GCM = MODEL_ID)

write_csv(overall, out_overall)

print(overall)
message("Exported:\n  ", out_metrics, "\n  ", out_scores, "\n  ", out_overall)
