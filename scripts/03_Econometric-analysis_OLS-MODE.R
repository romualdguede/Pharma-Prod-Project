# =====================================================================
# Pharma-Prod-Project — SCRIPT 03a: ECONOMETRIC ANALYSIS (OLS & DESCRIPTIVES)
# FIX: Correlation matrix dimension drop + robust exports
# =====================================================================

# 1. GLOBAL CONFIGURATION & PATH MANAGEMENT ---------------------------
project_root <- "C:/Documents/Pharma-Prod-Project"

paths <- list(
  data_processed = file.path(project_root, "data", "processed"),
  outputs = file.path(project_root, "outputs"),
  scripts = file.path(project_root, "scripts"),
  lib = file.path(project_root, "scripts", "R_library")
)

for (d in unlist(paths)) {
  if (!dir.exists(d)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

if (!paths$lib %in% .libPaths()) {
  .libPaths(c(paths$lib, .libPaths()))
}

options(repos = c(CRAN = "https://cloud.r-project.org/"))
message("📁 Project root: ", project_root)

# 2. ROBUST PACKAGE LOADING -------------------------------------------
required_pkgs <- c("tidyverse", "stargazer", "psych", "car", "lmtest", "sandwich")

load_pkg <- function(pkg) {
  if (require(pkg, character.only = TRUE, lib.loc = paths$lib, quietly = TRUE)) return(TRUE)
  if (require(pkg, character.only = TRUE, quietly = TRUE)) return(TRUE)
  tryCatch({
    install.packages(pkg, lib = paths$lib, dependencies = TRUE)
    library(pkg, character.only = TRUE, lib.loc = paths$lib)
    TRUE
  }, error = function(e) { FALSE })
}

loaded <- sapply(required_pkgs, load_pkg)
message("✅ Packages loaded: ", paste(required_pkgs[loaded], collapse = ", "))

set.seed(42)

# 3. SAFE DATA LOADING ------------------------------------------------
input_file <- file.path(paths$data_processed, "panel_data_final.csv")
if (!file.exists(input_file)) stop("❌ Input file not found. Run Script 02 first: ", input_file)

message("📥 Loading data...")
df_raw <- read_csv(input_file, show_col_types = FALSE)

# 4. VARIABLE TRANSFORMATION ------------------------------------------
message("🔄 Preparing variables...")

safe_scale <- function(x, name) {
  if (all(is.na(x))) return(x)
  if (sd(x, na.rm = TRUE) == 0) return(scale(x, center = TRUE, scale = FALSE))
  return(scale(x))
}

df_model <- df_raw %>%
  mutate(
    y_ev = as.numeric(safe_scale(v_ev, "v_ev")),
    x_health = as.numeric(v_health),
    x_gdp_cap = as.numeric(safe_scale(v_gdp / population, "gdp_per_capita")),
    x_innovation = as.numeric(safe_scale(v_innov, "v_innov")),
    x_prevention = as.numeric(safe_scale(v_prev, "v_prev"))
  ) %>%
  drop_na(y_ev, x_health, x_gdp_cap, x_innovation, x_prevention)

message("✅ Clean dataset: ", nrow(df_model), " observations.")

# 5. DESCRIPTIVE STATISTICS & CORRELATION (FIXED DIMENSION BUG) -------
vars_desc <- c("y_ev", "x_health", "x_gdp_cap", "x_innovation", "x_prevention")

# A. Descriptives
desc_stats <- psych::describe(df_model %>% select(all_of(vars_desc)))
desc_export <- as.data.frame(desc_stats) %>%
  tibble::rownames_to_column("variable") %>%
  select(variable, n, mean, sd, min, max, median, skew, kurtosis)

write_csv(desc_export, file.path(paths$outputs, "Table_Descriptive_Stats.csv"))

# B. Correlation Matrix (SAFE MATRIX HANDLING)
message("📊 Computing correlation matrix...")
cor_test <- psych::corr.test(df_model %>% select(all_of(vars_desc)), use = "complete")

# Force matrix structure to prevent dimension dropping
cor_matrix <- as.matrix(cor_test$r)
cor_pvals  <- as.matrix(cor_test$p)

# Build significance stars matrix (preserves dimensions)
cor_stars <- matrix(
  ifelse(cor_pvals < 0.001, "***",
         ifelse(cor_pvals < 0.01, "**",
                ifelse(cor_pvals < 0.05, "*", ""))),
  nrow = nrow(cor_pvals),
  dimnames = dimnames(cor_pvals)
)

# Combine values + stars while keeping matrix structure
cor_labeled <- matrix(
  paste0(round(cor_matrix, 3), cor_stars),
  nrow = nrow(cor_matrix),
  dimnames = dimnames(cor_matrix)
)

# Export safely
write_csv(as.data.frame(cor_labeled), file.path(paths$outputs, "Table_Correlation_Matrix.csv"))
message("✅ Descriptive & correlation tables saved.")

# 6. OLS REGRESSION ---------------------------------------------------
message("📈 Fitting OLS model...")
fit_ols <- tryCatch(
  lm(y_ev ~ x_innovation + x_health + x_gdp_cap, data = df_model),
  error = function(e) stop("❌ OLS failed: ", e$message)
)

model_summary <- summary(fit_ols)
message("✅ OLS fitted. R² = ", round(model_summary$r.squared, 3))

# 7. DIAGNOSTICS ------------------------------------------------------
diagnostics <- list()

if ("car" %in% required_pkgs && loaded["car"]) {
  vif_vals <- tryCatch(car::vif(fit_ols), error = function(e) NULL)
  if (!is.null(vif_vals)) diagnostics$VIF <- as.list(vif_vals)
}

if ("lmtest" %in% required_pkgs && loaded["lmtest"]) {
  bp <- tryCatch(lmtest::bptest(fit_ols), error = function(e) NULL)
  if (!is.null(bp)) diagnostics$bp <- list(stat = bp$statistic, p = bp$p.value)
}

if ("sandwich" %in% required_pkgs && loaded["sandwich"] && "lmtest" %in% required_pkgs) {
  dw <- tryCatch(lmtest::dwtest(fit_ols), error = function(e) NULL)
  if (!is.null(dw)) diagnostics$dw <- list(stat = dw$statistic, p = dw$p.value)
}

if (length(diagnostics) > 0) {
  diag_df <- as.data.frame(t(simplify2array(diagnostics)))
  write_csv(diag_df, file.path(paths$outputs, "OLS_Diagnostics.csv"))
}

# 8. EXPORT RESULTS ---------------------------------------------------
if ("stargazer" %in% required_pkgs && loaded["stargazer"]) {
  tryCatch({
    stargazer::stargazer(
      fit_ols, type = "html",
      out = file.path(paths$outputs, "OLS_Results.html"),
      title = "OLS: Life Expectancy Determinants",
      dep.var.labels = "Life Expectancy (std.)",
      covariate.labels = c("Innovation (std.)", "Health Exp. (% GDP)", "GDP/cap (std.)"),
      omit.stat = c("rsq", "adj.rsq", "f"),
      notes = "*** p<0.01, ** p<0.05, * p<0.1", digits = 3
    )
  }, error = function(e) warning("⚠️ Stargazer export skipped: ", e$message))
}

# CSV coefficients fallback
coef_df <- as.data.frame(coef(summary(fit_ols))) %>%
  tibble::rownames_to_column("term") %>%
  rename(estimate = Estimate, std_error = `Std. Error`, t_value = `t value`, p_value = `Pr(>|t|)`) %>%
  mutate(significance = ifelse(p_value < 0.001, "***", ifelse(p_value < 0.01, "**", ifelse(p_value < 0.05, "*", ""))))
write_csv(coef_df, file.path(paths$outputs, "OLS_Coefficients.csv"))

# Save model object
saveRDS(list(model = fit_ols, n = nrow(df_model), ts = Sys.time()),
        file.path(paths$data_processed, "model_ols.rds"))

# 9. LOGGING ----------------------------------------------------------
log_entry <- data.frame(
  timestamp = Sys.time(), script = "script03a",
  n_obs = nrow(df_model), r2 = model_summary$r.squared,
  adj_r2 = model_summary$adj.r.squared,
  r_version = R.version.string, stringsAsFactors = FALSE
)
log_file <- file.path(paths$outputs, "script03a_log.csv")
if (file.exists(log_file)) log_entry <- bind_rows(read_csv(log_file, show_col_types = FALSE), log_entry)
write_csv(log_entry, log_file)

cat("\n🎉 SCRIPT 03a COMPLETED SUCCESSFULLY.\n")