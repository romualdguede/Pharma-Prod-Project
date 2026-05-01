# =====================================================================
# Pharma-Prod-Project — SCRIPT 03b: ROBUST ANALYSIS (OLS vs 2SLS vs PANEL vs 3SLS)
# Includes: Fixed/Random Effects, Hausman Test, 3SLS, Marginal Effects Plots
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
required_pkgs <- c("tidyverse", "plm", "AER", "systemfit", "stargazer", "ggplot2", "lmtest", "sandwich")

load_pkg <- function(pkg) {
  if (require(pkg, character.only = TRUE, lib.loc = paths$lib, quietly = TRUE)) return(TRUE)
  if (require(pkg, character.only = TRUE, quietly = TRUE)) return(TRUE)
  tryCatch({
    install.packages(pkg, lib = paths$lib, dependencies = TRUE)
    library(pkg, character.only = TRUE, lib.loc = paths$lib)
    TRUE
  }, error = function(e) { warning("⚠️ Failed to load '", pkg, "'"); FALSE })
}

loaded <- sapply(required_pkgs, load_pkg)
if (!all(loaded)) message("⚠️ Some packages missing. Core functionality may be limited.")
message("✅ Core packages loaded.")

# 3. LOAD & PREPARE PANEL DATA ----------------------------------------
message("📥 Loading and transforming data...")
input_file <- file.path(paths$data_processed, "panel_data_final.csv")
if (!file.exists(input_file)) stop("❌ Input not found. Run Script 02 first: ", input_file)

df_model <- read_csv(input_file, show_col_types = FALSE) %>%
  mutate(
    iso3c = as.character(iso3c),
    year  = as.integer(year),
    y_ev = as.numeric(scale(v_ev)),
    x_health = as.numeric(v_health),
    x_gdp_cap = as.numeric(scale(v_gdp / population)),
    x_innovation = as.numeric(scale(v_innov)),
    x_prevention = as.numeric(scale(v_prev))
  ) %>%
  drop_na(y_ev, x_health, x_gdp_cap, x_innovation, x_prevention, iso3c, year)

message("✅ Panel dataset: ", nrow(df_model), " obs | ", n_distinct(df_model$iso3c), " countries | ", 
        n_distinct(df_model$year), " years.")

# 4. OLS & 2SLS (IV) REFERENCE MODELS --------------------------------
message("📈 Fitting OLS & 2SLS...")
fit_ols <- lm(y_ev ~ x_innovation + x_health + x_gdp_cap, data = df_model)

fit_2sls <- tryCatch(
  ivreg(y_ev ~ x_innovation + x_health + x_gdp_cap | 
          x_prevention + x_health + x_gdp_cap, data = df_model),
  error = function(e) stop("❌ 2SLS failed: ", e$message)
)

# Wu-Hausman Endogeneity Test
wu_p <- tryCatch({
  d <- summary(fit_2sls, diagnostics = TRUE)$diagnostics
  d["Wu-Hausman", "p-value"]
}, error = function(e) NA_real_)

# 5. PANEL DATA MODELS (FE vs RE) -------------------------------------
message("📊 Estimating Panel Models (FE/RE)...")
panel_data <- plm::pdata.frame(df_model, index = c("iso3c", "year"))

fit_fe <- tryCatch(
  plm(y_ev ~ x_innovation + x_health + x_gdp_cap, data = panel_data, model = "within"),
  error = function(e) NULL
)

fit_re <- tryCatch(
  plm(y_ev ~ x_innovation + x_health + x_gdp_cap, data = panel_data, model = "random"),
  error = function(e) NULL
)

# Hausman Test (FE vs RE)
hausman_p <- NA_real_
preferred_panel <- "FE"  # Default
if (!is.null(fit_fe) && !is.null(fit_re)) {
  hausman_res <- tryCatch(phtest(fit_fe, fit_re), error = function(e) NULL)
  if (!is.null(hausman_res)) {
    hausman_p <- hausman_res$p.value
    preferred_panel <- if (hausman_p < 0.05) "FE" else "RE"
    message("🔍 Hausman p-value: ", sprintf("%.4f", hausman_p), " → Preferred: ", preferred_panel)
  }
}

# 6. 3SLS ESTIMATION (Simultaneous Equations) -------------------------
message("🔄 Estimating 3SLS System...")
fit_3sls <- tryCatch({
  # Define a 2-equation system for valid 3SLS
  eq1 <- y_ev ~ x_innovation + x_health + x_gdp_cap
  eq2 <- x_health ~ x_innovation + x_prevention + x_gdp_cap
  inst <- ~ x_prevention + x_gdp_cap + x_innovation  # System instruments
  
  systemfit::systemfit(
    list(Eq1 = eq1, Eq2 = eq2),
    method = "3SLS",
    inst = inst,
    data = df_model
  )
}, error = function(e) {
  warning("⚠️ 3SLS estimation failed: ", e$message)
  NULL
})

# 7. MARGINAL EFFECTS & VISUALIZATION (FIXED) -------------------------
message("📉 Computing Marginal Effects & Plots...")

# FIX: Create a new standalone prediction grid (50 rows) instead of mutate()
pred_grid <- tibble::tibble(
  x_innovation = seq(min(df_model$x_innovation, na.rm = TRUE),
                     max(df_model$x_innovation, na.rm = TRUE),
                     length.out = 50),
  x_prevention = median(df_model$x_prevention, na.rm = TRUE),
  x_health     = median(df_model$x_health, na.rm = TRUE),
  x_gdp_cap    = median(df_model$x_gdp_cap, na.rm = TRUE)
)

# Predictions
pred_ols <- predict(fit_ols, newdata = pred_grid, se.fit = TRUE)
pred_2sls <- predict(fit_2sls, newdata = pred_grid) # IV predict typically returns fitted values only

# Combine for plotting
plot_data <- tibble::tibble(
  x_innov = pred_grid$x_innovation,
  ols_fit = pred_ols$fit,
  ols_se  = pred_ols$se.fit,
  tsls_fit = as.numeric(pred_2sls)
) %>%
  mutate(
    ols_lwr = ols_fit - 1.96 * ols_se,
    ols_upr = ols_fit + 1.96 * ols_se
  )

# Marginal effects plot
me_plot <- ggplot(plot_data, aes(x = x_innov)) +
  geom_ribbon(aes(ymin = ols_lwr, ymax = ols_upr), fill = "steelblue", alpha = 0.25) +
  geom_line(aes(y = ols_fit, color = "OLS"), linewidth = 1.2) +
  geom_line(aes(y = tsls_fit, color = "2SLS"), linewidth = 1.2, linetype = "dashed") +
  labs(title = "Marginal Effect: Innovation on Life Expectancy",
       subtitle = "Other variables held at median. OLS 95% CI shaded.",
       x = "Innovation (Standardized)", y = "Predicted Life Expectancy (Std.)",
       color = "Model") +
  scale_color_manual(values = c("OLS" = "steelblue", "2SLS" = "darkorange")) +
  theme_minimal(base_size = 12) +
  theme(plot.title = element_text(face = "bold", size = 13),
        legend.position = "bottom")

ggsave(file.path(paths$outputs, "Fig_Marginal_Effects_Innovation.png"),
       me_plot, width = 7, height = 4.5, dpi = 300)
message("✅ Marginal effects plot saved.")

# 8. COMPARISON TABLE (Stargazer HTML) --------------------------------
message("📤 Generating comprehensive comparison table...")
stargazer_out <- tryCatch({
  models <- list(fit_ols, fit_2sls)
  model_names <- c("OLS", "2SLS (IV)")
  
  if (!is.null(fit_fe)) { models <- c(models, fit_fe); model_names <- c(model_names, paste0("FE (",preferred_panel,")")) }
  if (!is.null(fit_3sls$eq[[1]])) { models <- c(models, fit_3sls$eq[[1]]); model_names <- c(model_names, "3SLS Eq1") }
  
  stargazer::stargazer(
    models,
    type = "html",
    out = file.path(paths$outputs, "OLS_vs_Panel_vs_3SLS.html"),
    model.names = model_names,
    title = "Robustness Check: OLS, 2SLS, Panel & 3SLS",
    dep.var.labels = "Life Expectancy (std.)",
    covariate.labels = c("Innovation (std.)", "Health Exp. (% GDP)", "GDP/cap (std.)"),
    omit.stat = c("rsq", "adj.rsq", "f"),
    add.lines = list(
      c("Wu-Hausman (p)", sprintf("%.3f", wu_p)),
      c("Hausman Test (p)", sprintf("%.3f", hausman_p)),
      c("Preferred Panel Model", preferred_panel)
    ),
    notes = "*** p<0.01, ** p<0.05, * p<0.1",
    digits = 3
  )
  message("✅ Comparison table saved: OLS_vs_Panel_vs_3SLS.html")
}, error = function(e) warning("⚠️ Stargazer export failed: ", e$message))

# 9. EXPORT & LOGGING -------------------------------------------------
out_csv <- file.path(paths$data_processed, "econometric_results.csv")
write_csv(df_model, out_csv)

log_entry <- data.frame(
  timestamp = Sys.time(),
  script = "script03b_panel_3sls",
  n_obs = nrow(df_model),
  n_countries = n_distinct(df_model$iso3c),
  wu_hausman_p = wu_p,
  hausman_p = hausman_p,
  preferred_model = preferred_panel,
  r_version = R.version.string,
  stringsAsFactors = FALSE
)
log_file <- file.path(paths$outputs, "script03b_log.csv")
if (file.exists(log_file)) log_entry <- bind_rows(read_csv(log_file, show_col_types = FALSE), log_entry)
write_csv(log_entry, log_file)

cat("\n🎉 SCRIPT 03b COMPLETED SUCCESSFULLY.\n")
cat("📊 Outputs saved to: ", paths$outputs, "\n")
cat("📈 Next: Script 04 (Policy Simulation / Counterfactuals)\n")