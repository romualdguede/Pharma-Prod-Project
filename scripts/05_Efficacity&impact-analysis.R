# =====================================================================
# Pharma-Prod-Project — SCRIPT 05: ELASTICITY & ECONOMIC IMPACT ANALYSIS
# FIX: Vectorized mutate() conditions + robust dependency handling
# =====================================================================

# 1. GLOBAL CONFIGURATION & PATH MANAGEMENT ---------------------------
project_root <- "C:/Documents/Pharma-Prod-Project"

paths <- list(
  data_processed = file.path(project_root, "data", "processed"),
  outputs = file.path(project_root, "outputs"),
  scripts = file.path(project_root, "scripts"),
  lib = file.path(project_root, "scripts", "R_library"),
  figures = file.path(project_root, "outputs", "figures")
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
required_pkgs <- c("tidyverse", "scales", "gridExtra", "AER", "viridis", "mgcv")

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

# 3. SAFE DATA LOADING ------------------------------------------------
message("📥 Loading econometric results...")
input_file <- file.path(paths$data_processed, "econometric_results.csv")

if (!file.exists(input_file)) stop("❌ Input not found. Run Script 04 first: ", input_file)

df_econ <- tryCatch(
  read_csv(input_file, show_col_types = FALSE),
  error = function(e) stop("❌ Failed to read input: ", e$message)
)

# Validate Cluster column
if (!"Cluster" %in% names(df_econ)) {
  message("⚠️ 'Cluster' column missing. Assigning default 'Global' group.")
  df_econ$Cluster <- as.factor("Global")
} else {
  df_econ$Cluster <- as.factor(df_econ$Cluster)
}

required_vars <- c("y_ev", "x_innovation", "x_health", "x_gdp_cap", "x_prevention", "v_gdp", "population")
missing_vars <- setdiff(required_vars, names(df_econ))
if (length(missing_vars) > 0) stop("❌ Missing required variables: ", paste(missing_vars, collapse = ", "))

df_econ <- df_econ %>% drop_na(all_of(c(required_vars, "Cluster")))
message("✅ Loaded ", nrow(df_econ), " clean observations for impact analysis.")

# 4. 2SLS COEFFICIENT EXTRACTION (ROBUST) -----------------------------
message("📊 Estimating 2SLS for elasticity calculation...")

fit_2sls_ref <- tryCatch(
  ivreg(y_ev ~ x_innovation + x_health + x_gdp_cap | 
          x_prevention + x_health + x_gdp_cap, 
        data = df_econ),
  error = function(e) stop("❌ 2SLS estimation failed: ", e$message)
)

coeff_innov_health <- tryCatch({
  coefs <- coef(fit_2sls_ref)
  if ("x_innovation" %in% names(coefs)) coefs["x_innovation"] else NA_real_
}, error = function(e) NA_real_)

if (!is.na(coeff_innov_health)) {
  message("📈 2SLS coefficient for innovation: ", sprintf("%.4f", coeff_innov_health))
} else {
  warning("⚠️ Innovation coefficient is NA. Impact calculations will yield NA.")
}

# 5. ELASTICITY & ECONOMIC IMPACT MODELING (FIXED MUTATE) -------------
message("💰 Modeling economic impact scenarios...")

# FIXED: Replaced base R `if()` with vectorized `if_else()` to avoid length > 1 error
df_impact <- df_econ %>%
  mutate(
    potential_gdp_gain_pct = 0.02,
    potential_gdp_gain_usd = v_gdp * potential_gdp_gain_pct,
    
    # Policy scenario: 0.1 SD increase in innovation
    delta_innovation_sd = 0.1,
    
    # Vectorized: if coeff is NA, multiplication naturally propagates NA
    delta_life_exp_std = coeff_innov_health * delta_innovation_sd,
    
    # FIXED: Use if_else() for column-wise conditional logic
    monetary_value_life_gain = if_else(
      !is.na(delta_life_exp_std), 
      (delta_life_exp_std / 0.1) * 10000,  # $10k valuation per 0.1 SD
      NA_real_
    ),
    
    net_benefit_estimate = monetary_value_life_gain - (v_gdp * 0.001)
  )

# 6. EFFICIENCY FRONTIER VISUALIZATION (ROBUST) -----------------------
message("📈 Generating efficiency frontier plot...")

plot_data <- df_impact %>% filter(!is.na(x_health), !is.na(y_ev), !is.na(v_gdp))

if (nrow(plot_data) < 10) {
  warning("⚠️ Insufficient data for meaningful efficiency frontier plot.")
} else {
  p_efficiency <- tryCatch({
    ggplot(plot_data, aes(x = x_health, y = y_ev)) +
      geom_point(aes(size = v_gdp, color = Cluster), alpha = 0.65, stroke = 0.3) +
      geom_smooth(method = "gam", formula = y ~ s(x, k = 10), 
                  color = "black", linetype = "dashed", se = TRUE, alpha = 0.15) +
      scale_size_continuous(range = c(1.5, 10), labels = scales::comma_format()) +
      scale_color_viridis_d(option = "plasma", end = 0.9, begin = 0.1) +
      scale_x_continuous(labels = scales::percent_format(accuracy = 1)) +
      labs(
        title = "Efficiency Frontier: Health Spending vs. Life Expectancy",
        subtitle = if (!is.na(coeff_innov_health)) 
          sprintf("Innovation Elasticity (β): %.3f | 0.1 SD ↑ → %.3f SD life exp ↑", 
                  coeff_innov_health, coeff_innov_health * 0.1)
        else "Innovation coefficient unavailable",
        caption = "Dashed: GAM smooth (95% CI). Bubble = GDP. Color = Cluster.",
        x = "Health Expenditure (% of GDP)", y = "Life Expectancy (Standardized)",
        size = "Total GDP (USD)", color = "Country Cluster"
      ) +
      theme_minimal(base_size = 11) +
      theme(plot.title = element_text(face = "bold", size = 13),
            plot.subtitle = element_text(size = 10, color = "gray30"),
            legend.position = "bottom", panel.grid.minor = element_blank())
  }, error = function(e) { warning("⚠️ Efficiency plot failed: ", e$message); NULL })
  
  if (!is.null(p_efficiency)) {
    ggsave(file.path(paths$figures, "05_Efficiency_Frontier.png"), 
           p_efficiency, width = 10, height = 7, dpi = 300, bg = "white")
    message("✅ Efficiency frontier saved.")
  }
}

# 7. ADDITIONAL IMPACT VISUALIZATIONS ---------------------------------
message("📊 Generating supplementary impact plots...")

# A. Cluster Impact (Using base geom_text to avoid ggrepel dependency)
if (n_distinct(df_impact$Cluster) > 1) {
  p_cluster_impact <- df_impact %>%
    group_by(Cluster) %>%
    summarise(
      mean_innov = mean(x_innovation, na.rm = TRUE),
      mean_ev = mean(y_ev, na.rm = TRUE),
      mean_gdp = mean(v_gdp, na.rm = TRUE),
      n = n(), .groups = "drop"
    ) %>%
    ggplot(aes(x = mean_innov, y = mean_ev, size = mean_gdp)) +
    geom_point(color = "steelblue", alpha = 0.7) +
    geom_text(aes(label = Cluster), vjust = -1, size = 3.5, check_overlap = TRUE) +
    scale_size_continuous(labels = scales::comma_format()) +
    labs(title = "Innovation Impact by Country Cluster",
         x = "Avg Innovation (Std.)", y = "Avg Life Expectancy (Std.)",
         size = "Avg GDP") +
    theme_minimal()
  
  ggsave(file.path(paths$figures, "05_Cluster_Impact.png"),
         p_cluster_impact, width = 7, height = 5, dpi = 300)
  message("✅ Cluster impact plot saved.")
}

# B. Monetary Impact Distribution
p_monetary <- ggplot(df_impact %>% filter(!is.na(monetary_value_life_gain)), 
                     aes(x = monetary_value_life_gain / 1e9)) +
  geom_histogram(bins = 30, fill = "steelblue", color = "white", alpha = 0.8) +
  scale_x_continuous(labels = scales::comma_format()) +
  labs(title = "Distribution of Estimated Monetary Impact",
       subtitle = "From 0.1 SD innovation increase (hypothetical scenario)",
       x = "Monetary Value of Life Expectancy Gain (USD Billions)",
       y = "Number of Country-Years") +
  theme_minimal() +
  theme(plot.subtitle = element_text(size = 9, color = "gray40"))

ggsave(file.path(paths$figures, "05_Monetary_Impact_Distribution.png"),
       p_monetary, width = 7, height = 4.5, dpi = 300)
message("✅ Monetary impact distribution saved.")

# 8. EXPORT RESULTS & LOGGING -----------------------------------------
out_impact <- file.path(paths$data_processed, "final_economic_impact.csv")
write_csv(df_impact, out_impact)
message("✅ Impact dataset saved: ", basename(out_impact))

# Elasticity report
elasticity_table <- tibble(
  metric = c("2SLS Coefficient (β)", "Policy Scenario", "Estimated Δ Life Exp (SD)", "Valuation Basis"),
  value = c(
    sprintf("%.4f", coeff_innov_health),
    "0.1 SD increase in innovation index",
    if (!is.na(coeff_innov_health)) sprintf("%.4f", coeff_innov_health * 0.1) else "N/A",
    "$10,000 per 0.1 SD life expectancy gain"
  )
)
write_csv(elasticity_table, file.path(paths$outputs, "Table_Elasticity_Report.csv"))

# Logging
log_entry <- data.frame(
  timestamp = Sys.time(), script = "script05_elasticity_impact",
  n_obs = nrow(df_econ), n_clusters = n_distinct(df_impact$Cluster),
  coeff_innovation = coeff_innov_health, r_version = R.version.string,
  stringsAsFactors = FALSE
)
log_file <- file.path(paths$outputs, "script05_log.csv")
if (file.exists(log_file)) log_entry <- bind_rows(read_csv(log_file, show_col_types = FALSE), log_entry)
write_csv(log_entry, log_file)
message("✅ Run log updated.")

cat("\n🎉 SCRIPT 05 COMPLETED SUCCESSFULLY.\n")
cat("📊 All outputs saved to: ", paths$outputs, "\n")
cat("📈 Pipeline complete. Ready for reporting or dashboard integration.\n")