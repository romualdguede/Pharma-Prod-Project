# =====================================================================
# Pharma-Prod-Project — SCRIPT 04: GRAPHICAL ANALYSIS & EVIDENCE LINKING
# FIX: corrplot palette name ("BuRd" -> "RdBu") + device safety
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
message("📁 Figures saved to: ", paths$figures)

# 2. ROBUST PACKAGE LOADING -------------------------------------------
required_pkgs <- c("tidyverse", "corrplot", "factoextra", "viridis", "ggrepel", "patchwork")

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
if (!all(loaded)) message("⚠️ Some optional packages missing. Core plots will still render.")
message("✅ Core packages loaded.")

# 3. SAFE DATA LOADING ------------------------------------------------
message("📥 Loading econometric results...")
input_file <- file.path(paths$data_processed, "econometric_results.csv")

if (!file.exists(input_file)) stop("❌ Input not found. Run Script 03b first: ", input_file)

df_viz <- tryCatch(
  read_csv(input_file, show_col_types = FALSE),
  error = function(e) stop("❌ Failed to read input: ", e$message)
)

required_cols <- c("y_ev", "x_health", "x_gdp_cap", "x_innovation", "x_prevention", "iso3c", "year")
missing_cols <- setdiff(required_cols, names(df_viz))
if (length(missing_cols) > 0) stop("❌ Missing required columns: ", paste(missing_cols, collapse = ", "))

df_viz <- df_viz %>% drop_na(all_of(required_cols))
message("✅ Loaded ", nrow(df_viz), " clean observations for visualization.")

# 4. CORRELATION HEATMAP (FIXED PALETTE) ------------------------------
message("🎨 Generating correlation heatmap...")
png_file <- file.path(paths$figures, "Plot_Correlation_Heatmap.png")

viz_vars <- c("y_ev", "x_health", "x_gdp_cap", "x_innovation", "x_prevention")
cor_mat <- tryCatch(as.matrix(cor(df_viz %>% select(all_of(viz_vars)), use = "complete.obs", method = "pearson")), error = function(e) NULL)

# Safely clear any lingering devices
graphics.off()

plot_generated <- FALSE
tryCatch({
  if (!is.null(cor_mat) && nrow(cor_mat) >= 2) {
    message("📊 Opening PNG device for heatmap...")
    png(png_file, width = 900, height = 800, res = 120)
    par(mar = c(5, 4, 4, 2) + 0.1)
    
    if ("corrplot" %in% required_pkgs && loaded["corrplot"]) {
      corrplot::corrplot(
        cor_mat, method = "color", type = "upper", addCoef.col = "black",
        tl.col = "black", tl.srt = 45, tl.cex = 0.9, number.cex = 0.8,
        col = corrplot::COL2("RdBu"),  # ✅ FIX: Changed "BuRd" to "RdBu"
        title = "Variable Correlations (Pearson)",
        mar = c(0, 0, 1, 0)
      )
    } else {
      # Fallback base R plot
      image(1:ncol(cor_mat), 1:nrow(cor_mat), cor_mat, axes = FALSE, xlab = "", ylab = "")
      axis(1, 1:ncol(cor_mat), colnames(cor_mat), las = 2, cex.axis = 0.8)
      axis(2, 1:nrow(cor_mat), rownames(cor_mat), las = 2, cex.axis = 0.8)
      box()
    }
    plot_generated <- TRUE
  } else {
    message("⚠️ Skipping heatmap: insufficient correlation data.")
  }
}, finally = {
  if (dev.cur() > 1) dev.off()
})

# Validate PNG output
if (file.exists(png_file)) {
  file_size <- file.info(png_file)$size
  if (file_size < 100) {
    warning("⚠️ Heatmap file is too small (<100 bytes). Deleting corrupted file.")
    file.remove(png_file)
  } else {
    message("✅ Correlation heatmap saved: ", basename(png_file), " (", round(file_size/1024, 1), " KB)")
  }
} else if (plot_generated) {
  warning("⚠️ Heatmap plot failed to save to disk.")
}

# 5. CLUSTERING (K-MEANS) WITH SCALING --------------------------------
message("🔍 Performing K-Means clustering...")
cluster_vars <- c("x_innovation", "y_ev", "x_health")
df_cluster <- df_viz %>% select(all_of(cluster_vars)) %>% na.omit()
df_scaled <- scale(df_cluster)

k_opt <- 3
km_res <- tryCatch(kmeans(df_scaled, centers = k_opt, nstart = 25, iter.max = 100), error = function(e) NULL)

if (!is.null(km_res)) {
  df_viz <- df_viz %>%
    mutate(Cluster = as.factor(km_res$cluster[match(paste(x_innovation, y_ev, x_health), 
                                                    paste(df_cluster$x_innovation, df_cluster$y_ev, df_cluster$x_health))]))
  message("✅ K-Means complete: ", k_opt, " clusters identified.")
} else {
  df_viz$Cluster <- as.factor(1)
  warning("⚠️ K-Means failed; using single cluster fallback.")
}

# 6. ELASTICITY PLOT --------------------------------------------------
message("📈 Generating innovation elasticity plot...")
p_elasticity <- tryCatch({
  ggplot(df_viz, aes(x = x_innovation, y = y_ev, color = Cluster)) +
    geom_point(alpha = 0.5, size = 1.2) +
    geom_smooth(method = "loess", se = TRUE, span = 0.75, linewidth = 0.8) +
    scale_color_viridis_d(option = "plasma", end = 0.85) +
    labs(title = "Innovation Elasticity on Life Expectancy",
         subtitle = "Loess smooth (span=0.75) with 95% CI. Clusters: K-Means (k=3).",
         x = "Innovation Index (Standardized)", y = "Life Expectancy (Standardized)", color = "Cluster") +
    theme_minimal(base_size = 11) +
    theme(plot.title = element_text(face = "bold", size = 13), legend.position = "bottom", panel.grid.minor = element_blank())
}, error = function(e) { warning("⚠️ Elasticity plot failed: ", e$message); NULL })

if (!is.null(p_elasticity)) {
  ggsave(file.path(paths$figures, "Plot_Innovation_Elasticity.png"), p_elasticity, width = 7, height = 5, dpi = 300, bg = "white")
  message("✅ Elasticity plot saved.")
}

# 7. SUPPLEMENTARY DIAGNOSTIC PLOTS -----------------------------------
message("📊 Generating supplementary diagnostics...")

# A. Residuals vs Fitted (from OLS in Script 03b)
if (file.exists(file.path(paths$data_processed, "model_ols.rds"))) {
  tryCatch({
    model_obj <- readRDS(file.path(paths$data_processed, "model_ols.rds"))
    if ("model" %in% names(model_obj)) {
      resid_df <- data.frame(fitted = fitted(model_obj$model), resid = residuals(model_obj$model)) %>% drop_na()
      p_resid <- ggplot(resid_df, aes(x = fitted, y = resid)) +
        geom_point(alpha = 0.4, size = 0.8, color = "steelblue") +
        geom_hline(yintercept = 0, linetype = "dashed", color = "red") +
        geom_smooth(method = "loess", se = FALSE, color = "darkred", linewidth = 0.6) +
        labs(title = "Residuals vs Fitted (OLS)", x = "Fitted Values", y = "Residuals") + theme_minimal()
      ggsave(file.path(paths$figures, "Plot_Residuals_Diagnostic.png"), p_resid, width = 6, height = 4.5, dpi = 300)
      message("✅ Residual diagnostic plot saved.")
    }
  }, error = function(e) warning("⚠️ Residual plot skipped: ", e$message))
}

# B. Country-Level Effects (Top 10 by Innovation)
p_countries <- df_viz %>%
  group_by(iso3c) %>% summarise(avg_innov = mean(x_innovation), avg_ev = mean(y_ev), n_obs = n(), .groups = "drop") %>%
  filter(n_obs >= 3) %>% slice_max(avg_innov, n = 10) %>%
  ggplot(aes(x = reorder(iso3c, avg_innov), y = avg_ev)) +
  geom_col(fill = "steelblue", alpha = 0.8) + geom_text(aes(label = round(avg_ev, 2)), vjust = -0.4, size = 3) +
  coord_flip() + labs(title = "Top 10 Countries by Innovation Index", x = "Country (ISO3)", y = "Avg Life Expectancy (Std.)") +
  theme_minimal() + theme(axis.text.y = element_text(size = 9))

ggsave(file.path(paths$figures, "Plot_Top_Countries_Innovation.png"), p_countries, width = 7, height = 5, dpi = 300)
message("✅ Country-level plot saved.")

# C. Time Trend Panel (if year available)
if ("year" %in% names(df_viz)) {
  p_trend <- df_viz %>% group_by(year) %>% summarise(mean_ev = mean(y_ev, na.rm = TRUE), mean_innov = mean(x_innovation, na.rm = TRUE), .groups = "drop") %>%
    pivot_longer(cols = c(mean_ev, mean_innov), names_to = "variable", values_to = "value") %>%
    ggplot(aes(x = year, y = value, color = variable)) +
    geom_line(linewidth = 1) + geom_point(size = 1.5) +
    scale_color_manual(values = c("mean_ev" = "darkgreen", "mean_innov" = "purple")) +
    labs(title = "Temporal Trends: Life Expectancy & Innovation", x = "Year", y = "Standardized Mean", color = "Variable") +
    theme_minimal() + theme(legend.position = "bottom")
  ggsave(file.path(paths$figures, "Plot_Temporal_Trends.png"), p_trend, width = 7, height = 4.5, dpi = 300)
  message("✅ Temporal trends plot saved.")
}

# 8. EXPORT SUMMARY STATISTICS FOR REPORTING --------------------------
summary_stats <- df_viz %>%
  select(all_of(viz_vars), Cluster) %>%
  group_by(Cluster) %>%
  summarise(n = n(), across(all_of(viz_vars), list(mean = ~mean(.x, na.rm=TRUE), sd = ~sd(.x, na.rm=TRUE)), .names = "{.col}_{.fn}"), .groups = "drop")
write_csv(summary_stats, file.path(paths$outputs, "Table_Cluster_Summary.csv"))
message("✅ Cluster summary table saved.")

# 9. LOGGING & REPRODUCIBILITY ----------------------------------------
log_entry <- data.frame(
  timestamp = Sys.time(), script = "script04_graphical_analysis",
  n_obs = nrow(df_viz), n_clusters = length(unique(df_viz$Cluster)), k_optimal = k_opt,
  plots_generated = c("correlation", "elasticity", "residuals", "countries", "trends")[
    c(file.exists(png_file), !is.null(p_elasticity), 
      file.exists(file.path(paths$figures, "Plot_Residuals_Diagnostic.png")), TRUE, "year" %in% names(df_viz))
  ] %>% paste(collapse = ","),
  r_version = R.version.string, stringsAsFactors = FALSE
)
log_file <- file.path(paths$outputs, "script04_log.csv")
if (file.exists(log_file)) log_entry <- bind_rows(read_csv(log_file, show_col_types = FALSE), log_entry)
write_csv(log_entry, log_file)
message("✅ Run log updated: outputs/script04_log.csv")

cat("\n🎉 SCRIPT 04 COMPLETED SUCCESSFULLY.\n")
cat("📊 All figures saved to: ", paths$figures, "\n")
cat("✨ Project analysis pipeline complete. Ready for reporting or Shiny dashboard.\n")