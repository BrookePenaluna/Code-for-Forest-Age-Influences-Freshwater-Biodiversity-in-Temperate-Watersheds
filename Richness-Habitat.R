# Load required libraries
library(ggplot2)
library(dplyr)
library(tidyr)
library(readr)
library(cowplot)
library(grid)
library(svglite)

# ----------------------------
# 1. HELPER FUNCTIONS
# ----------------------------

# Standardize site names (e.g., W1 → W01)
standardize_sites <- function(df, site_col = 1) {
  df <- as.data.frame(df)
  df[[site_col]] <- sprintf("W%02d", as.numeric(gsub("[^0-9]", "", df[[site_col]])))
  return(df)
}

# Combine eDNA + traditional PA matrices
combine_pa <- function(edna, trad) {
  edna <- as.data.frame(edna)
  trad <- as.data.frame(trad)
  
  rownames(edna) <- edna[[1]]; edna <- edna[, -1]
  rownames(trad) <- trad[[1]]; trad <- trad[, -1]
  
  colnames(edna) <- gsub("\\.", " ", colnames(edna))
  colnames(trad) <- gsub("\\.", " ", colnames(trad))
  
  edna <- (as.matrix(edna) > 0) * 1
  trad <- (as.matrix(trad) > 0) * 1
  
  all_taxa <- union(colnames(edna), colnames(trad))
  for (taxon in setdiff(all_taxa, colnames(edna))) edna <- cbind(edna, 0)
  for (taxon in setdiff(all_taxa, colnames(trad))) trad <- cbind(trad, 0)
  colnames(edna) <- colnames(trad) <- all_taxa
  
  shared_sites <- intersect(rownames(edna), rownames(trad))
  if (length(shared_sites) == 0) stop("No matching site IDs between datasets")
  
  combined <- (edna[shared_sites, ] | trad[shared_sites, ]) * 1
  return(as.data.frame(combined))
}

# Plotting function without R/p values
# Plotting function WITH fixed y-scale (40–125) and ticks on both axes
make_plot <- function(var) {
  df <- full_data %>%
    filter(!is.na(.data[[var]]), !is.na(Total_species_richness))
  
  x_breaks <- pretty(df[[var]], n = 5)  # reasonable x tick positions per panel
  
  ggplot(df, aes_string(x = var, y = "Total_species_richness")) +
    geom_point(size = 2.8, alpha = 0.7) +
    geom_smooth(method = "lm", se = TRUE, color = "black") +
    
    # ---- SAME Y SCALE FOR ALL PANELS + TICKS ----
  scale_y_continuous(
    limits = c(40, 140),
    breaks = seq(40, 140, by = 20),
    expand = c(0, 0)
  ) +
    # ---- X TICKS (auto breaks per variable) ----
  scale_x_continuous(breaks = x_breaks) +
    
    theme_minimal(base_size = 13) +
    theme(
      axis.title.x      = element_text(face = "bold"),
      axis.title.y      = element_text(face = "bold"),
      panel.grid        = element_blank(),
      panel.grid.minor  = element_blank(),
      panel.border      = element_blank(),
      axis.line         = element_line(color = "black", linewidth = 0.8),
      axis.ticks        = element_line(color = "black", linewidth = 0.5),
      axis.ticks.length = unit(0.2, "cm")
    ) +
    labs(x = gsub("_", " ", var), y = NULL)
}

# ----------------------------
# 2. LOAD & PREPARE DATA
# ----------------------------

# Read all species count files
e_inver <- read_csv("e_inverteb_counts_sorted.csv") %>% standardize_sites()
t_inver <- read_csv("t.inver.counts.csv") %>% standardize_sites()
e_verteb <- read_csv("e_verteb_counts_sorted.csv") %>% standardize_sites()
t_verteb <- read_csv("t.verteb.counts.csv") %>% standardize_sites()
t_verteb[is.na(t_verteb)] <- 0

# Combine PA matrices
pa_inver <- combine_pa(e_inver, t_inver)
pa_verteb <- combine_pa(e_verteb, t_verteb)

# Calculate richness
richness_df <- data.frame(
  Site = rownames(pa_inver),
  Richness_invertebrates = rowSums(pa_inver),
  Richness_vertebrates = rowSums(pa_verteb)
)
richness_df$Total_species_richness <- richness_df$Richness_invertebrates + richness_df$Richness_vertebrates

# Read environmental variables
env <- read_csv("watersheds_traits_significant.csv") %>% standardize_sites()

# Merge predictor + response
full_data <- left_join(env, richness_df, by = "Site")

# Clean column names
colnames(full_data) <- gsub(" \\(.*?\\)", "", colnames(full_data))
colnames(full_data) <- gsub("Temperature.*", "Temperature", colnames(full_data))
colnames(full_data) <- gsub("Mean Forest stand age.*", "Forest_stand_age", colnames(full_data))
colnames(full_data) <- gsub("Becks biotic index", "Becks_biotic_index", colnames(full_data))
colnames(full_data) <- gsub("Mean Canopy Cover.*", "Canopy_cover", colnames(full_data))
colnames(full_data) <- gsub("Elevation.*", "Elevation", colnames(full_data))
colnames(full_data) <- gsub("Road Density.*", "Road_density", colnames(full_data))

# Impute missing Temperature
full_data$Temperature[is.na(full_data$Temperature)] <- mean(full_data$Temperature, na.rm = TRUE)

# ----------------------------
# 3. PLOT FIGURE
# ----------------------------

predictors <- c("Temperature", "Forest_stand_age", "Becks_biotic_index",
                "Road_density", "Canopy_cover", "Elevation")

plots <- lapply(predictors, make_plot)

# Combine into grid without y-axis label first
plot_body <- plot_grid(plotlist = plots, ncol = 3)

# Add common y-axis label to the left
final_plot <- plot_grid(
  ggdraw() + draw_label("Total Taxonomic Richness", angle = 90, fontface = "bold", size = 14),
  plot_body,
  ncol = 2,
  rel_widths = c(0.06, 1)
)

# Show the plot
print(final_plot)

# Save
ggsave("Figures_for_Brooke/Richness-Habitat.png", final_plot, 
       width = 14, height = 8, dpi = 300, bg="white")

library(devEMF)

emf("Figures_for_Kathryn/Richness-Habitat.emf",
    width = 10, height = 7, bg = "white")

print(final_plot)  

dev.off()

# ----------------------------
# 4. REGRESSION EQUATIONS
# ----------------------------

regression_eqs <- list()

for (var in predictors) {
  df <- full_data %>% filter(!is.na(.data[[var]]), !is.na(Total_species_richness))
  
  if (nrow(df) >= 3) {
    model <- lm(Total_species_richness ~ ., data = df[, c(var, "Total_species_richness")])
    s <- summary(model)
    
    intercept <- coef(model)[1]
    slope <- coef(model)[2]
    r_squared <- round(s$r.squared, 2)
    
    # F-statistics
    fstat <- s$fstatistic
    f_val <- round(fstat[1], 2)
    df1 <- fstat[2]
    df2 <- fstat[3]
    
    # p-value (slope-specific, not global model)
    p_value <- s$coefficients[2, 4]
    p_str <- ifelse(p_value < 0.001, "< 0.001", round(p_value, 5))
    
    regression_eqs[[var]] <- sprintf(
      "Richness = %.3f + %.3f × %s; F(%d, %d) = %.2f, R² = %.2f, p = %s",
      intercept, slope, gsub("_", " ", var),
      df1, df2, f_val, r_squared, p_str
    )
  } else {
    regression_eqs[[var]] <- paste("Not enough data for", var)
  }
}

# Print them
cat("\n### Regression Equations for Total Species Richness ###\n")
for (name in names(regression_eqs)) {
  cat(paste0(name, ": ", regression_eqs[[name]], "\n"))
}



###########################################
# Export figure in other formats #########
##########################################
# --- PDF ---
pdf("Figures_for_Kathryn/Richness-Habitat.pdf",
    width = 14, height = 7, paper = "special")
print(final_plot)
dev.off()

# --- SVG ---
svglite("Figures_for_Kathryn/Richness-Habitat.svg",
        width = 14, height = 7)
print(final_plot)
dev.off()
