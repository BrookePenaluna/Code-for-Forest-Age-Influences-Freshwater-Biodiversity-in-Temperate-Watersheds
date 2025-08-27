# Load necessary libraries
library(vegan)
library(FD)
library(ggplot2)
library(gridExtra)
library(cowplot)
library(dplyr)
library(patchwork)
library(ggpubr)
library(tibble)

# Function to standardize site/watershed IDs
standardize_site_ids <- function(df, site_col = 1, prefix = "W") {
  site_ids <- df[[site_col]]
  numeric_part <- gsub("[^0-9]", "", site_ids)
  standardized_ids <- sprintf("%s%02d", prefix, as.numeric(numeric_part))
  df[[site_col]] <- standardized_ids
  return(df)
}

# Function to combine eDNA + traditional PA matrices
declare_combine_pa <- function(edna, trad) {
  edna <- edna %>% tibble::column_to_rownames(var = colnames(edna)[1])
  trad <- trad %>% tibble::column_to_rownames(var = colnames(trad)[1])
  
  # Fix name format: replace dots with spaces
  colnames(edna) <- gsub("\\.", " ", colnames(edna))
  colnames(trad) <- gsub("\\.", " ", colnames(trad))
  
  edna <- as.data.frame((as.matrix(edna) > 0) * 1)
  trad <- as.data.frame((as.matrix(trad) > 0) * 1)
  
  all_taxa <- union(colnames(edna), colnames(trad))
  
  for (taxon in setdiff(all_taxa, colnames(edna))) edna[[taxon]] <- 0
  for (taxon in setdiff(all_taxa, colnames(trad))) trad[[taxon]] <- 0
  
  edna <- edna[, all_taxa, drop = FALSE]
  trad <- trad[, all_taxa, drop = FALSE]
  
  shared_sites <- intersect(rownames(edna), rownames(trad))
  combined <- ((edna[shared_sites, , drop=FALSE] | trad[shared_sites, , drop=FALSE]) * 1)
  return(combined)
}

# Function to combine traits and calculate FRic (within method only)
combine_traits <- function(traits1, traits2, pa) {
  # Fix rownames to have spaces instead of dots
  rownames(traits1) <- gsub("\\.", " ", rownames(traits1))
  rownames(traits2) <- gsub("\\.", " ", rownames(traits2))
  colnames(pa) <- gsub("\\.", " ", colnames(pa))
  
  shared_cols <- intersect(colnames(traits1), colnames(traits2))
  traits1 <- traits1[, shared_cols, drop = FALSE]
  traits2 <- traits2[, shared_cols, drop = FALSE]
  
  all_traits <- rbind(traits1, traits2[!(rownames(traits2) %in% rownames(traits1)), ])
  common_species <- intersect(colnames(pa), rownames(all_traits))
  trait_matrix <- all_traits[common_species, , drop=FALSE]
  pa_matrix <- pa[, common_species, drop=FALSE]
  db <- dbFD(trait_matrix, pa_matrix, calc.FRic = TRUE, corr = "sqrt", m = 5, stand.x = TRUE)
  return(db$FRic)
}

# Load and prepare datasets
forest_stand_age <- read.csv("mean_stand_age.csv")[1:24, c(1:4)]
forest_stand_age$Site <- sprintf("W%02d", as.numeric(gsub("[^0-9]", "", forest_stand_age$Site)))

e_inver_sp_data <- read.csv("e_inverteb_counts_sorted.csv") %>% standardize_site_ids()
t_inver_sp_data <- read.csv("t.inver.counts.csv") %>% standardize_site_ids()
e_verteb_sp_data <- read.csv("e_verteb_counts_sorted.csv") %>% standardize_site_ids()
t_verteb_sp_data <- read.csv("t.verteb.counts.csv") %>% standardize_site_ids()
t_verteb_sp_data[is.na(t_verteb_sp_data)] <- 0

# Traits
# Invertebrate traits
e_inver_traits_data <- read.csv("e_inverteb_traits_sorted.csv")
rownames(e_inver_traits_data) <- e_inver_traits_data[[1]]
e_inver_traits_data <- e_inver_traits_data[, -1] %>% select(where(is.numeric)) %>% select(where(~ var(., na.rm = TRUE) > 0.2))

t_inver_traits_data <- read.csv("t.inver.traits.csv")
rownames(t_inver_traits_data) <- t_inver_traits_data[[1]]
t_inver_traits_data <- t_inver_traits_data[, -1] %>% select(where(is.numeric)) %>% select(where(~ var(., na.rm = TRUE) > 0.2))

# Vertebrate traits
e_verteb_traits_data <- read.csv("e_verteb_traits_sorted.csv")
rownames(e_verteb_traits_data) <- e_verteb_traits_data[[1]]
e_verteb_traits_data <- e_verteb_traits_data[, -1] %>% select(where(is.numeric)) %>% select(where(~ var(., na.rm = TRUE) > 0.15))

t_verteb_traits_data <- read.csv("t.verteb.traits.csv")
rownames(t_verteb_traits_data) <- t_verteb_traits_data[[1]]
t_verteb_traits_data <- t_verteb_traits_data[, -c(1,2)] %>% select(where(is.numeric)) %>% select(where(~ var(., na.rm = TRUE) > 0.2))

# Combine and calculate (per group)
pa_inver <- declare_combine_pa(e_inver_sp_data, t_inver_sp_data)
pa_verteb <- declare_combine_pa(e_verteb_sp_data, t_verteb_sp_data)
rich_inver <- rowSums(pa_inver)
rich_verteb <- rowSums(pa_verteb)
fric_inver <- combine_traits(e_inver_traits_data, t_inver_traits_data, pa_inver)
fric_verteb <- combine_traits(e_verteb_traits_data, t_verteb_traits_data, pa_verteb)

compiled_data <- data.frame(
  watershed = forest_stand_age$Site,
  forest_stand_age = forest_stand_age$Age_2017,
  tax_rich_inver = rich_inver,
  tax_rich_verteb = rich_verteb,
  fun_rich_inver = fric_inver,
  fun_rich_verteb = fric_verteb
)

# Regression stats
get_stats <- function(x, y) {
  mod <- lm(y ~ x)
  list(p = sprintf("%.2f", summary(mod)$coefficients[2,4]),
       r2 = sprintf("%.2f", summary(mod)$r.squared))
}

stats_inver_sp <- get_stats(compiled_data$forest_stand_age, compiled_data$tax_rich_inver)
stats_verteb_sp <- get_stats(compiled_data$forest_stand_age, compiled_data$tax_rich_verteb)
stats_inver_fun <- get_stats(compiled_data$forest_stand_age, compiled_data$fun_rich_inver)
stats_verteb_fun <- get_stats(compiled_data$forest_stand_age, compiled_data$fun_rich_verteb)

# Plotting theme
custom_theme <- theme_minimal(base_family = "Helvetica") +
  theme(
    panel.grid    = element_blank(),
    panel.border  = element_rect(color = "black", fill = NA),
    axis.text     = element_text(size = 12),
    axis.title    = element_text(size = 14, face = "bold"),
    plot.margin   = margin(5, 10, 5, 10)
  )

# — 1. Invertebrate Taxonomic Richness —
p1 <- ggplot(compiled_data, aes(forest_stand_age, tax_rich_inver)) +
  geom_point(color = "orange", size = 3) +
  geom_smooth(method = "lm", color = "orange", se = TRUE) +
  scale_x_continuous(breaks = seq(30, 130, 20), limits = c(30, 130)) +
  custom_theme +
  labs(x = NULL, y = "Taxonomic Richness") +
  ggtitle("Invertebrates") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

# — 2. Vertebrate Taxonomic Richness —
p2 <- ggplot(compiled_data, aes(forest_stand_age, tax_rich_verteb)) +
  geom_point(color = "goldenrod", size = 3, alpha = 0.8) +
  geom_smooth(method = "lm", color = "goldenrod", se = TRUE) +
  scale_x_continuous(breaks = seq(30, 130, 20), limits = c(30, 130)) +
  custom_theme +
  labs(x = NULL, y = NULL) +
  ggtitle("Vertebrates") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

# — 3. Invertebrate Functional Richness —
p3 <- ggplot(compiled_data, aes(forest_stand_age, fun_rich_inver)) +
  geom_point(color = "orange", size = 3) +
  geom_smooth(method = "lm", color = "orange", se = TRUE) +
  scale_x_continuous(breaks = seq(30, 130, 20), limits = c(30, 130)) +
  custom_theme +
  labs(x = NULL, y = "Functional Richness")

# — 4. Vertebrate Functional Richness —
p4 <- ggplot(compiled_data, aes(forest_stand_age, fun_rich_verteb)) +
  geom_point(color = "goldenrod", size = 3, alpha = 0.8) +
  geom_smooth(method = "lm", color = "goldenrod", se = TRUE) +
  scale_x_continuous(breaks = seq(30, 130, 20), limits = c(30, 130)) +
  custom_theme +
  labs(x = NULL, y = NULL)

# — 5. Strip unwanted axis titles —
p1c <- p1 + theme(axis.title.x = element_blank())  # keep y-label
p2c <- p2 + theme(axis.title    = element_blank())
p3c <- p3 + theme(axis.title.x = element_blank())  # keep y-label
p4c <- p4 + theme(axis.title    = element_blank())

# — 6. Assemble panels —
top_row    <- plot_grid(p1c, p2c, ncol = 2, align = "h")
bottom_row <- plot_grid(p3c, p4c, ncol = 2, align = "h")
panel_grid <- plot_grid(top_row, bottom_row, ncol = 1, align = "v")

# — 7. Add one common X label at bottom —
final_plot <- ggdraw() +
  draw_plot(panel_grid, x = 0, y = 0.05, width = 1, height = 0.95) +
  draw_label("Mean watershed stand age (years)", x = 0.5, y = 0.02, fontface = "bold", size = 14)
print(final_plot)


#Save the final figure
ggsave("Figures_for_Brooke/Richness.png",final_plot, width = 10, height = 7, dpi = 300, type = "cairo", bg = "white")


library(devEMF)

emf("Figures_for_Kathryn/Richness.emf",
    width = 10, height = 7, bg = "white")

print(final_plot)  

dev.off()

############################################################
######## Regression Equations #############################
############################################################
# Regressions: Richness ~ Forest Stand Age
richness_results <- list()

# 1. eDNA Taxonomic Richness (Invertebrates)
m1 <- lm(tax_rich_inver ~ forest_stand_age, data = compiled_data)
richness_results[["Taxonomic Richness (Invertebrates)"]] <-
  sprintf("Richness = %.3f + %.3f × Mean watershed stand age; R² = %.2f, p = %s",
          coef(m1)[1], coef(m1)[2],
          summary(m1)$r.squared,
          ifelse(summary(m1)$coefficients[2, 4] < 0.001, "< 0.001", round(summary(m1)$coefficients[2, 4], 3)))

# 2. Taxonomic Richness (Vertebrates)
m2 <- lm(tax_rich_verteb ~ forest_stand_age, data = compiled_data)
richness_results[["Taxonomic Richness (Vertebrates)"]] <-
  sprintf("Richness = %.3f + %.3f × Mean watershed stand age; R² = %.2f, p = %s",
          coef(m2)[1], coef(m2)[2],
          summary(m2)$r.squared,
          ifelse(summary(m2)$coefficients[2, 4] < 0.001, "< 0.001", round(summary(m2)$coefficients[2, 4], 3)))

# 3. Functional Richness (Invertebrates)
m3 <- lm(fun_rich_inver ~ forest_stand_age, data = compiled_data)
richness_results[["Functional Richness (Invertebrates)"]] <-
  sprintf("Richness = %.3f + %.3f × Mean watershed stand age; R² = %.2f, p = %s",
          coef(m3)[1], coef(m3)[2],
          summary(m3)$r.squared,
          ifelse(summary(m3)$coefficients[2, 4] < 0.001, "< 0.001", round(summary(m3)$coefficients[2, 4], 3)))

# 4. Functional Richness (Vertebrates)
m4 <- lm(fun_rich_verteb ~ forest_stand_age, data = compiled_data)
richness_results[["Functional Richness (Vertebrates)"]] <-
  sprintf("Richness = %.3f + %.3f × Mean watershed stand age; R² = %.2f, p = %s",
          coef(m4)[1], coef(m4)[2],
          summary(m4)$r.squared,
          ifelse(summary(m4)$coefficients[2, 4] < 0.001, "< 0.001", round(summary(m4)$coefficients[2, 4], 3)))

# View results
richness_results
