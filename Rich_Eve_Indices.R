# load("Richness.RData")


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
custom_theme <- theme_minimal(base_family="Helvetica") +
  theme(panel.grid = element_blank(),
        panel.border = element_rect(color="black", fill=NA),
        axis.text = element_text(size=12),
        axis.title = element_text(size=14, face="bold"),
        plot.margin = margin(5, 10, 5, 10))

# Plot A: Taxonomic Richness
pA <- ggplot(compiled_data, aes(x = forest_stand_age)) +
  geom_point(aes(y = tax_rich_inver), color = "orange", size = 3) +
  geom_smooth(aes(y = tax_rich_inver), method = "lm", color = "orange", se = TRUE) +
  geom_point(aes(y = tax_rich_verteb), color = "goldenrod", size = 3, alpha = 0.6) +
  geom_smooth(aes(y = tax_rich_verteb), method = "lm", color = "goldenrod", se = TRUE, linetype = "dashed") +
  annotate("text", x = 110, y = max(compiled_data$tax_rich_inver),
           label = paste0("p=", stats_inver_sp$p, ", R²=", stats_inver_sp$r2), size = 4) +
  annotate("text", x = 110, y = max(compiled_data$tax_rich_verteb) - 10,
           label = paste0("p=", stats_verteb_sp$p, ", R²=", stats_verteb_sp$r2), size = 4) +
  scale_x_continuous(breaks = seq(30, 130, 20), limits = c(30, 130)) +
  labs(y = "Taxonomic richness", x = NULL) +
  custom_theme

# Plot B: Functional Richness
pB <- ggplot(compiled_data, aes(x = forest_stand_age)) +
  geom_point(aes(y = fun_rich_inver), color = "orange", size = 3) +
  geom_smooth(aes(y = fun_rich_inver), method = "lm", color = "orange", se = TRUE) +
  geom_point(aes(y = fun_rich_verteb), color = "goldenrod", size = 3, alpha = 0.6) +
  geom_smooth(aes(y = fun_rich_verteb), method = "lm", color = "goldenrod", se = TRUE, linetype = "dashed") +
  annotate("text", x = 110, y = max(compiled_data$fun_rich_inver)-65,
           label = paste0("p=", stats_inver_fun$p, ", R²=", stats_inver_fun$r2), size = 4) +
  annotate("text", x = 110, y = max(compiled_data$fun_rich_verteb) -50,
           label = paste0("p=", stats_verteb_fun$p, ", R²=", stats_verteb_fun$r2), size = 4) +
  scale_x_continuous(breaks = seq(30, 130, 20), limits = c(30, 130)) +
  labs(y = "Functional richness", x = "Mean watershed stand age (years)") +
  custom_theme

# Combine and show
final_plot <- pA / pB + plot_layout(guides = "collect")
print(final_plot)


save.image(file = "Richness.RData")



#————————————————————————————————————————————————
# Save the final figure
# ggsave("C:/Users/hp/Box/eDNA postdoc/Datasets/CoastalBiodiv/Coastal_biodiversity_Figures_Final/Fig_2.png", 
#        shared_y_plot, width = 7, height = 9, dpi = 600, type = "cairo", bg = "white")
# 
# ggsave("C:/Users/hp/Box/eDNA postdoc/Datasets/CoastalBiodiv/Coastal_biodiversity_Figures_Final/Fig_2.pdf", 
#        shared_y_plot, width = 7, height = 9, dpi = 600, bg = "white")
# 
# library(devEMF)
# 
# emf("C:/Users/hp/Box/eDNA postdoc/Datasets/CoastalBiodiv/Coastal_biodiversity_Figures_Final/To Kathryn/Fig_2.emf", 
#     width = 7, height = 9, bg = "white")
# 
# print(shared_y_plot)  # <<< THIS LINE draws the plot into the file
# 
# dev.off()

############################################################
######## Regression Equations #############################
############################################################
# 
# # 1) Invertebrate Species Richness vs. Forest Stand Age
# model_inver_sp <- lm(species_richness_invertebrates ~ forest_stand_age, data = compiled_data)
# cat("Invertebrate Species Richness:\n")
# cat("  Equation: y =", round(coef(model_inver_sp)[1], 2), "+",
#     round(coef(model_inver_sp)[2], 2), "* Age\n\n")
# print(summary(model_inver_sp))
# 
# # 2) Vertebrate Species Richness vs. Forest Stand Age
# model_verte_sp <- lm(species_richness_vertebrates ~ forest_stand_age, data = compiled_data)
# cat("\nVertebrate Species Richness:\n")
# cat("  Equation: y =", round(coef(model_verte_sp)[1], 2), "+",
#     round(coef(model_verte_sp)[2], 2), "* Age\n\n")
# print(summary(model_verte_sp))
# 
# # 3) Invertebrate Functional Richness vs. Forest Stand Age
# model_inver_fun <- lm(functional_richness_invertebrates ~ forest_stand_age, data = compiled_data)
# cat("\nInvertebrate Functional Richness:\n")
# cat("  Equation: y =", round(coef(model_inver_fun)[1], 2), "+",
#     round(coef(model_inver_fun)[2], 2), "* Age\n\n")
# print(summary(model_inver_fun))
# 
# # 4) Vertebrate Functional Richness vs. Forest Stand Age
# model_verte_fun <- lm(functional_richness_vertebrates ~ forest_stand_age, data = compiled_data)
# cat("\nVertebrate Functional Richness:\n")
# cat("  Equation: y =", round(coef(model_verte_fun)[1], 2), "+",
#     round(coef(model_verte_fun)[2], 2), "* Age\n\n")
# print(summary(model_verte_fun))
# 
