# --- Load Required Libraries ---
library(vegan)
library(FD)
library(ggplot2)
library(grid)       # for unit()
library(gridExtra)
library(cowplot)
library(dplyr)
library(patchwork)
library(ggpubr)
library(tibble)
library(tidyr)
library(svglite)  # for SVG

# --- Utility Functions ---
standardize_site_ids <- function(df, site_col = 1, prefix = "W") {
  site_ids <- df[[site_col]]
  numeric_part <- gsub("[^0-9]", "", site_ids)
  standardized_ids <- sprintf("%s%02d", prefix, as.numeric(numeric_part))
  df[[site_col]] <- standardized_ids
  df
}

declare_combine_pa <- function(edna, trad) {
  edna <- edna %>% column_to_rownames(var = colnames(edna)[1])
  trad <- trad %>% column_to_rownames(var = colnames(trad)[1])
  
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
  ((edna[shared_sites, , drop = FALSE] | trad[shared_sites, , drop = FALSE]) * 1)
}

combine_traits <- function(traits1, traits2, pa) {
  rownames(traits1) <- gsub("\\.", " ", rownames(traits1))
  rownames(traits2) <- gsub("\\.", " ", rownames(traits2))
  colnames(pa)      <- gsub("\\.", " ", colnames(pa))
  
  shared_cols <- intersect(colnames(traits1), colnames(traits2))
  traits1 <- traits1[, shared_cols, drop = FALSE]
  traits2 <- traits2[, shared_cols, drop = FALSE]
  
  all_traits <- rbind(traits1, traits2[!(rownames(traits2) %in% rownames(traits1)), ])
  
  common_species <- intersect(colnames(pa), rownames(all_traits))
  trait_matrix   <- all_traits[common_species, , drop = FALSE]
  pa_matrix      <- pa[, common_species, drop = FALSE]
  
  db <- dbFD(trait_matrix, pa_matrix, calc.FRic = TRUE, corr = "sqrt", m = 5, stand.x = TRUE)
  db$FRic
}

calc_evenness <- function(ab_matrix, Method = "shannon") {
  richness  <- rowSums(ab_matrix > 0)
  diversity <- diversity(ab_matrix, index = Method, MARGIN = 1, base = 10)
  evenness  <- diversity / log10(richness)
  evenness[is.nan(evenness)] <- NA
  evenness
}

get_feve <- function(traits_df, ab_df) {
  common <- intersect(rownames(traits_df), colnames(ab_df))
  tr <- traits_df[common, , drop = FALSE]
  ab <- ab_df[, common, drop = FALSE]
  dbFD(tr, ab, w.abun = TRUE, stand.x = TRUE, calc.FRic = FALSE)$FEve
}

standardize_taxa_names <- function(x) gsub("[._]", " ", x)

# --- Load and Prepare Data ---
forest_stand_age <- read.csv("mean_stand_age.csv")[1:24, c(1:4)]
forest_stand_age$Site <- sprintf("W%02d", as.numeric(gsub("[^0-9]", "", forest_stand_age$Site)))

e_inver_sp_data  <- read.csv("e_inverteb_counts_sorted.csv") %>% standardize_site_ids()
t_inver_sp_data  <- read.csv("t.inver.counts.csv")             %>% standardize_site_ids()
e_verteb_sp_data <- read.csv("e_verteb_counts_sorted.csv")     %>% standardize_site_ids()
t_verteb_sp_data <- read.csv("t.verteb.counts.csv")            %>% standardize_site_ids()
t_verteb_sp_data[is.na(t_verteb_sp_data)] <- 0

e_inver_traits_data <- read.csv("e_inverteb_traits_sorted.csv")
rownames(e_inver_traits_data) <- e_inver_traits_data[[1]]
e_inver_traits_data <- e_inver_traits_data[, -1] %>%
  dplyr::select(where(is.numeric)) %>%
  dplyr::select(where(~ var(., na.rm = TRUE) > 0.2))

t_inver_traits_data <- read.csv("t.inver.traits.csv")
rownames(t_inver_traits_data) <- t_inver_traits_data[[1]]
t_inver_traits_data <- t_inver_traits_data[, -1] %>%
  dplyr::select(where(is.numeric)) %>%
  dplyr::select(where(~ var(., na.rm = TRUE) > 0.2))

e_verteb_traits_data <- read.csv("e_verteb_traits_sorted.csv")
rownames(e_verteb_traits_data) <- e_verteb_traits_data[[1]]
e_verteb_traits_data <- e_verteb_traits_data[, -1] %>%
  dplyr::select(where(is.numeric)) %>%
  dplyr::select(where(~ var(., na.rm = TRUE) > 0.15))

t_verteb_traits_data <- read.csv("t.verteb.traits.csv")
rownames(t_verteb_traits_data) <- t_verteb_traits_data[[1]]
t_verteb_traits_data <- t_verteb_traits_data[, -c(1, 2)] %>%
  dplyr::select(where(is.numeric)) %>%
  dplyr::select(where(~ var(., na.rm = TRUE) > 0.2))

# --- Combine PA Matrices and Traits ---
pa_inver   <- declare_combine_pa(e_inver_sp_data,  t_inver_sp_data)
pa_verteb  <- declare_combine_pa(e_verteb_sp_data, t_verteb_sp_data)
rich_inver <- rowSums(pa_inver)
rich_verteb<- rowSums(pa_verteb)
fric_inver <- combine_traits(e_inver_traits_data,  t_inver_traits_data,  pa_inver)
fric_verteb<- combine_traits(e_verteb_traits_data, t_verteb_traits_data, pa_verteb)

# --- Standardize Names (for evenness inputs) ---
colnames(e_inver_sp_data)[-1]  <- standardize_taxa_names(colnames(e_inver_sp_data)[-1])
colnames(t_inver_sp_data)[-1]  <- standardize_taxa_names(colnames(t_inver_sp_data)[-1])
colnames(e_verteb_sp_data)[-1] <- standardize_taxa_names(colnames(e_verteb_sp_data)[-1])
colnames(t_verteb_sp_data)[-1] <- standardize_taxa_names(colnames(t_verteb_sp_data)[-1])
rownames(e_inver_traits_data)  <- standardize_taxa_names(rownames(e_inver_traits_data))
rownames(t_inver_traits_data)  <- standardize_taxa_names(rownames(t_inver_traits_data))
rownames(e_verteb_traits_data) <- standardize_taxa_names(rownames(e_verteb_traits_data))
rownames(t_verteb_traits_data) <- standardize_taxa_names(rownames(t_verteb_traits_data))

# --- Calculate Evenness (only eDNA + Traditional) ---
abund_e_inver  <- e_inver_sp_data  %>% column_to_rownames(var = colnames(e_inver_sp_data)[1])
abund_t_inver  <- t_inver_sp_data  %>% column_to_rownames(var = colnames(t_inver_sp_data)[1])
abund_e_verteb <- e_verteb_sp_data %>% column_to_rownames(var = colnames(e_verteb_sp_data)[1])
abund_t_verteb <- t_verteb_sp_data %>% column_to_rownames(var = colnames(t_verteb_sp_data)[1])

compiled_data <- data.frame(
  watershed         = forest_stand_age$Site,
  forest_stand_age  = forest_stand_age$Age_2017,
  tax_rich_inver    = rich_inver,
  tax_rich_verteb   = rich_verteb,
  fun_rich_inver    = fric_inver,
  fun_rich_verteb   = fric_verteb,
  even_e_inver_tax  = calc_evenness(abund_e_inver),
  even_t_inver_tax  = calc_evenness(abund_t_inver),
  even_e_verteb_tax = calc_evenness(abund_e_verteb),
  even_t_verteb_tax = calc_evenness(abund_t_verteb),
  even_e_inver_fun  = get_feve(e_inver_traits_data,  abund_e_inver),
  even_t_inver_fun  = get_feve(t_inver_traits_data,  abund_t_inver),
  even_e_verteb_fun = get_feve(e_verteb_traits_data, abund_e_verteb),
  even_t_verteb_fun = get_feve(t_verteb_traits_data, abund_t_verteb)
)

# Optional: fill any NA FEve in traditional vertebrates with mean (kept from your original)
compiled_data$even_t_verteb_fun[is.na(compiled_data$even_t_verteb_fun)] <-
  mean(compiled_data$even_t_verteb_fun, na.rm = TRUE)

# --- Plot data: only eDNA + Traditional ---
plot_data <- compiled_data %>%
  dplyr::select(
    watershed, forest_stand_age,
    starts_with("even_e_"),  # eDNA
    starts_with("even_t_")   # Traditional
  ) %>%
  pivot_longer(
    cols = -c(watershed, forest_stand_age),
    names_to = c("MethodKey", "group", "metric"),
    names_pattern = "even_([a-z]+)_([a-z]+)_([a-z]+)",
    values_to = "evenness"
  ) %>%
  mutate(
    Method = recode(MethodKey, e = "eDNA", t = "Traditional"),
    group  = recode(group, inver = "Invertebrates", verteb = "Vertebrates"),
    metric = recode(metric, tax = "Taxonomic", fun = "Functional")
  ) %>%
  filter(!is.na(evenness))

# --- Theme & Scales ---
base_theme <- theme_minimal(base_family = "Helvetica") +
  theme(
    panel.border   = element_rect(color = "black", fill = NA),
    axis.text      = element_text(size = 12, face = "bold"),
    axis.title.y   = element_text(size = 14, face = "bold"),
    axis.title.x   = element_blank(),
    strip.text     = element_text(size = 13, face = "bold"),
    plot.title     = element_text(hjust = 0.5, face = "bold", margin = margin(b = 5)),
    legend.position= "none",
    panel.grid     = element_blank()
  )

colors    <- c("eDNA" = "#696969", "Traditional" = "#696969")
linetypes <- c("eDNA" = "solid",   "Traditional" = "longdash")
shapes    <- c("eDNA" = 15,        "Traditional" = 17)
alphas    <- c("eDNA" = 1,         "Traditional" = 0.7)

# --- Panel maker (avoid name clashes by using .metric/.group args) ---
make_panel <- function(.metric, .group, ylab = NULL, title = NULL) {
  ggplot(
    subset(plot_data, metric == .metric & group == .group),
    aes(x = forest_stand_age, y = evenness, color = Method, linetype = Method, shape = Method)
  ) +
    geom_point(aes(alpha = Method), size = 2.5) +
    geom_smooth(method = "lm", formula = y ~ x, se = TRUE) +
    labs(y = ylab, title = title) +
    scale_color_manual(values = colors) +
    scale_linetype_manual(values = linetypes) +
    scale_shape_manual(values = shapes) +
    scale_alpha_manual(values = alphas) +
    scale_x_continuous(
      limits = c(30, 130),           # X-axis starts at 30, ends at 130
      breaks = seq(30, 130, by = 20) # Tick marks every 20
    ) +
    scale_y_continuous(
      limits = c(0, 1),              # Y-axis from 0 to 1
      breaks = seq(0, 1, by = 0.25)  # Tick marks every 0.25
    ) +
    base_theme +
    theme(
      axis.ticks = element_line(color = "black", size = 0.5), # Show ticks
      axis.ticks.length = unit(0.2, "cm")
    )
}

# --- Build panels ---
p1 <- make_panel("Taxonomic",  "Invertebrates", "Taxonomic Evenness",  "Invertebrates")
p2 <- make_panel("Taxonomic",  "Vertebrates",   NULL,                   "Vertebrates")
p3 <- make_panel("Functional", "Invertebrates", "Functional Evenness")
p4 <- make_panel("Functional", "Vertebrates",   NULL)

# --- Legend with only two methods ---
legend <- get_legend(
  ggplot(subset(plot_data, metric == "Functional" & group == "Vertebrates"),
         aes(x = forest_stand_age, y = evenness, color = Method, linetype = Method, shape = Method)) +
    geom_point(aes(alpha = Method), size = 2.5) +   # still sets plot point size
    geom_smooth(method = "lm", formula = y ~ x, se = TRUE) +
    scale_color_manual(values = colors) +
    scale_linetype_manual(values = linetypes) +
    scale_shape_manual(values = shapes) +
    scale_alpha_manual(values = alphas) +
    guides(shape = guide_legend(override.aes = list(size = 5))) +  # <-- bigger legend symbols
    theme_minimal(base_family = "Helvetica") +
    theme(
      legend.position   = "top",
      legend.title      = element_text(face = "bold"),
      legend.text       = element_text(face = "bold"),
      legend.key.width  = unit(2, "cm"),
      panel.grid        = element_blank(),
      panel.border      = element_blank()
    )
)

# --- Assemble figure ---
final_plot <- (p1 | p2) / (p3 | p4) + plot_layout(guides = "collect") & theme(legend.position = "none")

x_lab <- ggplot() +
  theme_void() +
  annotate("text", x = 0.5, y = 0.5,
           label = "Mean watershed stand age (years)",
           size = 5, fontface = "bold", hjust = 0.5)

final_figure <- wrap_elements(legend) / final_plot / x_lab +
  plot_layout(heights = c(0.1, 1, 0.07))

print(final_figure)

#Save the final figure
ggsave("Figures_for_Brooke/Evenness.png",final_figure, width = 10, height = 7, dpi = 300, type = "cairo", bg = "white")


library(devEMF)

emf("Figures_for_Kathryn/Evenness.emf",
    width = 10, height = 7, bg = "white")

print(final_plot)  

dev.off()


# --- Regression Equations (only eDNA + Traditional) ---
models <- list(
  "eDNA Taxonomic Evenness (Invertebrates)"         = lm(evenness ~ forest_stand_age, data = subset(plot_data, Method == "eDNA"        & metric == "Taxonomic"  & group == "Invertebrates")),
  "Traditional Taxonomic Evenness (Invertebrates)"  = lm(evenness ~ forest_stand_age, data = subset(plot_data, Method == "Traditional" & metric == "Taxonomic"  & group == "Invertebrates")),
  "eDNA Functional Evenness (Invertebrates)"        = lm(evenness ~ forest_stand_age, data = subset(plot_data, Method == "eDNA"        & metric == "Functional" & group == "Invertebrates")),
  "Traditional Functional Evenness (Invertebrates)" = lm(evenness ~ forest_stand_age, data = subset(plot_data, Method == "Traditional" & metric == "Functional" & group == "Invertebrates")),
  "eDNA Taxonomic Evenness (Vertebrates)"           = lm(evenness ~ forest_stand_age, data = subset(plot_data, Method == "eDNA"        & metric == "Taxonomic"  & group == "Vertebrates")),
  "Traditional Taxonomic Evenness (Vertebrates)"    = lm(evenness ~ forest_stand_age, data = subset(plot_data, Method == "Traditional" & metric == "Taxonomic"  & group == "Vertebrates")),
  "eDNA Functional Evenness (Vertebrates)"          = lm(evenness ~ forest_stand_age, data = subset(plot_data, Method == "eDNA"        & metric == "Functional" & group == "Vertebrates")),
  "Traditional Functional Evenness (Vertebrates)"   = lm(evenness ~ forest_stand_age, data = subset(plot_data, Method == "Traditional" & metric == "Functional" & group == "Vertebrates"))
)

# Function to extract summary stats
summarize_model <- function(model) {
  s <- summary(model)
  coefs <- round(coef(model), 3)
  r2 <- round(s$r.squared, 2)
  fstat <- s$fstatistic
  f_val <- round(fstat[1], 2)
  df1 <- fstat[2]
  df2 <- fstat[3]
  pval <- signif(pf(f_val, df1, df2, lower.tail = FALSE), 3)
  paste0("Evenness = ", coefs[1], " + ", coefs[2], " × Mean watershed stand age; ",
         "F(", df1, ", ", df2, ") = ", f_val, ", R² = ", r2, ", p = ", 
         ifelse(pval < 0.001, "< 0.001", pval))
}

# Apply to all models
regression_results <- lapply(models, summarize_model)
names(regression_results) <- names(models)

regression_results




########################################
##Export figure in other formats ##### 
######################################

# --- PDF ---
pdf("Figures_for_Kathryn/Evenness.pdf",
    width = 10, height = 7, paper = "special")
print(final_plot)
dev.off()

# --- SVG ---
svglite("Figures_for_Kathryn/Evenness.svg",
        width = 10, height = 7)
print(final_plot)
dev.off()


