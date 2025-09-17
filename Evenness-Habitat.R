# Load required libraries
library(ggplot2)
library(dplyr)
library(readr)
library(cowplot)
library(vegan)
library(tibble)
library(broom)
library(grid)
library(svglite)

# ----------------------------
# 1. Load & preprocess data
# ----------------------------

standardize_sites <- function(df, col = 1) {
  df <- as.data.frame(df)
  df[[col]] <- sprintf("W%02d", as.numeric(gsub("[^0-9]", "", df[[col]])))
  df
}

# Read counts
e_inver   <- read_csv("e_inverteb_counts_sorted.csv") %>% standardize_sites()
t_inver   <- read_csv("t.inver.counts.csv")           %>% standardize_sites()
e_verteb  <- read_csv("e_verteb_counts_sorted.csv")   %>% standardize_sites()
t_verteb  <- read_csv("t.verteb.counts.csv")          %>% standardize_sites()
t_verteb[is.na(t_verteb)] <- 0

# Read environment
env <- read_csv("watersheds_traits_significant.csv") %>% standardize_sites(col = "Site")

# Set rownames
e_inver   <- column_to_rownames(e_inver,   "watershed")
t_inver   <- column_to_rownames(t_inver,   "watershed")
e_verteb  <- column_to_rownames(e_verteb,  "watershed")
t_verteb  <- column_to_rownames(t_verteb,  "watershed")

# ----------------------------
# 2. Evenness function
# ----------------------------

calc_evenness <- function(mat) {
  richness <- rowSums(mat > 0)
  div      <- diversity(mat, index = "shannon", MARGIN = 1, base = 10)
  even     <- div / log10(richness)
  even[is.nan(even)] <- NA
  even
}

# ----------------------------
# 3. Calculate evenness
# ----------------------------

compiled_data <- data.frame(
  Site              = rownames(e_inver),
  even_e_inver_tax  = calc_evenness(e_inver),
  even_t_inver_tax  = calc_evenness(t_inver),
  even_e_verteb_tax = calc_evenness(e_verteb),
  even_t_verteb_tax = calc_evenness(t_verteb)
)

compiled_data$even_e_inver_tax <- ifelse(
  is.na(compiled_data$even_e_inver_tax),
  mean(compiled_data$even_e_inver_tax, na.rm = TRUE),
  compiled_data$even_e_inver_tax
)

# Merge with environment
full_data <- left_join(env, compiled_data, by = "Site")

# ----------------------------
# 4. Panel plotting function
# ----------------------------

# colors: significant positive = orange, significant negative = light blue, else grey
get_color <- function(model) {
  stats <- glance(model)
  slope <- coef(model)[2]
  if (stats$p.value < 0.1) {
    if (slope > 0) return("#D89000") else return("#76C3F0")
  } else {
    return("#888888")
  }
}

make_panel <- function(data, xvar, y1, y2, xlab) {
  # Fit models & pick colors separately for eDNA (y1) and Traditional (y2)
  mod1 <- lm(as.formula(paste(y1, "~", xvar)), data = data)
  mod2 <- lm(as.formula(paste(y2, "~", xvar)), data = data)
  col1 <- get_color(mod1)  # eDNA color
  col2 <- get_color(mod2)  # Traditional color
  
  ggplot(data) +
    # eDNA (square + solid)
    geom_point(aes_string(x = xvar, y = y1, shape = '"eDNA"', linetype = '"eDNA"'),
               color = col1, size = 3) +
    geom_smooth(aes_string(x = xvar, y = y1, linetype = '"eDNA"'),
                method = "lm", se = TRUE, color = col1) +
    # Traditional (triangle + longdash)
    geom_point(aes_string(x = xvar, y = y2, shape = '"Traditional"', linetype = '"Traditional"'),
               color = col2, size = 3) +
    geom_smooth(aes_string(x = xvar, y = y2, linetype = '"Traditional"'),
                method = "lm", se = TRUE, color = col2) +
    # Symbology by method
    scale_shape_manual(values   = c("eDNA" = 15, "Traditional" = 17)) +
    scale_linetype_manual(values = c("eDNA" = "solid", "Traditional" = "longdash")) +
    
    # Force y-axis from 0 to 1, ticks every 0.25
    scale_y_continuous(limits = c(0, 1), breaks = seq(0.2, 1, 0.2)) +
    
    # Keep x ticks visible (no forced range, but could add limits if needed)
    scale_x_continuous(breaks = waiver()) +
    
    labs(x = xlab, y = NULL) +
    theme_minimal(base_size = 13) +
    theme(
      axis.title    = element_text(face = "bold"),
      axis.text     = element_text(face = "bold"),
      axis.ticks    = element_line(color = "black", linewidth = 0.5),
      axis.ticks.length = unit(0.2, "cm"),
      panel.grid    = element_blank(),
      panel.border  = element_rect(color = "black", fill = NA, linewidth = 1),
      legend.position = "none"
    )
}


# ----------------------------
# 5. Build individual panels
# ----------------------------

p1 <- make_panel(full_data, "`Temperature (Mean7dayMax)`",
                 "even_e_inver_tax", "even_t_inver_tax",
                 "Temperature (7-day max °C)")

p2 <- make_panel(full_data, "`Distance to splash dam (m)`",
                 "even_e_inver_tax", "even_t_inver_tax",
                 "Distance to splash dam (m)")

p3 <- make_panel(full_data, "`Temperature (Mean7dayMax)`",
                 "even_e_verteb_tax", "even_t_verteb_tax",
                 "Temperature (7-day max °C)")

p4 <- make_panel(full_data, "`Distance to splash dam (m)`",
                 "even_e_verteb_tax", "even_t_verteb_tax",
                 "Distance to splash dam (m)")

# ----------------------------
# 6. Legend (method-only; bigger symbols; neutral gray)
# ----------------------------

legend <- get_legend(
  ggplot(full_data, aes(x = `Temperature (Mean7dayMax)`)) +
    geom_point(aes(y = even_e_inver_tax, shape = "eDNA", linetype = "eDNA"),
               color = "#696969", size = 3) +
    geom_smooth(aes(y = even_e_inver_tax, linetype = "eDNA"),
                method = "lm", se = TRUE, color = "#696969") +
    geom_point(aes(y = even_t_inver_tax, shape = "Traditional", linetype = "Traditional"),
               color = "#696969", size = 3) +
    geom_smooth(aes(y = even_t_inver_tax, linetype = "Traditional"),
                method = "lm", se = TRUE, color = "#696969") +
    scale_shape_manual(name = "Method",
                       values = c("eDNA" = 15, "Traditional" = 17)) +
    scale_linetype_manual(name = "Method",
                          values = c("eDNA" = "solid", "Traditional" = "longdash")) +
    guides(
      shape    = guide_legend(override.aes = list(size = 5)),
      linetype = guide_legend(override.aes = list(size = 1.2))
    ) +
    theme_minimal(base_family = "Helvetica") +
    theme(
      legend.position  = "top",
      legend.title     = element_text(face = "bold"),
      legend.text      = element_text(face = "bold"),
      legend.key.width = unit(1.5, "cm"),
      panel.grid       = element_blank(),
      panel.border     = element_blank()
    )
)

# ----------------------------
# 7. Combine layout
# ----------------------------

top_titles <- plot_grid(
  ggdraw() + draw_label("Invertebrates", fontface = "bold", size = 15),
  ggdraw() + draw_label("Vertebrates",   fontface = "bold", size = 15),
  ncol = 2
)

main_panels <- plot_grid(
  p1, p3,
  p2, p4,
  ncol = 2
)

main_with_y <- plot_grid(
  ggdraw() + draw_label("Total Taxonomic Evenness", angle = 90, fontface = "bold", size = 14),
  main_panels,
  ncol = 2,
  rel_widths = c(0.07, 1)
)

final_plot <- plot_grid(
  legend,
  top_titles,
  main_with_y,
  ncol = 1,
  rel_heights = c(0.08, 0.08, 1)
)

print(final_plot)

# Save
ggsave("Figures_for_Brooke/Evenness-Habitat.png",
       final_plot, width = 10, height = 7, dpi = 300, bg = "white")

library(devEMF)
emf("Figures_for_Kathryn/Evenness-Habitat.emf",
    width = 10, height = 7, bg = "white")
print(final_plot)
dev.off()

###################################################
####### Regression Equations ######################
###################################################
library(broom)
library(dplyr)

# rounding helpers
round3 <- function(x) sprintf("%.3f", x)
round2 <- function(x) sprintf("%.2f", x)
fmt_p  <- function(p) {
  if (is.na(p)) return("NA")
  if (p < 0.001) "<0.001" else sprintf("%.3f", p)
}

# variable combos
combo_list <- list(
  list(x = "Temperature (Mean7dayMax)", y = "even_e_inver_tax",  label = "eDNA Taxonomic Evenness (Invertebrates)"),
  list(x = "Temperature (Mean7dayMax)", y = "even_t_inver_tax",  label = "Traditional Taxonomic Evenness (Invertebrates)"),
  list(x = "Temperature (Mean7dayMax)", y = "even_e_verteb_tax", label = "eDNA Taxonomic Evenness (Vertebrates)"),
  list(x = "Temperature (Mean7dayMax)", y = "even_t_verteb_tax", label = "Traditional Taxonomic Evenness (Vertebrates)"),
  list(x = "Distance to splash dam (m)", y = "even_e_inver_tax",  label = "eDNA Taxonomic Evenness (Invertebrates)"),
  list(x = "Distance to splash dam (m)", y = "even_t_inver_tax",  label = "Traditional Taxonomic Evenness (Invertebrates)"),
  list(x = "Distance to splash dam (m)", y = "even_e_verteb_tax", label = "eDNA Taxonomic Evenness (Vertebrates)"),
  list(x = "Distance to splash dam (m)", y = "even_t_verteb_tax", label = "Traditional Taxonomic Evenness (Vertebrates)")
)

# loop through each combo
for (combo in combo_list) {
  xvar  <- combo$x
  yvar  <- combo$y
  label <- combo$label
  
  df <- full_data %>% filter(!is.na(.data[[xvar]]), !is.na(.data[[yvar]]))
  model <- lm(as.formula(paste0(yvar, " ~ `", xvar, "`")), data = df)
  
  coefs <- coef(model)
  intercept <- round3(coefs[1])
  slope     <- round3(coefs[2])
  
  g     <- glance(model)
  t     <- tidy(model)
  
  r2    <- round2(g$r.squared)
  pval  <- fmt_p(t$p.value[2])   # slope p-value
  
  # F-statistics and degrees of freedom
  fstat <- summary(model)$fstatistic
  f_val <- round2(fstat[1])
  df1   <- fstat[2]
  df2   <- fstat[3]
  
  # build equation string
  eq <- paste0(label, ": Evenness = ", intercept, " + ", slope,
               " × ", xvar, "; F(", df1, ", ", df2, ") = ", f_val,
               ", R² = ", r2, ", p = ", pval)
  
  cat(eq, "\n\n")
}

#########################################
# Export figure in other formats #######
########################################
# --- PDF ---
pdf("Figures_for_Kathryn/Evenness-Habitat.pdf",
    width = 10, height = 7, paper = "special")
print(final_plot)
dev.off()

# --- SVG ---
svglite("Figures_for_Kathryn/Evenness-Habitat.svg",
        width = 10, height = 7)
print(final_plot)
dev.off()
