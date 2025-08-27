# -----------------------------
# LOAD REQUIRED LIBRARIES
# -----------------------------
library(tidyverse)
library(readr)
library(readxl)
library(writexl)

# -----------------------------
# LOAD FILES
# -----------------------------
e_verteb <- read_csv("e_verteb_counts_sorted.csv")
e_inverteb <- read_csv("e_inverteb_counts_sorted.csv")
t_verteb <- read_csv("t.verteb.counts.csv")
t_inver <- read_csv("t.inver.counts.csv")
macro_ref <- read_csv("macro for supplementary.csv")

# -----------------------------
# FUNCTION TO PROCESS DATASETS
# -----------------------------
process_data <- function(df, method, tax_group) {
  df_long <- df %>%
    pivot_longer(-watershed, names_to = "Taxon", values_to = "Count") %>%
    group_by(Taxon) %>%
    summarise(`Watershed Count` = sum(Count > 0, na.rm = TRUE)) %>%
    ungroup()
  
  # Parse Genus and Species
  taxonomy <- df_long %>%
    mutate(
      Genus = case_when(
        str_detect(Taxon, "^Genus ") ~ str_remove(Taxon, "^Genus "),
        str_detect(Taxon, " ") ~ word(Taxon, 1),
        TRUE ~ Taxon
      ),
      Species = case_when(
        str_detect(Taxon, "^Genus ") ~ "",
        str_detect(Taxon, " ") ~ word(Taxon, 2),
        TRUE ~ ""
      ),
      Method = method,
      `Taxonomic Group` = tax_group,
      Order = "",
      Family = ""
    ) %>%
    select(Method, Order, Family, Genus, Species, `Watershed Count`, `Taxonomic Group`)
  
  return(taxonomy)
}

# -----------------------------
# PROCESS eDNA DATASETS
# -----------------------------
e_verteb_summary <- process_data(e_verteb, "eDNA", "Vertebrates")
e_inverteb_summary <- process_data(e_inverteb, "eDNA", "Invertebrates")

# -----------------------------
# PROCESS TRADITIONAL VERTEBRATES
# -----------------------------
t_verteb_summary <- process_data(t_verteb, "Traditional", "Vertebrates")

# -----------------------------
# PROCESS TRADITIONAL INVERTEBRATES (FIXED VERSION)
# -----------------------------

# Step 1: Attach real column names as 'Taxon' to macro reference
macro_ref_clean <- macro_ref %>%
  mutate(across(everything(), ~na_if(., "(blank)")),
         Genus = ifelse(is.na(Genus), "", Genus),
         Species = ifelse(is.na(Species), "", Species),
         Family = ifelse(is.na(Family), "", Family),
         Order = ifelse(is.na(Order), "", Order)) %>%
  mutate(Taxon = colnames(t_inver)[-1])  # Real taxon names from data

# Step 2: Compute watershed counts
t_inver_long <- t_inver %>%
  pivot_longer(-watershed, names_to = "Taxon", values_to = "Count") %>%
  group_by(Taxon) %>%
  summarise(`Watershed Count` = sum(Count > 0, na.rm = TRUE)) %>%
  ungroup()

# Step 3: Join and finalize
t_inver_summary <- macro_ref_clean %>%
  left_join(t_inver_long, by = "Taxon") %>%
  mutate(
    Method = "Traditional",
    `Taxonomic Group` = "Invertebrates"
  ) %>%
  select(Method, Order, Family, Genus, Species, `Watershed Count`, `Taxonomic Group`)

# -----------------------------
# COMBINE ALL SUMMARIES
# -----------------------------
combined_summary <- bind_rows(
  t_inver_summary,
  t_verteb_summary,
  e_inverteb_summary,
  e_verteb_summary
)

# -----------------------------
# WRITE OUTPUT TO EXCEL
# -----------------------------
write_xlsx(combined_summary, "combined_taxonomic_summary.xlsx")
