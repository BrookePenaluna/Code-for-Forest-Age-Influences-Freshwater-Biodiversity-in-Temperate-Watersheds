library(rgbif)
library(dplyr)
library(purrr)
library(tibble)
library(readxl)
library(tidyr)
library(stringr)

# Loading the data
# Use na = c("NA", "") to treat "NA" and empty strings as missing values
raw_data <- read_excel("FinalAqBioStg0_deduplicated_20241010.xlsx", na = c("NA", ""))
data <- filter(raw_data, Project == "CoastalBiodiv")

# Optionally convert categorical columns to factors
data <- data %>%
  mutate(
    Species = as.factor(Species),
    Genus = as.factor(Genus),
    Superkingdom = as.factor(Superkingdom),
    Phylum = as.factor(Phylum),
    Class = as.factor(Class)
  )

# Define taxa to exclude (case-insensitive)
exclude_taxa <- c("taurus", "canadensis", "sapiens", "californicus", "nevadensis", "sample", "rufa", "Phytophthora")

# Step 1: Subset rows where taxa are identified to species level
# Conditions:
# - Species is not NA or empty
# - Genus is not NA or empty
# - Species does not contain numbers
# - Neither Genus nor Species contains excluded taxa
# - Superkingdom is Eukaryota (excludes bacteria)
species_level <- data %>%
  filter(
    !is.na(Species),
    Species != "",
    !is.na(Genus),
    Genus != "",
    !grepl("[0-9]", Species),
    !grepl(paste(exclude_taxa, collapse = "|"), Genus, ignore.case = TRUE),
    !grepl(paste(exclude_taxa, collapse = "|"), Species, ignore.case = TRUE),
    Superkingdom == "Eukaryota")

# Step 2: Get genera that have species identified
genera_with_species <- unique(species_level$Genus)

# Step 3: Subset rows identified to genus level
# Conditions:
# - Species is NA or empty
# - Genus is not NA or empty
# - Genus is not in genera_with_species
# - Genus does not contain excluded taxa
# - Superkingdom is Eukaryota
genus_level <- data %>%
  filter(
    is.na(Species) | trimws(Species) == "",
    !is.na(Genus),
    trimws(Genus) != "",
    !(Genus %in% genera_with_species),
    !grepl(paste(exclude_taxa, collapse = "|"), Genus, ignore.case = TRUE),
    Superkingdom == "Eukaryota"
  )


# Combine the two subsets
final_subset <- rbind(species_level, genus_level)

# Optionally, write the result to a new CSV file
write.csv(final_subset, "temp/filtered_taxa.csv", row.names = FALSE)

# Step 1: Get unique species and genera
unique_species <- species_level %>%
  mutate(Species = as.character(Species)) %>%  # Convert Species to character
  filter(!is.na(Species)) %>%
  distinct(Species) %>%
  pull()

unique_genera <- genus_level %>%
  mutate(Genus = as.character(Genus)) %>%  # Convert Genus to character
  filter(!is.na(Genus)) %>%
  distinct(Genus) %>%
  pull()



# Step 2: Functions to check GBIF for Oregon presence

check_species_in_oregon <- function(sp_name) {
  tryCatch({
    res <- occ_search(
      scientificName = sp_name,
      country = "US",
      stateProvince = "Oregon",
      limit = 1
    )
    reported <- if (!is.null(res$data) && nrow(res$data) > 0) "Yes" else "No"
    tibble(Species = sp_name, reported = reported)
  }, error = function(e) tibble(Species = sp_name, reported = "No"))
}

check_genus_in_oregon <- function(genus_name) {
  key <- tryCatch(name_backbone(name = genus_name, rank = "genus")$usageKey, error = function(e) NA)
  if (is.na(key)) return(tibble(Genus = genus_name, reported = "No"))
  
  count <- tryCatch(occ_count(taxonKey = key, country = "US", stateProvince = "Oregon"), error = function(e) NA)
  reported <- if (!is.na(count) && count > 0) "Yes" else "No"
  tibble(Genus = genus_name, reported = reported)
}

# Step 3: Apply to unique entries only
species_report <- map_dfr(unique_species, check_species_in_oregon)
genus_report   <- map_dfr(unique_genera, check_genus_in_oregon)

# Step 4: Merge results back into full data
final_with_report <- final_subset %>%
  left_join(species_report, by = "Species") %>%
  mutate(reported = ifelse(is.na(reported), NA, reported)) %>%
  left_join(genus_report, by = "Genus", suffix = c("", "_genus")) %>%
  mutate(
    reported = case_when(
      !is.na(Species) ~ reported,                     # Use species-level match if available
      is.na(Species) & !is.na(reported_genus) ~ reported_genus,
      TRUE ~ "No"
    )
  ) %>%
  select(-reported_genus)



final_with_report <- final_with_report %>%
  mutate(group = ifelse(Phylum == "Chordata", "vertebrate", "invertebrate"))


# Vertebrates reported from Oregon
vertebrates_reported <- final_with_report %>%
  filter(group == "vertebrate", reported == "Yes") %>%
  distinct(Species, Genus)
print(vertebrates_reported, n = Inf)
cat("Total vertebrates reported from Oregon:", nrow(vertebrates_reported), "\n")


# Vertebrates NOT reported from Oregon
vertebrates_not_reported <- final_with_report %>%
  filter(group == "vertebrate", reported == "No") %>%
  distinct(Species, Genus)
print(vertebrates_not_reported, n = Inf)
cat("Total vertebrates NOT reported from Oregon:", nrow(vertebrates_not_reported), "\n")


# Invertebrates reported from Oregon
inverts_reported <- final_with_report %>%
  filter(group == "invertebrate", reported == "Yes") %>%
  distinct(Species, Genus)
print(inverts_reported, n = Inf)
cat("Total invertebrates reported from Oregon:", nrow(inverts_reported), "\n")

# Invertebrates NOT reported from Oregon
inverts_not_reported <- final_with_report %>%
  filter(group == "invertebrate", reported == "No") %>%
  distinct(Species, Genus)
print(inverts_not_reported, n = Inf)
cat("Total invertebrates NOT reported from Oregon:", nrow(inverts_not_reported), "\n")




# Vertebrates reported from Oregon (full rows)
vertebrates_reported_df <- final_with_report %>%
  filter(group == "vertebrate", reported == "Yes")
print(vertebrates_reported_df, n = Inf)
cat("Total vertebrates reported from Oregon:", nrow(vertebrates_reported_df), "\n")



# Invertebrates reported from Oregon (full rows)
inverts_reported_df <- final_with_report %>%
  filter(group == "invertebrate", reported == "Yes")
print(inverts_reported_df, n = Inf)
cat("Total invertebrates reported from Oregon:", nrow(inverts_reported_df), "\n")



##############################################################
############# e_vertebrates ####################################
# Summarize depth for each species (columns) by watershed (rows) across primer x replicate
##############################################################

# Step 1: Add watershed info
data_with_watershed <- vertebrates_reported_df %>%
  mutate(
    watershed = substr(sample, 1, 3),
    watershed_num = as.numeric(str_extract(watershed, "\\d+"))
  )

# Step 2: Species-level summary (no changes here)
species_summary <- data_with_watershed %>%
  filter(!is.na(Species), Species != "") %>%
  group_by(watershed, watershed_num, Taxon = Species, primer, Replicate) %>%
  summarize(total_depth = sum(Depth, na.rm = TRUE), .groups = "drop") %>%
  group_by(watershed, watershed_num, Taxon) %>%
  summarize(total_species_depth = sum(total_depth, na.rm = TRUE), .groups = "drop")

# Step 3: Genus-level summary — label genus names with "Genus_"
genus_summary <- data_with_watershed %>%
  filter((is.na(Species) | Species == ""), !is.na(Genus), Genus != "") %>%
  mutate(Genus = paste0("Genus_", Genus)) %>%
  group_by(watershed, watershed_num, Taxon = Genus, primer, Replicate) %>%
  summarize(total_depth = sum(Depth, na.rm = TRUE), .groups = "drop") %>%
  group_by(watershed, watershed_num, Taxon) %>%
  summarize(total_species_depth = sum(total_depth, na.rm = TRUE), .groups = "drop")

# Step 4: Combine and pivot
summary_depth_vertebrates <- bind_rows(species_summary, genus_summary) %>%
  arrange(watershed_num) %>%
  select(-watershed_num) %>%
  pivot_wider(
    names_from = Taxon,
    values_from = total_species_depth,
    values_fill = 0
  )

# Step 5: View and export
View(summary_depth_vertebrates)
write.csv(summary_depth_vertebrates, "e_verteb_counts.csv", row.names = FALSE)


##############################################################
############# e_invertebrates ####################################
# Summarize depth for each species (columns) by watershed (rows) across primer x replicate
##############################################################

# Step 1: Add watershed info
data_with_watershed <- inverts_reported_df %>%
  mutate(
    watershed = substr(sample, 1, 3),
    watershed_num = as.numeric(str_extract(watershed, "\\d+"))
  )

# Step 2: Species-level summary (no changes here)
species_summary <- data_with_watershed %>%
  filter(!is.na(Species), Species != "") %>%
  group_by(watershed, watershed_num, Taxon = Species, primer, Replicate) %>%
  summarize(total_depth = sum(Depth, na.rm = TRUE), .groups = "drop") %>%
  group_by(watershed, watershed_num, Taxon) %>%
  summarize(total_species_depth = sum(total_depth, na.rm = TRUE), .groups = "drop")

# Step 3: Genus-level summary — label genus names with "Genus_"
genus_summary <- data_with_watershed %>%
  filter((is.na(Species) | Species == ""), !is.na(Genus), Genus != "") %>%
  mutate(Genus = paste0("Genus_", Genus)) %>%
  group_by(watershed, watershed_num, Taxon = Genus, primer, Replicate) %>%
  summarize(total_depth = sum(Depth, na.rm = TRUE), .groups = "drop") %>%
  group_by(watershed, watershed_num, Taxon) %>%
  summarize(total_species_depth = sum(total_depth, na.rm = TRUE), .groups = "drop")

# Step 4: Combine and pivot
summary_depth_invertebrates <- bind_rows(species_summary, genus_summary) %>%
  arrange(watershed_num) %>%
  select(-watershed_num) %>%
  pivot_wider(
    names_from = Taxon,
    values_from = total_species_depth,
    values_fill = 0
  )

# Step 5: View and export
View(summary_depth_invertebrates)
write.csv(summary_depth_invertebrates, "e_inverteb_counts.csv", row.names = FALSE)
