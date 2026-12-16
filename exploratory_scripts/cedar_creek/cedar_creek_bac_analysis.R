# Cedar Creek BAC | Biodiv-mediator group
# Exploratory community and functional group analysis
# Data: EDI knb-lter-cdr.386.8 (David Tilman; CC BY 4.0)
# DOI: 10.6073/pasta/214b327bc6fc0a240ec705b339e6dd83
# Status: preliminary; no statistical or causal inference.
# Run from the project folder containing the two input files below.
# Requires tidyverse (dplyr >= 1.1.0) and lubridate.

# 01. Setup and input files ----------------------------------------------------
library(tidyverse)
library(lubridate)

raw_path <- "e249_Plant aboveground biomass data.txt"
lookup_path <- "cedar_creek_functional_groups_draft.csv"

# Keep these paths relative to the project folder when sharing on GitHub.
if (!file.exists(raw_path) || !file.exists(lookup_path)) {
  stop("Input files not found. Set the working directory to the project folder ",
       "containing the original TXT and completed functional group draft CSV.")
}

dir.create("data_processed", showWarnings = FALSE)
dir.create("figures", showWarnings = FALSE)
dir.create("figures_functional_groups", showWarnings = FALSE)

sample_keys <- c("year", "sampling_period", "plot_id", "heat_treatment")
fg_keys <- c(sample_keys, "functional_group")
treatment_levels <- c("Control", "Low", "High")
treatment_colors <- c(Control = "#F8766D", Low = "#619CFF", High = "#00BA38")

raw <- read_tsv(raw_path, show_col_types = FALSE)
stopifnot(all(c("Year", "Sample Date", "Plot", "Heat Treatment",
                "Species", "Mass (g/m2)") %in% names(raw)))

# 02. Standardize and classify the original records ---------------------------
bac <- raw %>%
  transmute(
    year = Year,
    sample_date = mdy_hm(`Sample Date`),
    plot_id = as.character(Plot),
    heat_treatment = str_to_title(str_trim(`Heat Treatment`)),
    species = str_trim(Species),
    biomass_g_m2 = as.numeric(`Mass (g/m2)`)
  ) %>%
  mutate(month = month(sample_date))

stopifnot(!anyNA(bac), all(is.finite(bac$biomass_g_m2)),
          all(bac$biomass_g_m2 >= 0),
          all(bac$heat_treatment %in% treatment_levels),
          all(bac$month %in% c(6, 7, 8)))
print(bac %>% count(year, month))
print(bac %>% count(heat_treatment))

# July and August 2010 are provisionally treated as one late-season campaign.
# Preserve the original taxonomic labels and sample dates.
bac_clean <- bac %>%
  mutate(
    species_original = species,
    species_clean = str_to_lower(str_squish(species)),
    species_clean = recode(species_clean,
      "carex sp" = "carex sp.",
      "petalostemum purpurem" = "petalostemum purpureum"),
    sampling_period = case_when(
      month == 6 ~ "Early season",
      month %in% c(7, 8) ~ "Late season"
    ),
    biomass_category = case_when(
      species_clean == "miscellaneous litter" ~ "Litter",
      species_clean == "unsorted biomass" ~ "Unsorted biomass",
      species_clean %in% c("miscellaneous forb", "miscellaneous grasses",
                           "miscellaneous grass") ~ "Unidentified vascular plant",
      species_clean %in% c("mosses", "mosses & lichens") ~ "Mosses and lichens",
      species_clean == "fungi" ~ "Fungi",
      species_clean %in% c("miscellaneous sp.", "lupinus perennis mid") ~ "Needs review",
      TRUE ~ "Vascular plant taxon"
    )
  )

# Inspect repeated and ambiguous records before applying provisional decisions.
duplicates_clean <- bac_clean %>%
  group_by(across(all_of(c(sample_keys, "species_clean")))) %>%
  filter(n() > 1) %>%
  ungroup()
print(duplicates_clean, n = Inf, width = Inf)
print(bac_clean %>% filter(biomass_category == "Needs review"), width = Inf)

# Provisional taxonomic decisions; confirm with the data provider.
# "mid" is treated as an annotation, and miscellaneous sp. as unidentified plant.
# Remove exact duplicate copies only; retain unequal unsorted biomass records.
bac_final <- bac_clean %>%
  mutate(
    species_clean = recode(species_clean,
                           "lupinus perennis mid" = "lupinus perennis"),
    biomass_category = case_when(
      species_clean == "lupinus perennis" ~ "Vascular plant taxon",
      species_clean == "miscellaneous sp." ~ "Unidentified vascular plant",
      TRUE ~ biomass_category
    )
  ) %>%
  distinct()

print(tibble(original_records = nrow(bac_clean),
             final_records = nrow(bac_final),
             removed_records = nrow(bac_clean) - nrow(bac_final)))
print(bac_final %>% count(biomass_category))
print(bac_final %>% distinct(across(all_of(sample_keys))) %>%
        count(year, sampling_period, heat_treatment), n = Inf)

# 03. Community-level biodiversity -------------------------------------------
# Genus-level labels are treated as operational taxa; synonym review is pending.
# Richness counts taxa with positive biomass; Shannon is biomass-weighted.
species_biomass <- bac_final %>%
  filter(biomass_category == "Vascular plant taxon", biomass_g_m2 > 0) %>%
  group_by(across(all_of(c(sample_keys, "species_clean")))) %>%
  summarise(species_biomass_g_m2 = sum(biomass_g_m2), .groups = "drop") %>%
  group_by(across(all_of(sample_keys))) %>%
  mutate(relative_biomass = species_biomass_g_m2 / sum(species_biomass_g_m2)) %>%
  ungroup()

diversity_metrics <- species_biomass %>%
  group_by(across(all_of(sample_keys))) %>%
  summarise(
    observed_richness = n(),
    shannon = -sum(relative_biomass * log(relative_biomass)),
    dominance = max(relative_biomass),
    identified_biomass_g_m2 = sum(species_biomass_g_m2),
    .groups = "drop"
  ) %>%
  mutate(evenness = if_else(observed_richness > 1,
                            shannon / log(observed_richness), NA_real_))

# 04. Community-level biomass and sample completeness ------------------------
# Candidate biomass excludes litter, fungi, mosses and lichens.
# Unsorted biomass is included provisionally; its composition needs confirmation.
biomass_metrics <- bac_final %>%
  group_by(across(all_of(sample_keys))) %>%
  summarise(
    vascular_biomass_g_m2 = sum(biomass_g_m2[biomass_category == "Vascular plant taxon"]),
    unsorted_biomass_g_m2 = sum(biomass_g_m2[biomass_category == "Unsorted biomass"]),
    unidentified_biomass_g_m2 = sum(biomass_g_m2[biomass_category == "Unidentified vascular plant"]),
    litter_g_m2 = sum(biomass_g_m2[biomass_category == "Litter"]),
    moss_lichen_biomass_g_m2 = sum(biomass_g_m2[biomass_category == "Mosses and lichens"]),
    fungi_biomass_g_m2 = sum(biomass_g_m2[biomass_category == "Fungi"]),
    .groups = "drop"
  ) %>%
  mutate(
    total_biomass_candidate_g_m2 = vascular_biomass_g_m2 +
      unsorted_biomass_g_m2 + unidentified_biomass_g_m2,
    diversity_complete = unsorted_biomass_g_m2 == 0 &
      unidentified_biomass_g_m2 == 0
  )

# Community metrics are retained for partially identified samples, but flagged.
# The functional-group analysis below uses a stricter complete-sample rule.
bac_metrics <- biomass_metrics %>%
  left_join(diversity_metrics, by = sample_keys, relationship = "one-to-one") %>%
  mutate(
    subplot_id = paste(plot_id, heat_treatment, sep = "_"),
    observed_richness = if_else(unsorted_biomass_g_m2 > 0, NA_integer_, observed_richness),
    across(c(shannon, evenness, dominance),
           ~ if_else(unsorted_biomass_g_m2 > 0, NA_real_, .x)),
    heat_treatment = factor(heat_treatment, levels = treatment_levels)
  ) %>%
  arrange(year, sampling_period, plot_id, heat_treatment)

bac_late <- bac_metrics %>% filter(sampling_period == "Late season")
bac_early <- bac_metrics %>% filter(sampling_period == "Early season")

# 05. Community-level quality control and visualization -----------------------
print(bac_metrics %>% summarise(
  total_samples = n(),
  complete_samples = sum(diversity_complete),
  incomplete_samples = sum(!diversity_complete),
  missing_richness = sum(is.na(observed_richness)),
  missing_shannon = sum(is.na(shannon)),
  missing_evenness = sum(is.na(evenness)),
  missing_dominance = sum(is.na(dominance)),
  samples_with_unsorted = sum(unsorted_biomass_g_m2 > 0),
  samples_with_unidentified = sum(unidentified_biomass_g_m2 > 0),
  samples_with_both = sum(unsorted_biomass_g_m2 > 0 & unidentified_biomass_g_m2 > 0),
  unique_plots = n_distinct(plot_id),
  unique_subplots = n_distinct(subplot_id)
), width = Inf)
stopifnot(!anyNA(bac_metrics$total_biomass_candidate_g_m2),
          all(bac_metrics$total_biomass_candidate_g_m2 > 0),
          all(bac_metrics$shannon >= -1e-8, na.rm = TRUE),
          all(bac_metrics$evenness >= -1e-8 & bac_metrics$evenness <= 1 + 1e-8, na.rm = TRUE),
          all(bac_metrics$dominance >= 0 & bac_metrics$dominance <= 1 + 1e-8, na.rm = TRUE))

# Identify taxa in single-taxon samples (not necessarily planted monocultures).
single_taxon_samples <- bac_metrics %>%
  filter(observed_richness == 1) %>%
  mutate(heat_treatment = as.character(heat_treatment)) %>%
  select(all_of(sample_keys), observed_richness, diversity_complete)

single_taxon_taxa <- species_biomass %>%
  inner_join(single_taxon_samples, by = sample_keys) %>%
  select(all_of(sample_keys), species_clean, species_biomass_g_m2,
         relative_biomass, diversity_complete) %>%
  arrange(year, plot_id, heat_treatment)
print(single_taxon_taxa, n = Inf, width = Inf)

community_labels <- c(
  observed_richness = "Observed richness",
  shannon = "Shannon diversity",
  evenness = "Pielou's evenness",
  dominance = "Dominance",
  total_biomass_candidate_g_m2 = "Candidate biomass (g/m2)"
)

bac_long <- bac_late %>%
  select(year, plot_id, heat_treatment, all_of(names(community_labels))) %>%
  pivot_longer(all_of(names(community_labels)), names_to = "metric", values_to = "value") %>%
  mutate(metric = factor(metric, levels = names(community_labels),
                         labels = unname(community_labels)))

p_community <- ggplot(bac_long, aes(factor(year), value, fill = heat_treatment)) +
  geom_boxplot(outlier.alpha = 0.3, na.rm = TRUE) +
  facet_wrap(~metric, scales = "free_y", ncol = 2) +
  scale_fill_manual(values = treatment_colors) +
  labs(title = "Plant biodiversity and biomass under warming",
       subtitle = "Cedar Creek BAC experiment: Late-season sampling",
       x = "Year", y = NULL, fill = "Heat treatment") +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = "bottom", strip.text = element_text(face = "bold"))

# 06. Join the draft functional-group lookup -----------------------------------
# This input is the completed draft CSV, not the empty species template.
# Classification remains preliminary and requires botanical verification.
functional_group_lookup <- read_csv(lookup_path, show_col_types = FALSE)
stopifnot(all(c("species_clean", "functional_group") %in% names(functional_group_lookup)),
          !anyNA(functional_group_lookup$species_clean),
          !anyNA(functional_group_lookup$functional_group),
          !anyDuplicated(functional_group_lookup$species_clean),
          setequal(unique(species_biomass$species_clean), functional_group_lookup$species_clean))
print(functional_group_lookup %>% count(functional_group, sort = TRUE))

species_biomass_fg <- species_biomass %>%
  left_join(functional_group_lookup, by = "species_clean", relationship = "many-to-one") %>%
  group_by(across(all_of(fg_keys))) %>%
  mutate(relative_biomass_fg = species_biomass_g_m2 / sum(species_biomass_g_m2)) %>%
  ungroup()

stopifnot(nrow(species_biomass_fg) == nrow(species_biomass),
          !anyNA(species_biomass_fg$functional_group))
print(species_biomass_fg %>% group_by(functional_group) %>%
        summarise(n_taxa = n_distinct(species_clean), n_records = n(), .groups = "drop"))

fg_check <- species_biomass_fg %>%
  group_by(across(all_of(fg_keys))) %>%
  summarise(sum_relative_biomass = sum(relative_biomass_fg), .groups = "drop")
stopifnot(all(abs(fg_check$sum_relative_biomass - 1) <= 1e-8))

# 07. Functional-group richness, diversity and biomass ------------------------
fg_metrics <- species_biomass_fg %>%
  group_by(across(all_of(fg_keys))) %>%
  summarise(
    observed_richness = n_distinct(species_clean),
    shannon = -sum(relative_biomass_fg * log(relative_biomass_fg)),
    dominance = max(relative_biomass_fg),
    biomass_fg_g_m2 = sum(species_biomass_g_m2),
    .groups = "drop"
  ) %>%
  mutate(evenness = if_else(observed_richness > 1,
                            shannon / log(observed_richness), NA_real_))

# Complete all sample x functional-group combinations before filling zeros.
# Preserve partial observations in fg_complete for sensitivity analyses.
fg_complete <- bac_metrics %>%
  select(all_of(sample_keys), subplot_id, diversity_complete,
         unsorted_biomass_g_m2, unidentified_biomass_g_m2,
         total_biomass_candidate_g_m2) %>%
  mutate(heat_treatment = as.character(heat_treatment)) %>%
  crossing(functional_group = sort(unique(functional_group_lookup$functional_group))) %>%
  left_join(fg_metrics, by = fg_keys, relationship = "one-to-one") %>%
  mutate(fg_status = case_when(
    !diversity_complete ~ "Incomplete",
    !is.na(biomass_fg_g_m2) ~ "Present",
    TRUE ~ "Absent"
  ))

# Conservative rule: all group metrics are NA in incomplete samples.
# In complete samples, an unrecorded group has zero richness and biomass;
# Shannon, dominance and evenness are undefined for absent groups.
# Evenness is also undefined for a single taxon.
fg_analysis <- fg_complete %>%
  mutate(
    observed_richness = case_when(
      fg_status == "Incomplete" ~ NA_integer_,
      fg_status == "Absent" ~ 0L,
      TRUE ~ observed_richness
    ),
    biomass_fg_g_m2 = case_when(
      fg_status == "Incomplete" ~ NA_real_,
      fg_status == "Absent" ~ 0,
      TRUE ~ biomass_fg_g_m2
    ),
    across(c(shannon, evenness, dominance),
           ~ if_else(fg_status == "Present", .x, NA_real_)),
    fg_biomass_contribution = if_else(
      diversity_complete & total_biomass_candidate_g_m2 > 0,
      100 * biomass_fg_g_m2 / total_biomass_candidate_g_m2,
      NA_real_
    )
  )

# 08. Functional-group quality control ----------------------------------------
stopifnot(nrow(fg_complete) == nrow(bac_metrics) *
            n_distinct(functional_group_lookup$functional_group))
print(fg_analysis %>% count(functional_group, fg_status) %>%
        pivot_wider(names_from = fg_status, values_from = n, values_fill = 0))
print(fg_analysis %>% group_by(fg_status) %>%
        summarise(n = n(),
                  zero_richness = sum(observed_richness == 0, na.rm = TRUE),
                  zero_biomass = sum(biomass_fg_g_m2 == 0, na.rm = TRUE),
                  missing_richness = sum(is.na(observed_richness)),
                  missing_biomass = sum(is.na(biomass_fg_g_m2)),
                  missing_shannon = sum(is.na(shannon)), .groups = "drop"), width = Inf)

fg_contribution_check <- fg_analysis %>%
  filter(diversity_complete) %>%
  group_by(across(all_of(sample_keys))) %>%
  summarise(total_contribution = sum(fg_biomass_contribution), .groups = "drop")
stopifnot(all(abs(fg_contribution_check$total_contribution - 100) <= 1e-6))
print(fg_contribution_check %>% summarise(
  total_samples = n(), minimum = min(total_contribution),
  maximum = max(total_contribution),
  invalid_samples = sum(abs(total_contribution - 100) > 1e-6)))

# 09. Functional-group visualization ------------------------------------------
fg_late <- fg_analysis %>%
  filter(sampling_period == "Late season") %>%
  mutate(heat_treatment = factor(heat_treatment, levels = treatment_levels))
fg_early <- fg_analysis %>% filter(sampling_period == "Early season")

# Plot five common groups; retain all seven in the data and denominator.
main_groups <- c("C3 grasses", "C4 grasses", "Legumes", "Non-legume forbs", "Sedges")
fg_plot_data <- fg_late %>%
  filter(functional_group %in% main_groups) %>%
  mutate(functional_group = factor(functional_group, levels = main_groups))

p_fg_richness <- ggplot(fg_plot_data,
                       aes(factor(year), observed_richness, fill = heat_treatment)) +
  geom_boxplot(outlier.size = 0.6, na.rm = TRUE) +
  facet_wrap(~functional_group, ncol = 2, scales = "free_y") +
  scale_fill_manual(values = treatment_colors) +
  labs(title = "Plant richness by functional group",
       subtitle = "Cedar Creek BAC experiment – Late season",
       x = "Year", y = "Observed richness", fill = "Warming treatment") +
  theme_bw(base_size = 12) +
  theme(legend.position = "bottom", axis.text.x = element_text(angle = 45, hjust = 1),
        strip.text = element_text(face = "bold"), panel.grid.minor = element_blank())

p_fg_shannon <- p_fg_richness + aes(y = shannon) +
  labs(title = "Shannon diversity by functional group", y = "Shannon diversity")
p_fg_evenness <- p_fg_richness + aes(y = evenness) +
  facet_wrap(~functional_group, ncol = 2, scales = "fixed") +
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25)) +
  labs(title = "Pielou's evenness by functional group", y = "Pielou's evenness")
p_fg_dominance <- p_fg_richness + aes(y = dominance) +
  facet_wrap(~functional_group, ncol = 2, scales = "fixed") +
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25)) +
  labs(title = "Berger-Parker dominance by functional group", y = "Berger-Parker dominance")
p_fg_biomass <- p_fg_richness + aes(y = biomass_fg_g_m2) +
  labs(title = "Aboveground biomass by functional group",
       y = expression("Biomass (g/" * m^2 * ")"))
# Use coordinate limits here to avoid dropping values due to floating-point rounding.
p_fg_contribution <- p_fg_richness + aes(y = fg_biomass_contribution) +
  facet_wrap(~functional_group, ncol = 2, scales = "fixed") +
  scale_y_continuous(breaks = seq(0, 100, 25)) +
  coord_cartesian(ylim = c(0, 100)) +
  labs(title = "Relative biomass contribution by functional group",
       y = "Contribution to community biomass (%)")

# 10. Export final exploratory datasets and figures --------------------------
# Existing output files with the same names will be overwritten.
write_csv(bac_metrics, "data_processed/cedar_creek_bac_metrics.csv")
write_csv(bac_late, "data_processed/cedar_creek_bac_late_season.csv")
write_csv(bac_early, "data_processed/cedar_creek_bac_early_season.csv")
write_csv(fg_analysis, "data_processed/cedar_creek_fg_metrics.csv")
write_csv(fg_late, "data_processed/cedar_creek_fg_late_season.csv")
write_csv(fg_early, "data_processed/cedar_creek_fg_early_season.csv")

ggsave("figures/cedar_creek_biodiversity_biomass.png", plot = p_community,
       width = 12, height = 10, dpi = 300, bg = "white")
fg_figures <- list(richness = p_fg_richness, shannon = p_fg_shannon,
                   evenness = p_fg_evenness, dominance = p_fg_dominance,
                   biomass = p_fg_biomass, biomass_contribution = p_fg_contribution)
for (metric in names(fg_figures)) {
  ggsave(file.path("figures_functional_groups", paste0("cedar_creek_fg_", metric, ".png")),
         plot = fg_figures[[metric]], width = 12, height = 8,
         units = "in", dpi = 300, bg = "white")
}

# Expected dimensions for the current draft classification and data revision:
# Community: 1140 x 18 (late 912, early 228).
# Functional groups: 7980 x 17 (late 6384, early 1596).
print(list(community = dim(bac_metrics), community_late = dim(bac_late),
           community_early = dim(bac_early), functional_groups = dim(fg_analysis),
           fg_late = dim(fg_late), fg_early = dim(fg_early)))
print(list.files("data_processed"))
print(list.files("figures_functional_groups"))

# Next steps: verify lookup assignments and planted richness; confirm sampling
# periods, treatment dates and biomass categories; account for repeated measures;
# assess mediation assumptions and plant/microbial sample compatibility.
dim(bac_metrics)
dim(fg_analysis)
dim(fg_late)
dim(fg_early)

list.files("data_processed")
list.files("figures_functional_groups")

fg_analysis %>%
  count(fg_status)

bac_metrics %>%
  count(diversity_complete)

list.files("figures")
