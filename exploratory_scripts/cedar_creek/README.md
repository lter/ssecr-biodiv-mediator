# Cedar Creek BAC_Plant biodiversity and ecosystem functioning

## Project overview

This exploratory workflow contributes to the Biodiv-Mediator group's project, *Biodiversity as a Mediator of Global Change Effects on Ecosystem Functioning*. We investigate how experimental warming affects observed plant diversity, plant functional-group composition, and aboveground biomass. We also explore whether changes in plant diversity could help explain warming effects on ecosystem functioning and whether these relationships differ among functional groups.

**Status:** Exploratory data processing and visualization completed; functional-group assignments, experimental metadata, statistical models, and causal mediation assumptions remain under review.

## Data source

- Site: Cedar Creek Ecosystem Science Reserve, Minnesota, USA.
- Experiment: Biodiversity and Climate (BAC, e249), using plots from Biodiversity II (e120).
- Dataset: Plant aboveground biomass data: BAC: Biodiversity and Climate.
- Creator: David Tilman.
- EDI package: `knb-lter-cdr.386.8`.
- [Dataset metadata](https://portal.edirepository.org/nis/mapbrowse?packageid=knb-lter-cdr.386.8)
- [Original data file](https://pasta.lternet.edu/package/data/eml/knb-lter-cdr/386/8/34db2945b271c1a142d73fec2e298917)
- [Dataset DOI](https://doi.org/10.6073/pasta/214b327bc6fc0a240ec705b339e6dd83)
- License: [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Credit the original dataset and indicate modifications when redistributing processed data.

## Experimental design

BAC uses a factorial split-plot design. Planted species richness is assigned at the main-plot level, with three warming subplots nested within each main plot.

| Planted richness | Main plots |
| --- | ---: |
| 1 | 14 |
| 4 | 9 |
| 16 | 9 |
| 32 | 6 |
| Total | 38 |

| Warming treatment | Equipment | Approximate soil warming in pre-experiment bare-ground trials |
| --- | --- | --- |
| Control | Metal shade | Reference |
| Low | 600 W infrared lamp | +1.5 °C |
| High | 1200 W infrared lamp | +3 °C |

The experimental design includes 114 subplots. The temperature increments are trial estimates, not measured warming for each subplot and year. Lamps operate from March to November. The planted community includes C3 grasses, C4 grasses, legumes, and non-legume forbs; diversity is maintained by weeding, and plots are burned annually. Aboveground biomass is clipped, sorted by taxon, dried, and weighed.

## Original data structure

The tab-delimited file `e249_Plant aboveground biomass data.txt` contains 11,864 records and six columns: `Year`, `Sample Date`, `Plot`, `Heat Treatment`, `Species`, and `Mass (g/m2)`.

The data cover 2007 and 2009–2015 (no 2008 records). June samples are classified as early season (2012 and 2013), and July/August samples as late season. July and August 2010 are provisionally treated as a single late-season campaign. The workflow retains original dates in row-level R objects. Early- and late-season biomass are not summed.

## Folder structure and inputs

The following is the current local analysis structure; its placement within the shared repository will be coordinated with the group.

```text
Cedar Creek analysis/
├── README.md
├── cedar_creek_bac_analysis.R
├── e249_Plant aboveground biomass data.txt
├── cedar_creek_functional_groups_draft.csv
├── data_processed/
├── figures/
└── figures_functional_groups/
```

- `data_processed/`: Contains community-level and functional-group-level datasets for all campaigns and for early and late seasons separately.
- `figures/`: Contains the community-level exploratory figure.
- `figures_functional_groups/`: Contains exploratory figures for plant functional groups.

The original TXT file and the completed draft functional-group lookup CSV are inputs. The R script generates all three output folders and their contents automatically.

## Data cleaning and processing

1. Import the tab-delimited data and parse sampling dates; standardize warming treatment labels and taxonomic capitalization and whitespace.
2. Correct `carex sp` to `carex sp.` and `petalostemum purpurem` to `petalostemum purpureum`.
3. Classify records as vascular plant taxa, unidentified vascular plant biomass, unsorted biomass, litter, mosses/lichens, fungi, or records requiring review.
4. Provisionally map `lupinus perennis mid` to `lupinus perennis` and classify `miscellaneous sp.` as unidentified vascular plant biomass.
5. Provisionally remove two exact duplicate records (Cyperus sp., 2009, plot 230, Control; Panicum oligosanthes, 2013, plot 105, Control). Retain the two unequal unsorted biomass records from plot 268 in 2007.
6. Aggregate positive identified vascular plant biomass by taxon within each year × sampling period × plot × warming treatment combination. Genus-level labels are treated as operational taxa; synonym reconciliation remains pending.
7. Calculate community-level metrics, join the functional-group lookup, calculate within-group metrics, complete the sample-by-group grid, perform quality control, and export results.

## Community-level metrics

| Variable | Definition |
| --- | --- |
| `subplot_id` | Plot ID combined with warming treatment |
| `observed_richness` | Number of identified vascular plant taxa with positive biomass |
| `shannon` | Shannon diversity: −Σ pᵢ ln(pᵢ), where pᵢ is relative identified taxon biomass |
| `evenness` | Pielou's evenness: Shannon / ln(richness); undefined for a single taxon |
| `dominance` | Berger–Parker dominance: maximum relative identified taxon biomass |
| `total_biomass_candidate_g_m2` | Identified vascular plant + unidentified vascular plant + unsorted biomass (g/m²) |
| `diversity_complete` | TRUE when neither unsorted nor unidentified vascular plant biomass is positive |

Litter, fungi, mosses and lichens are excluded from candidate biomass. Community diversity metrics are set to NA when positive unsorted biomass is present. Metrics calculated from partially identified samples without positive unsorted biomass are retained but flagged. The completeness flag is operational and does not guarantee species-level identification. Candidate biomass remains provisional until the meaning of unsorted biomass is confirmed; it is not a direct measurement of productivity rate.

## Functional-group classification and metrics

The draft lookup assigns the 105 operational vascular plant taxa observed with positive biomass to seven categories. These categories extend beyond the four groups used in the original planting design.

| Functional group | Taxa in draft lookup |
| --- | ---: |
| C3 grasses | 14 |
| C4 grasses | 16 |
| Legumes | 12 |
| Non-legume forbs | 55 |
| Sedges | 3 |
| Woody plants | 4 |
| Other vascular plants | 1 |
| Total | 105 |

The lookup is joined to the species-level biomass table using `species_clean`. The join retains all 11,060 positive taxon-level aggregated records without unclassified records. These checks establish mapping coverage, not botanical accuracy. Taxonomic identities and functional-group assignments require verification against authoritative botanical sources before final inference.

For each sample × functional group, richness, Shannon diversity, Pielou's evenness, and Berger–Parker dominance are calculated using taxa within that group. Biomass proportions used in diversity indices are calculated relative to the identified biomass **within that group**, not the entire plant community.

Additional variables:

| Variable | Definition |
| --- | --- |
| `functional_group` | Draft functional-group assignment |
| `biomass_fg_g_m2` | Summed identified biomass of taxa in the group (g/m²) |
| `fg_biomass_contribution` | 100 × group biomass / total candidate community biomass, for complete samples |
| `fg_status` | Present, Absent, or Incomplete |

### Handling absence and incomplete observations

All seven groups are represented in every sample. The following conservative rules distinguish observed absence from missing information:

| Status | Richness and group biomass | Shannon and dominance | Evenness |
| --- | --- | --- | --- |
| Present (complete sample) | Calculated | Calculated | Calculated for richness > 1; otherwise NA |
| Absent (complete sample with no positive group biomass) | 0 | NA | NA |
| Incomplete (positive unsorted or unidentified biomass in sample) | NA | NA | NA |

Functional-group biomass contribution is zero for absent groups in complete samples and NA for incomplete samples. This is stricter than the community-level rule: even a small amount of unidentified biomass causes all seven group-specific rows for that sample to be flagged incomplete. Partial group observations are retained in the intermediate R object `fg_complete` for potential sensitivity analysis.

The figures display the five more frequently observed groups (C3 grasses, C4 grasses, legumes, non-legume forbs, and sedges). Woody plants and other vascular plants are retained in the exported datasets and the community biomass denominator.

## Quality control and current results

The consolidated script was run in RStudio and reproduced the previously reported dataset dimensions, sample completeness counts, functional-group status counts, and expected output filenames. Automated checks also test input integrity, unique lookup keys, join coverage, diversity index ranges, positive candidate biomass, and summed biomass proportions. These checks do not establish that every individual value matches an earlier version or that the ecological classification is correct.

| Check | Result |
| --- | ---: |
| Original records | 11,864 |
| Records after provisional duplicate removal | 11,862 |
| Main plots / subplots | 38 / 114 |
| Sampling campaigns | 10 |
| Community sample observations | 1,140 |
| Complete community samples | 1,080 |
| Incomplete community samples | 60 |
| Sample × functional-group rows | 7,980 |
| Present group rows | 4,415 |
| Absent group rows | 3,145 |
| Incomplete group rows | 420 |

All 38 control samples in 2007 have positive unsorted biomass and lack community richness, Shannon, and dominance values. Ten additional single-taxon samples have undefined community evenness. For the 1,080 complete samples, the seven functional groups' biomass contributions sum to 100% within numerical tolerance. Repeated observations of the same subplot are not independent experimental replicates.

## Generated outputs

### Processed datasets (`data_processed/`)

| File | Contents | Dimensions |
| --- | --- | --- |
| `cedar_creek_bac_metrics.csv` | All community campaigns | 1,140 × 18 |
| `cedar_creek_bac_late_season.csv` | Late-season community metrics | 912 × 18 |
| `cedar_creek_bac_early_season.csv` | Early-season community metrics | 228 × 18 |
| `cedar_creek_fg_metrics.csv` | All functional-group observations | 7,980 × 17 |
| `cedar_creek_fg_late_season.csv` | Late-season functional-group metrics | 6,384 × 17 |
| `cedar_creek_fg_early_season.csv` | Early-season functional-group metrics | 1,596 × 17 |

### Figures

All figures are descriptive boxplots of late-season observations by year and warming treatment.

| Folder | File | Contents |
| --- | --- | --- |
| `figures/` | `cedar_creek_biodiversity_biomass.png` | Five community-level metrics |
| `figures_functional_groups/` | `cedar_creek_fg_richness.png` | Within-group richness |
| `figures_functional_groups/` | `cedar_creek_fg_shannon.png` | Within-group Shannon diversity |
| `figures_functional_groups/` | `cedar_creek_fg_evenness.png` | Within-group evenness |
| `figures_functional_groups/` | `cedar_creek_fg_dominance.png` | Within-group dominance |
| `figures_functional_groups/` | `cedar_creek_fg_biomass.png` | Group aboveground biomass (g/m²) |
| `figures_functional_groups/` | `cedar_creek_fg_biomass_contribution.png` | Group contribution to community biomass (%) |

## Script dependencies and reproduction

The current workflow is consolidated in one script, `cedar_creek_bac_analysis.R`. It depends on the original TXT data file and completed draft lookup CSV; it does not require earlier exploratory scripts. The processed datasets and figures depend on this script. No downstream statistical or mediation script has been implemented in this workflow yet.

The workflow was developed using R 4.5.2 with `tidyverse` (including dplyr ≥ 1.1.0) and `lubridate`. To reproduce:

1. Place the R script, original TXT file and completed draft lookup CSV together in the analysis folder.
2. Open the analysis folder as the working directory in RStudio.
3. Install required packages if not already available:

   ```r
   install.packages(c("tidyverse", "lubridate"))
   ```

4. Run the entire script:

   ```r
   source("cedar_creek_bac_analysis.R")
   ```

5. Check the printed dimensions, quality-control summaries and generated output files against this README.

The script uses relative paths and overwrites existing output files with the same names. Keep the original input files unchanged.

## Preliminary observations

Community and functional-group boxplots suggest temporal variation in plant diversity and biomass, with differences among functional groups and warming treatments in some years. These patterns motivate tests of whether the response to warming depends on functional group, initial planted richness, and year. At this stage, the figures alone cannot distinguish treatment effects from background temporal changes or establish mediation. Changes in relative biomass contribution also do not necessarily imply changes in absolute biomass.

## Limitations and next steps
Experimental manipulation of biodiversity: Unlike experiments in which plant communities respond to warming without prescribed richness treatments, 
the Cedar Creek BAC experiment manipulates planted species richness and maintains diversity through weeding. 
This raises an important question about whether observed changes in biodiversity can be interpreted as a mediator of warming effects on ecosystem functioning. 
Although this experimental design provides an opportunity to investigate the interactive effects of warming and biodiversity, further guidance from our project mentors is needed 
to determine whether this dataset is suitable for our mediation analysis and how the experimentally manipulated diversity should be accounted for.

- Obtain the original planted richness assignment for each plot and confirm treatment start dates, realized warming, and baseline availability.
- Confirm sampling campaign grouping, duplicate handling, ambiguous taxonomic labels, and the meaning of unsorted biomass with the data provider.
- Verify botanical and functional-group assignments and resolve taxonomic synonyms; evaluate sensitivity to provisional classification and incomplete samples, especially the 2007 controls.
- Test warming effects within main plots while accounting for repeated subplot measurements, time, and planted richness.
- Distinguish planted richness (a pre-existing experimental factor and potential effect modifier) from observed diversity (a potential mediator).
- Evaluate temporal ordering, mediator–outcome confounding, and the dependence arising when diversity and biomass are calculated from the same harvest. A statistical association or indirect-effect estimate alone does not establish causal mediation.
- Explore compatibility with the BAC soil microbial functions and enzyme activity dataset (2011–2012; EDI `knb-lter-cdr.591`) by plot, warming treatment, and sampling timing. Microbial function is not equivalent to microbial diversity. Integration has not yet been performed.

