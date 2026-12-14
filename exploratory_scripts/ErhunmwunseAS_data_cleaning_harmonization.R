#Author Adesuwa Erhunmwunse
#Biodiversity mediator group
#Exploratory data analysis and extracting data to make one working file

#Installing Google drive where all our data sets are saved
install.packages(c("googledrive", "httpuv"))

# Load Google drive
library(googledrive)

#Authenticating my Gmail in R
googledrive::drive_auth(email = "erhunmwunse.a@gmail.com!")

#Authorizing R to access my Google Drive 
googledrive::drive_auth(
  email = gargle::gargle_oauth_email(),
  path = NULL,
  scopes = "https://www.googleapis.com/auth/drive",
  cache = gargle::gargle_oauth_cache(),
  use_oob = gargle::gargle_oob_default(),
  token = NULL)

#Accessing the folder where we have our data
drive_url <- googledrive::as_id("https://drive.google.com/drive/u/0/folders/1olV4ilBlOCpOIdMgfufhGHxC12RCy3M1")

drive_folder <- googledrive::drive_ls(path = drive_url)
drive_folder

#Download all files using for loop:
for(focal_file in drive_folder$name){
  
  # Find the file identifier for that file
  file_id <- subset(drive_folder, name == focal_file)
  
  # Download that file
  drive_download(file = file_id$id, 
                 path = "your path here",
                 overwrite = T)
}

# I already have the downloaded files on my PC
setwd("C:/Users/sylvi/Desktop/Scholarship/2026/Leadership_courses/LTER_SSCER/Data")

#==================================================================================
#Load the package for loading Excel files into R
library(readxl)
library(ggplot2)
library(dplyr)
library(tidyr)

#Load all downloaded data for our biodiversity_project using data identifier in our data log and file names
Data_001.1<-read.csv("Data_001.1_Speciescover_2022.csv", header=TRUE)
Data_001.2<-read.csv("Data_001.2_WaRM_RMBL_allyrs_fungroups.csv", header=TRUE)
Data_001.3<-read.csv("Data_001.3_WaRM_RMBL2022_fungroups.csv", header=TRUE)
Data_002.1<-read.csv("Data_002.1_otc_data_sample_sizes.csv", header=TRUE)
Data_002.2<-read.csv("Data_002.2_otc_effect_sizes_L2.csv", header=TRUE)
Data_003<-read_excel("Data_003_Data_S1.xlsx", sheet = "Dataset")
Data_004<-read.delim("Data_004_e249_Plant aboveground biomass data.txt", header=TRUE)
Data_005<-read_excel("Data/Data_005_Sun_etal.2025.xlsx", sheet = "data")
Data_006<-read.csv("Data/Data_006_Bomfim_Barbara.2025.csv", header=TRUE, sep=";")
Data_007<-read.csv("Data/Data_007_Katherine_Rocci.2021.csv", header=TRUE, na.strings = c("", "NULL"))
Data_008<-read.delim("Data/Data_008_David_Tillman_2012.txt", header=TRUE)
Data_009<-read_excel("Data_009_warming_dataset_globaldataset.xlsx", sheet = "Clean_data")

#=====================================================================================

#I am inspecting all loaded data
#Let's start with Data_001.1
head(Data_001.1)
str(Data_001.1)
unique(Data_001.1$Block)
unique(Data_001.1$Plot)
unique(Data_001.1$treatment)

#Data_001.2
str(Data_001.2)
unique(Data_001.2$Plot)
unique(Data_001.2$Year)
unique(Data_001.2$Elevation)

#Data_001.3
str(Data_001.3)

#It appears that Data_001.1 and Data_001.3 are from just 2022. And only 2022 data 
#have soil and temperature, volumetric moisture content, and alpha diversity. 
#I will be moving on with Data_001.2

summary(Data_001.2)

#Ploting my exploratory graph 
gf_Data_001<-ggplot(Data_001.2, aes(x=Treatment, y=Total_subdom, color=Year)) +
             geom_point(size=3) +
             facet_wrap(.~ Elevation) +
             theme_bw()
gf_Data_001

#Nine observations were missing from 2019 under high elevation across all treatments
Data_001.2 %>% group_by(Treatment, Elevation, Year) %>%
summarise(n_count=n(),
          n_mean=mean(Total_subdom, na.rm=TRUE),
          missing_values=sum(!is.na(Total_subdom)))

#=================================================================================
#Now, I am moving to Data_002
head(Data_002.1)
str(Data_002.1)
unique(Data_002.1$Pub_number)
unique(Data_002.1$Var_type)
head(Data_002.2)
str(Data_002.2)
unique(Data_002.2$Pub_number)
unique(Data_002.2$Var_type)
# I need to read the publication associated with Data_002 for more understanding

#================================================================================
#Let's move to Data_003
#Now, I am moving to Data_002
head(Data_003)
str(Data_003)
gf_Data_003<-ggplot(Data_003, aes(x=Lat, y=Richness, ))

#===============================================================================
#Since we decided that I should combine the microbial data, I am only going to focus on
#Data 005 to 008
#Data 005
head(Data_005)
str(Data_005)

#I separated the column with location into states and country
Data_005<-separate(Data_005, site, into = c("region","country"), sep = ",")

#I subsetted our data into grassland and North America
Data_005_North_America<-subset(Data_005, Eco=="Grassland")
Data_005$country <- trimws(Data_005$country)
unique(Data_005$country)
Data_005_final <- Data_005 %>%
  dplyr::filter(country %in% c("Canada", "USA", "Massachusetts"))

str(Data_005_final)

#Data 006
head(Data_006)
str(Data_006)

#Subsetting only the warming data for Data_006
Data_006_warming<-subset(Data_006, Treatment!="Drought")

#The data for this file was entered in a long format. 
#I am converting to wide frame to match the other data
Data_006_wide<-pivot_wider(Data_006_warming, 
                           id_cols=c("PlotID", "Site", "Season", "PlantDiv",
                          "Treatment", "Fixation", "Unit"), names_from = "Variable",
                           values_from = "Value")

# I used this to identify duplicate entries
Duplicates <- Data_006_warming %>%
  group_by(PlotID, Site, Season, PlantDiv, 
           Treatment, Fixation, Unit, Variable) %>%
  summarise(n = n(), .groups = "drop") %>%
  filter(n > 1)

#Remove duplicate values
Data_006_clean <- Data_006_warming %>%
  dplyr::distinct()

#Check duplicate rows removed
nrow(Data_006_warming) - nrow(Data_006_clean)

Data_006_clean %>%
  group_by(PlotID, Site, Season, PlantDiv,
           Treatment, Fixation, Unit, Variable) %>%
  summarise(n = n(), .groups = "drop") %>%
  filter(n > 1)

#Some samples have two different values for the same measurement
Duplicate_rows <- Data_006_clean %>%
  group_by(PlotID, Site, Season, PlantDiv,
           Treatment, Fixation, Unit, Variable) %>%
  filter(n() > 1) %>%
  ungroup() %>%
  arrange(PlotID, Site, Season, Variable, Unit)

View(Duplicate_rows)

#I decided to remove these samples with two entries because I am not sure of them.
Data_006_final <- Data_006_clean %>%
  group_by(PlotID, Site, Season, PlantDiv,
           Treatment, Fixation, Unit, Variable) %>%
  filter(n() == 1) %>%
  ungroup()
#I am using only water and carbon related data
Data_006_final2 <- Data_006_final %>%
  dplyr::filter(Variable %in% c("field_moist", "WHC", "C", "N", "CN"))

#I kept only the original data unit
Data_006_final2<-Data_006_final2<-subset(Data_006_final2, Unit!="logRR")

#I am converting to wide frame to match the other data
Data_006_wide<-pivot_wider(Data_006_final2, 
                           id_cols=c("PlotID", "Site", "Season", "PlantDiv",
                                     "Treatment", "Fixation"), names_from = c("Variable", "Unit"),
                           values_from = "Value",
                           names_sep = "_")


#Let's start with Data_007
head(Data_007)
str(Data_007)

#R is reading NA (North America) under continent as no entry data. 
#So, I went back to reload my file using na.strings=c("", "NULL")
#I am also relabeling the NA to North America
#recode(Data_007$Continent, "NA"="North America")

#We decided to focus on data from North America, so, I am subseting data from North America
Data_007_North_America<-subset(Data_007, Continent=="NA")
head(Data_007_North_America)
#We also decided to focus on grassland, so, I am subsetting grassland
Data_007_North_America_grassland<-subset(Data_007_North_America, Biome_Broad=="grassland")

#We also decided to focus on warming, so, I am subsetting warming factor
Data_007_warming<-subset(Data_007_North_America_grassland, GC_factor=="W")

#After subsetting North America, grassland and warming from data 7, we are left with only 4 data points. 
#So, I am removing Data_007.

#Data_008
head(Data_008)
str(Data_008)
#For my final microbial data, I have Data_005_final, Data_006_wide, and Data_008

#Now, over to data harmonization

 devtools::install_github("lter/ltertools")
library(ltertools)
 #Combine microbial data
 
 # Generate a known temporary folder for exporting
 temp_folder <- tempdir()
 
 #Data_005_final, Data_006_wide, and Data_008
 # Export both files to that folder
 utils::write.csv(x = Data_005_final, file = file.path(temp_folder, "Data_005_final.csv"), row.names = FALSE)
 utils::write.csv(x = Data_006_wide, file = file.path(temp_folder, "Data_006_wide.csv"), row.names = FALSE)
 utils::write.csv(x = Data_008, file = file.path(temp_folder, "Data_008.csv"), row.names = FALSE)
 
 colnames(Data_005_final)
 colnames(Data_006_wide)
 colnames(Data_008)
 
 list.files(temp_folder)
 # Generate a key that matches the data we created above
 key <- begin_key(
   raw_folder = temp_folder,
   data_format = "csv",
   guess_tidy = FALSE
 ) # Check that out
 
 key
 
 write.csv(key, "Carbon_Harmonization_key.csv",
           row.names = FALSE)
 
#Tried to harmonize the data 
 Carbon_Data_harmonized <- ltertools::harmonize(
   key = key,
   raw_folder = temp_folder,
   data_format = "csv",
   quiet = FALSE
 )
 # I got an error because of the empty tidy_name (NA)
 list.files(temp_folder)
 unique(key$source)
  str(key)

#Making the raw name same as tidy_name to avoid missing values 
key$tidy_name <- key$raw_name
 str(key)

#Rerun this
 Carbon_Data_harmonized <- ltertools::harmonize(
   key = key,
   raw_folder = temp_folder,
   data_format = "csv",
   quiet = FALSE
 )
 
 