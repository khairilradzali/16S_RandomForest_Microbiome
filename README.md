# Random Forest Analysis of 16S Microbiome Data

This repository contains scripts and outputs for Random Forest analysis of microbiome 16S sequencing data, with cross-validation and niche-specific analysis.

## Repo Structure

RandomForest_Microbiome/
├── 01_RandomForest_analysis.R # Main R script for RF analysis per niche
├── RF_by_niche/ # Folder for CSV outputs and plots
│ ├── Top20_Genus_AllNiches_RF_max.csv
│ ├── CV_Summary_AllNiches.csv
│ └── ClassMetrics_AllNiches.csv
├── .gitignore
└── README.md

markdown
Copy code

## Description

- **01_RandomForest_analysis.R**: Cleans the phyloseq object, filters taxa, runs Random Forest with cross-validation, extracts variable importance, and generates plots per niche.
- **RF_by_niche/**: Contains the CSV outputs of top genera importance, overall cross-validated metrics, and class-wise metrics.
- **README.md**: Project overview and instructions.
- **.gitignore**: Ignores temporary R files, output folders, and OS artifacts.

## How to Run

1. Place your **phyloseq object** (`phyloseq_object.rds`) in the `out/` folder or adjust the path in the script.
2. Open `01_RandomForest_analysis.R` in RStudio.
3. Run the script.  
   - CSV outputs will be saved in `RF_by_niche/`.
   - Plots are generated in RStudio (optionally save manually).

## Dependencies

```r
library(phyloseq)
library(dplyr)
library(ggplot2)
library(forcats)
library(caret)
Ensure these packages are installed before running the script.