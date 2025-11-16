# ================================================================
# 01_RandomForest_analysis.R
# Random Forest analysis on microbiome 16S data
# ================================================================

# ============================
# Load libraries
# ============================
library(phyloseq)
library(dplyr)
library(ggplot2)
library(forcats)
library(caret)

# ============================
# Load phyloseq object
# ============================
# Update paths as necessary
ps_file <- "out/phyloseq_object.rds"
ps <- readRDS(ps_file)
cat("✅ Phyloseq object loaded with", ntaxa(ps), "taxa and", nsamples(ps), "samples\n")

# ============================
# Create output folder
# ============================
if(!dir.exists("RF_by_niche")) dir.create("RF_by_niche")

# ============================
# Random Forest per Niche
# ============================
niches <- unique(sample_data(ps)$Niche)
all_niches_top <- data.frame()
cv_summary_list <- list()
class_metrics_summary_list <- list()

for (niche in niches) {
  
  cat("\n--- Processing Niche:", niche, "---\n")
  
  # Subset samples
  ps_sub <- subset_samples(ps, Niche == niche)
  
  # Skip if only one treatment level
  if(length(unique(sample_data(ps_sub)$Treatment)) < 2){
    cat("⚠ Skipping niche", niche, "- only one Treatment level present.\n")
    next
  }
  
  # ------------------------------
  # 3a) Clean taxa & relative abundance
  # ------------------------------
  ps.clean <- subset_taxa(
    ps_sub,
    !Order %in% c("Chloroplast", "Mitochondria") &
      Kingdom == "Bacteria"
  )
  ps.rel <- transform_sample_counts(ps.clean, function(x) x / sum(x))
  
  # Filter low-abundance taxa
  prunescale <- 0.0001
  tax.mean <- taxa_sums(ps.rel) / nsamples(ps.rel)
  minlib <- min(sample_sums(ps.rel))
  ps.rf <- prune_taxa(tax.mean > prunescale * minlib, ps.rel)
  
  # ------------------------------
  # 3b) Extract OTU table & metadata
  # ------------------------------
  otu_mat <- as(otu_table(ps.rf), "matrix")
  if(taxa_are_rows(ps.rf)) otu_mat <- t(otu_mat)
  meta <- as.data.frame(sample_data(ps.rf))
  common_samples <- intersect(rownames(otu_mat), rownames(meta))
  otu_mat <- otu_mat[common_samples, ]
  meta <- meta[common_samples, , drop = FALSE]
  
  predictors <- as.data.frame(otu_mat)
  response <- factor(meta$Treatment)
  
  # Prevalence filter: keep ASVs present in >= 5% of samples
  keep_asvs <- colSums(predictors > 0) >= (0.05 * nrow(predictors))
  rf.data <- cbind(predictors[, keep_asvs, drop = FALSE], Treatment = response)
  
  # Optional subsample (max 200 ASVs) for speed
  set.seed(123)
  n_sample_asvs <- min(200, ncol(rf.data) - 1)
  small_asvs <- sample(colnames(rf.data)[-ncol(rf.data)], n_sample_asvs)
  rf.small <- rf.data[, c(small_asvs, "Treatment")]
  rf.small$Treatment <- factor(rf.small$Treatment)
  
  # ------------------------------
  # 3c) Train Random Forest with CV
  # ------------------------------
  set.seed(123)
  train_control <- trainControl(
    method = "cv",
    number = 5,
    classProbs = TRUE,
    savePredictions = TRUE
  )
  
  rf.cv <- train(
    Treatment ~ .,
    data = rf.small,
    method = "rf",
    trControl = train_control,
    importance = TRUE,
    ntree = 500
  )
  
  # ------------------------------
  # 3d) Variable Importance
  # ------------------------------
  importance_df <- varImp(rf.cv, scale = FALSE)$importance
  importance_df$ASV <- rownames(importance_df)
  colnames(importance_df)[1] <- "MeanDecreaseGini"
  
  tax_tab_df <- as.data.frame(tax_table(ps.rf))
  tax_tab_df$ASV <- rownames(tax_tab_df)
  
  imp_tax <- merge(
    importance_df,
    tax_tab_df[, c("ASV", "Genus", "Phylum")],
    by = "ASV",
    all.x = TRUE
  )
  imp_tax$Genus[is.na(imp_tax$Genus) | imp_tax$Genus == ""] <- "Unassigned"
  imp_tax$Phylum[is.na(imp_tax$Phylum) | imp_tax$Phylum == ""] <- "Unassigned"
  
  # Aggregate importance per genus (max per ASV)
  genus_imp <- imp_tax %>%
    distinct(ASV, .keep_all = TRUE) %>%
    group_by(Genus, Phylum) %>%
    summarise(MeanDecreaseGini = max(MeanDecreaseGini, na.rm = TRUE), .groups = "drop") %>%
    arrange(desc(MeanDecreaseGini))
  
  # Top 20 genera per niche
  top_genus <- genus_imp %>%
    filter(Genus != "Unassigned") %>%
    slice_head(n = 20) %>%
    mutate(Niche = niche)
  
  all_niches_top <- bind_rows(all_niches_top, top_genus)
  
  # ------------------------------
  # 3e) Extract CV & class-wise metrics
  # ------------------------------
  # Overall CV summary
  cv_res <- rf.cv$resample
  cv_summary <- cv_res %>%
    summarise(
      Accuracy_mean = mean(Accuracy, na.rm=TRUE),
      Accuracy_sd   = sd(Accuracy, na.rm=TRUE),
      Kappa_mean    = mean(Kappa, na.rm=TRUE),
      Kappa_sd      = sd(Kappa, na.rm=TRUE)
    ) %>%
    mutate(Niche = niche)
  cv_summary_list[[niche]] <- cv_summary
  
  # Class-wise metrics
  predictions <- rf.cv$pred %>% filter(mtry == rf.cv$bestTune$mtry)
  folds <- unique(predictions$Resample)
  classes <- levels(factor(predictions$obs))
  
  class_metrics_df <- data.frame()
  for(fold in folds){
    fold_pred <- predictions %>% filter(Resample == fold)
    obs <- factor(fold_pred$obs, levels = classes)
    pred <- factor(fold_pred$pred, levels = classes)
    
    for(cl in classes){
      sens <- sensitivity(pred, obs, positive = cl)
      spec <- specificity(pred, obs, negative = cl)
      prec <- posPredValue(pred, obs, positive = cl)
      f1   <- if(!is.na(prec + sens) & (prec + sens) > 0) 2*prec*sens/(prec+sens) else NA
      
      class_metrics_df <- rbind(class_metrics_df,
                                data.frame(Fold=fold, Class=cl,
                                           Sensitivity=round(sens,3),
                                           Specificity=round(spec,3),
                                           Precision=round(prec,3),
                                           F1=round(f1,3),
                                           Niche=niche))
    }
  }
  
  # Aggregate per class
  class_metrics_summary <- class_metrics_df %>%
    group_by(Class, Niche) %>%
    summarise(
      Sensitivity_mean = mean(Sensitivity, na.rm=TRUE),
      Sensitivity_sd   = sd(Sensitivity, na.rm=TRUE),
      Specificity_mean = mean(Specificity, na.rm=TRUE),
      Specificity_sd   = sd(Specificity, na.rm=TRUE),
      Precision_mean   = mean(Precision, na.rm=TRUE),
      Precision_sd     = sd(Precision, na.rm=TRUE),
      F1_mean          = mean(F1, na.rm=TRUE),
      F1_sd            = sd(F1, na.rm=TRUE)
    )
  class_metrics_summary_list[[niche]] <- class_metrics_summary
}

# ============================
# Faceted Plot: Top Genera per Niche
# ============================
all_niches_top <- all_niches_top %>%
  mutate(Genus_unique = paste0(Niche, "_", Genus)) %>%
  group_by(Niche) %>%
  mutate(Genus_unique = fct_reorder(Genus_unique, MeanDecreaseGini, .desc = TRUE)) %>%
  ungroup()

ggplot(all_niches_top, aes(x = Genus_unique, y = MeanDecreaseGini, fill = Phylum)) +
  geom_col(color = "black", width = 0.8) +
  coord_flip() +
  facet_wrap(~Niche, scales = "free_y") +
  scale_x_discrete(labels = all_niches_top$Genus) +
  labs(
    title = "Top 20 Most Important Genera per Niche (Random Forest, max importance)",
    x = "Genus",
    y = "Mean Decrease Gini",
    fill = "Phylum"
  ) +
  theme_minimal(base_size = 13) +
  theme(
    axis.text.y = element_text(face = "bold.italic"),
    axis.text.x = element_text(size = 12),
    axis.title = element_text(face = "bold", size = 14),
    legend.title = element_text(face = "bold", size = 13),
    legend.text = element_text(size = 12),
    legend.position = "right",
    strip.text = element_text(face = "bold", size = 12)
  )

# ============================
# Export CSVs
# ============================
write.csv(all_niches_top, file = "RF_by_niche/Top20_Genus_AllNiches_RF_max.csv", row.names = FALSE)
write.csv(bind_rows(cv_summary_list), file = "RF_by_niche/CV_Summary_AllNiches.csv", row.names = FALSE)
write.csv(bind_rows(class_metrics_summary_list), file = "RF_by_niche/ClassMetrics_AllNiches.csv", row.names = FALSE)

cat("\n Random Forest analysis completed. CSVs saved in 'RF_by_niche/'\n")
