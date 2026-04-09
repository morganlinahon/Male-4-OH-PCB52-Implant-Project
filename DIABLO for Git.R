############## Male 4-OH-PCB52 Implant Project DIABLO Code ####################

library(readxl)
library(mixOmics)
library(caret)
library(writexl)

########################### Jejunum #######################################
# =========================
# 1. PARAMETERS
# =========================

cor_threshold <- 0.7

# =========================
# 2. LOAD AND CLEAN METABOLITE DATA
# =========================

jejunum_metabolite_raw <- read_excel("data/metabolites.xlsx",
                                     sheet = 4,
                                     na = "ND")

# Replace NA with 0
jejunum_metabolite_raw[is.na(jejunum_metabolite_raw)] <- 0

# Remove rows with all zeros
jejunum_metabolite_raw <- subset(jejunum_metabolite_raw, 
                                 subset = rowSums(jejunum_metabolite_raw[, -1]) > 0)

jejunum_compound_names <- jejunum_metabolite_raw$Compound

# =========================
# 3. LOAD AND CLEAN BACTERIA DATA
# =========================

jejunum_asv_raw <- read.csv("data/asv_jejunum.csv")

# Remove rows with all zeros
jejunum_asv_raw <- subset(jejunum_asv_raw, subset = rowSums(jejunum_asv_raw[, -1]) > 0)

jejunum_bacteria_names <- jejunum_asv_raw$X.NAME

# =========================
# 4. TRANSPOSE DATA
# =========================

# Metabolites
jejunum_t_metabolites <- as.data.frame(t(jejunum_metabolite_raw[, -1]))
jejunum_t_metabolites$id <- rownames(jejunum_t_metabolites)

# Bacteria
jejunum_t_bacteria <- as.data.frame(t(jejunum_asv_raw[, -1]))
jejunum_t_bacteria$id <- rownames(jejunum_t_bacteria)

# Clean sample IDs
jejunum_t_bacteria$id <- gsub("jejunum", "", jejunum_t_bacteria$id)

# =========================
# 5. MERGE DATASETS
# =========================

jejunum_merged <- merge(jejunum_t_metabolites,
                        jejunum_t_bacteria,
                        by = "id")

jejunum_sample_ids <- jejunum_merged$id
jejunum_merged <- jejunum_merged[, -1]

# Split metabolites vs bacteria
n_metabolites <- length(jejunum_compound_names)

jejunum_metabolites <- jejunum_merged[, 1:n_metabolites]
jejunum_bacteria <- jejunum_merged[, -(1:n_metabolites)]

# Assign names
rownames(jejunum_metabolites) <- jejunum_sample_ids
colnames(jejunum_metabolites) <- jejunum_compound_names

rownames(jejunum_bacteria) <- jejunum_sample_ids
colnames(jejunum_bacteria) <- jejunum_bacteria_names

# =========================
# 6. FILTER LOW VARIANCE
# =========================

jejunum_nzv <- nearZeroVar(jejunum_bacteria)
jejunum_bacteria_filt <- jejunum_bacteria[, -jejunum_nzv]

jejunum_data_list <- list(
  Bacteria = jejunum_bacteria_filt,
  Metabolites = jejunum_metabolites
)

# =========================
# 7. CREATE GROUP VARIABLE
# =========================

jejunum_id_letters <- substr(jejunum_sample_ids, 1, 1)

jejunum_id_map <- c(
  S = "Sham",
  L = "Low",
  M = "Medium",
  H = "High"
)

jejunum_Y <- factor(jejunum_id_map[jejunum_id_letters],
                    levels = c("Sham", "Low", "Medium", "High"))

# =========================
# 8. BUILD DIABLO MODEL
# =========================

jejunum_design <- matrix(c(0, 1,
                           1, 0),
                         ncol = 2,
                         dimnames = list(names(jejunum_data_list),
                                         names(jejunum_data_list)))

jejunum_model <- block.splsda(
  X = jejunum_data_list,
  Y = jejunum_Y,
  design = jejunum_design,
  ncomp = 2,
  scale = TRUE
)

# =========================
# 9. EXTRACT CORRELATIONS
# =========================

jejunum_circos <- circosPlot(jejunum_model,
                             cutoff = cor_threshold)

# NOTE: dataset-specific indexing
jejunum_circos <- jejunum_circos[174:184, -(174:184)]

# Apply correlation threshold
jejunum_circos[abs(jejunum_circos) < cor_threshold] <- NA

# Convert to long format
jejunum_idx <- which(!is.na(jejunum_circos), arr.ind = TRUE)

jejunum_results <- data.frame(
  metabolite = rownames(jejunum_circos)[jejunum_idx[, 1]],
  bacteria = colnames(jejunum_circos)[jejunum_idx[, 2]],
  correlation = jejunum_circos[jejunum_idx]
)

# =========================
# 10. FORMAT + EXPORT RESULTS
# =========================

# PURPOSE:
# This section is only used to create an Excel file containing:
# - metabolite–bacteria pairs that exceed the correlation threshold
# - along with their correlation values
#
# NOTE:
# Bacteria names are manually assigned based on the circos output order.
# This was done to clean up formatting (shortening names, removing underscores) and improve readability for reporting.

jejunum_results_forexport <- jejunum_results

jejunum_bacteria_labels <- c(
  "Erysipelotrichaceae", "Acetatifactor", "Herbinix",
  "Lachnospiraceae NK4A136", "Lachnospiraceae",
  "Colidextribacter", "Intestinimonas",
  "Oscillospiraceae", "UCG-005", "Incertae Sedis"
)

jejunum_repeat_counts <- c(2, 1, 1, 1, 2, 4, 4, 3, 1, 1)

# Assign cleaned bacteria names
jejunum_results_forexport$bacteria <- rep(jejunum_bacteria_labels,
                                times = jejunum_repeat_counts)

# Sort for readability
jejunum_results_forexport <- jejunum_results_forexport[
  order(jejunum_results_forexport$metabolite), ]

# Export results
write_xlsx(jejunum_results_forexport,
           "outputs/jejunum_correlations.xlsx")

# =========================
# 11. RE-RUN MODEL WITH FILTERED FEATURES (FOR PRESENTATION PURPOSES)
# =========================

jejunum_keep_metabolites <- unique(jejunum_results$metabolite)
jejunum_keep_bacteria <- unique(jejunum_results$bacteria)

jejunum_metabolites_filt <- jejunum_metabolites[
  , colnames(jejunum_metabolites) %in% jejunum_keep_metabolites]

jejunum_bacteria_filt2 <- jejunum_bacteria[
  , colnames(jejunum_bacteria) %in% jejunum_keep_bacteria]

colnames(jejunum_metabolites_filt) <- c(
  "Cl4 PCB sulfate",
  "Cl4 PCB-Glc",
  "Cl4b OH-PCB sulfate-1",
  "Cl4 OH-PCB Glc"
)

colnames(jejunum_bacteria_filt2) <- jejunum_bacteria_labels

jejunum_final_data <- list(
  Bacteria = jejunum_bacteria_filt2,
  Metabolites = jejunum_metabolites_filt
)

jejunum_final_model <- block.splsda(
  X = jejunum_final_data,
  Y = jejunum_Y,
  design = jejunum_design,
  ncomp = 2,
  scale = TRUE
)

jejunum_final_circos <- circosPlot(
  jejunum_final_model,
  cutoff = cor_threshold,
  size.labels = 1,
  size.variables = 1,
  legend = FALSE
)



########################### Ileum #######################################
# =========================
# 1. PARAMETERS
# =========================
cor_threshold <- 0.8

# =========================
# 2. LOAD AND CLEAN METABOLITE DATA
# =========================

ileum_metabolite_raw <- read_excel("data/metabolites.xlsx",
                                   sheet = 5,
                                   na = "ND")

# Replace NA with 0
ileum_metabolite_raw[is.na(ileum_metabolite_raw)] <- 0

# Remove rows with all zeros
ileum_metabolite_raw <- subset(ileum_metabolite_raw,
                               subset = rowSums(ileum_metabolite_raw[, -1]) > 0)

ileum_compound_names <- ileum_metabolite_raw$Compound

# =========================
# 3. LOAD AND CLEAN BACTERIA DATA
# =========================

ileum_asv_raw <- read.csv("data/asv_ileum.csv")

# Remove rows with all zeros
ileum_asv_raw <- subset(ileum_asv_raw,
                        subset = rowSums(ileum_asv_raw[, -1]) > 0)

ileum_bacteria_names <- ileum_asv_raw$X.NAME

# =========================
# 4. TRANSPOSE DATA
# =========================

# Metabolites
ileum_t_metabolites <- as.data.frame(t(ileum_metabolite_raw[, -1]))
ileum_t_metabolites$id <- rownames(ileum_t_metabolites)

# Bacteria
ileum_t_bacteria <- as.data.frame(t(ileum_asv_raw[, -1]))
ileum_t_bacteria$id <- rownames(ileum_t_bacteria)

# Clean sample IDs
ileum_t_bacteria$id <- gsub("ileum", "", ileum_t_bacteria$id)

# =========================
# 5. MERGE DATASETS
# =========================

ileum_merged <- merge(ileum_t_metabolites,
                      ileum_t_bacteria,
                      by = "id")

ileum_sample_ids <- ileum_merged$id
ileum_merged <- ileum_merged[, -1]

# Split metabolites vs bacteria
n_metabolites <- length(ileum_compound_names)

ileum_metabolites <- ileum_merged[, 1:n_metabolites]
ileum_bacteria <- ileum_merged[, -(1:n_metabolites)]

# Assign names
rownames(ileum_metabolites) <- ileum_sample_ids
colnames(ileum_metabolites) <- ileum_compound_names

rownames(ileum_bacteria) <- ileum_sample_ids
colnames(ileum_bacteria) <- ileum_bacteria_names

# =========================
# 6. FILTER LOW VARIANCE
# =========================

ileum_nzv <- nearZeroVar(ileum_bacteria)
ileum_bacteria_filt <- ileum_bacteria[, -ileum_nzv]

ileum_data_list <- list(
  Bacteria = ileum_bacteria_filt,
  Metabolites = ileum_metabolites
)

# =========================
# 7. CREATE GROUP VARIABLE
# =========================

ileum_id_letters <- substr(ileum_sample_ids, 1, 1)

ileum_id_map <- c(
  S = "Sham",
  L = "Low",
  M = "Medium",
  H = "High"
)

ileum_Y <- factor(ileum_id_map[ileum_id_letters],
                  levels = c("Sham", "Low", "Medium", "High"))

# =========================
# 8. BUILD DIABLO MODEL
# =========================

ileum_design <- matrix(c(0, 1,
                         1, 0),
                       ncol = 2,
                       dimnames = list(names(ileum_data_list),
                                       names(ileum_data_list)))

ileum_model <- block.splsda(
  X = ileum_data_list,
  Y = ileum_Y,
  design = ileum_design,
  ncomp = 2,
  scale = TRUE
)

# =========================
# 9. EXTRACT CORRELATIONS
# =========================

ileum_circos <- circosPlot(ileum_model,
                           cutoff = cor_threshold)

# NOTE: dataset-specific indexing
ileum_circos <- ileum_circos[160:171, -(160:171)]

# Apply correlation threshold
ileum_circos[abs(ileum_circos) < cor_threshold] <- NA

# Convert to long format
ileum_idx <- which(!is.na(ileum_circos), arr.ind = TRUE)

ileum_results <- data.frame(
  metabolite = rownames(ileum_circos)[ileum_idx[, 1]],
  bacteria = colnames(ileum_circos)[ileum_idx[, 2]],
  correlation = ileum_circos[ileum_idx]
)

# =========================
# 10. FORMAT + EXPORT RESULTS
# =========================

# PURPOSE:
# This section is only used to create an Excel file containing:
# - metabolite–bacteria pairs that exceed the correlation threshold
# - along with their correlation values
#
# NOTE:
# Bacteria names are manually assigned based on the circos output order.
# This was done to clean up formatting (shortening names, removing underscores) and improve readability for reporting.

ileum_results_forexport <- ileum_results

ileum_bacteria_labels <- c(
  "Erysipelotrichaceae", "Lachnoclostridium", "Lachnospiraceae",
  "Tuzzerella", "Colidextribacter", "Oscillospiraceae",
  "Oscillibacter", "Peptococcaceae"
)

ileum_repeat_counts <- c(5, 3, 3, 1, 1, 1, 5, 1)

# Assign cleaned bacteria names
ileum_results_forexport$bacteria <- rep(ileum_bacteria_labels,
                                        times = ileum_repeat_counts)

# Sort for readability
ileum_results_forexport <- ileum_results_forexport[
  order(ileum_results_forexport$metabolite), ]

# Export results
write_xlsx(ileum_results_forexport,
           "outputs/ileum_correlations.xlsx")

# =========================
# 11. RE-RUN MODEL WITH FILTERED FEATURES (FOR PRESENTATION PURPOSES)
# =========================

ileum_keep_metabolites <- unique(ileum_results$metabolite)
ileum_keep_bacteria <- unique(ileum_results$bacteria)

ileum_metabolites_filt <- ileum_metabolites[
  , colnames(ileum_metabolites) %in% ileum_keep_metabolites]

ileum_bacteria_filt2 <- ileum_bacteria[
  , colnames(ileum_bacteria) %in% ileum_keep_bacteria]

colnames(ileum_metabolites_filt) <- c(
  "Cl4 OH-PCB", "Cl4 PCB sulfate", "Cl4b OH-PCB sulfate-2",
  "Cl4b OH-PCB sulfate-3", "Cl4b OH-PCB sulfate-4",
  "Cl4b diOH-PCB-1", "Cl4b diOH-PCB-2"
)

colnames(ileum_bacteria_filt2) <- ileum_bacteria_labels

ileum_final_data <- list(
  Bacteria = ileum_bacteria_filt2,
  Metabolites = ileum_metabolites_filt
)

ileum_final_model <- block.splsda(
  X = ileum_final_data,
  Y = ileum_Y,
  design = ileum_design,
  ncomp = 2,
  scale = TRUE
)

ileum_final_circos <- circosPlot(
  ileum_final_model,
  cutoff = cor_threshold,
  size.labels = 1,
  size.variables = 1,
  legend = FALSE
)



########################### Colon #######################################
# =========================
# 1. PARAMETERS
# =========================
cor_threshold <- 0.55

# =========================
# 2. LOAD AND CLEAN METABOLITE DATA
# =========================

colon_metabolite_raw <- read_excel("data/metabolites.xlsx",
                                   sheet = 6,
                                   na = "ND")

# Replace NA with 0
colon_metabolite_raw[is.na(colon_metabolite_raw)] <- 0

# Remove rows with all zeros
colon_metabolite_raw <- subset(colon_metabolite_raw,
                               subset = rowSums(colon_metabolite_raw[, -1]) > 0)

colon_compound_names <- colon_metabolite_raw$Compound

# =========================
# 3. LOAD AND CLEAN BACTERIA DATA
# =========================

colon_asv_raw <- read.csv("data/asv_colon.csv")

# Remove rows with all zeros
colon_asv_raw <- subset(colon_asv_raw,
                        subset = rowSums(colon_asv_raw[, -1]) > 0)

colon_bacteria_names <- colon_asv_raw$X.NAME

# =========================
# 4. TRANSPOSE DATA
# =========================

# Metabolites
colon_t_metabolites <- as.data.frame(t(colon_metabolite_raw[, -1]))
colon_t_metabolites$id <- rownames(colon_t_metabolites)

# Bacteria
colon_t_bacteria <- as.data.frame(t(colon_asv_raw[, -1]))
colon_t_bacteria$id <- rownames(colon_t_bacteria)

# Clean sample IDs
colon_t_bacteria$id <- gsub("colon", "", colon_t_bacteria$id)

# =========================
# 5. MERGE DATASETS
# =========================

colon_merged <- merge(colon_t_metabolites,
                      colon_t_bacteria,
                      by = "id")

colon_sample_ids <- colon_merged$id
colon_merged <- colon_merged[, -1]

# Split metabolites vs bacteria
n_metabolites <- length(colon_compound_names)

colon_metabolites <- colon_merged[, 1:n_metabolites]
colon_bacteria <- colon_merged[, -(1:n_metabolites)]

# Assign names
rownames(colon_metabolites) <- colon_sample_ids
colnames(colon_metabolites) <- colon_compound_names

rownames(colon_bacteria) <- colon_sample_ids
colnames(colon_bacteria) <- colon_bacteria_names

# =========================
# 6. FILTER LOW VARIANCE
# =========================

colon_nzv <- nearZeroVar(colon_bacteria)
colon_bacteria_filt <- colon_bacteria[, -colon_nzv]

colon_data_list <- list(
  Bacteria = colon_bacteria_filt,
  Metabolites = colon_metabolites
)

# =========================
# 7. CREATE GROUP VARIABLE
# =========================

colon_id_letters <- substr(colon_sample_ids, 1, 1)

colon_id_map <- c(
  S = "Sham",
  L = "Low",
  M = "Medium",
  H = "High"
)

colon_Y <- factor(colon_id_map[colon_id_letters],
                  levels = c("Sham", "Low", "Medium", "High"))

# =========================
# 8. BUILD DIABLO MODEL
# =========================

colon_design <- matrix(c(0, 1,
                         1, 0),
                       ncol = 2,
                       dimnames = list(names(colon_data_list),
                                       names(colon_data_list)))

colon_model <- block.splsda(
  X = colon_data_list,
  Y = colon_Y,
  design = colon_design,
  ncomp = 2,
  scale = TRUE
)

# =========================
# 9. EXTRACT CORRELATIONS
# =========================

colon_circos <- circosPlot(colon_model,
                           cutoff = cor_threshold)

# NOTE: dataset-specific indexing
colon_circos <- colon_circos[166:175, -(166:175)]

# Apply correlation threshold
colon_circos[abs(colon_circos) < cor_threshold] <- NA

# Convert to long format
colon_idx <- which(!is.na(colon_circos), arr.ind = TRUE)

colon_results <- data.frame(
  metabolite = rownames(colon_circos)[colon_idx[, 1]],
  bacteria = colnames(colon_circos)[colon_idx[, 2]],
  correlation = colon_circos[colon_idx]
)

# =========================
# 10. FORMAT + EXPORT RESULTS
# =========================

# PURPOSE:
# This section is only used to create an Excel file containing:
# - metabolite–bacteria pairs that exceed the correlation threshold
# - along with their correlation values
#
# NOTE:
# Bacteria names are manually assigned based on the circos output order.
# This was done to clean up formatting (shortening names, removing underscores) and improve readability for reporting.

colon_results_forexport <- colon_results

colon_bacteria_labels <- c(
  "Bifidobacterium", "DNF00809", "M. Schaedleri",
  "Clostridia vadinBB60", "Clostridium sensu stricto 1",
  "Defluviitaleaceae UCG-011", "Roseburia",
  "Colidextribacter", "NK4A214", "UCG-005"
)

colon_repeat_counts <- c(4, 3, 4, 1, 3, 1, 3, 4, 1, 3)

# Assign cleaned bacteria names
colon_results_forexport$bacteria <- rep(colon_bacteria_labels,
                                        times = colon_repeat_counts)

# Sort for readability
colon_results_forexport <- colon_results_forexport[
  order(colon_results_forexport$metabolite), ]

# Export results
write_xlsx(colon_results_forexport,
           "outputs/colon_correlations.xlsx")

# =========================
# 11. RE-RUN MODEL WITH FILTERED FEATURES (FOR PRESENTATION PURPOSES)
# =========================

colon_keep_metabolites <- unique(colon_results$metabolite)
colon_keep_bacteria <- unique(colon_results$bacteria)

colon_metabolites_filt <- colon_metabolites[
  , colnames(colon_metabolites) %in% colon_keep_metabolites]

colon_bacteria_filt2 <- colon_bacteria[
  , colnames(colon_bacteria) %in% colon_keep_bacteria]

colnames(colon_metabolites_filt) <- c(
  "Cl4b OH-PCB sulfate-1", "Cl4b OH-PCB sulfate-2",
  "Cl4b OH-PCB sulfate-3", "Cl4b OH-PCB sulfate-4",
  "Cl4b diOH-PCB-3"
)

colnames(colon_bacteria_filt2) <- colon_bacteria_labels

colon_final_data <- list(
  Bacteria = colon_bacteria_filt2,
  Metabolites = colon_metabolites_filt
)

colon_final_model <- block.splsda(
  X = colon_final_data,
  Y = colon_Y,
  design = colon_design,
  ncomp = 2,
  scale = TRUE
)

colon_final_circos <- circosPlot(
  colon_final_model,
  cutoff = cor_threshold,
  size.labels = 1,
  size.variables = 1,
  legend = FALSE
)
