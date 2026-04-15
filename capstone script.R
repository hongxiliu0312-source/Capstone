# ============================================================
# 0. Environment setup
# ============================================================
setwd('D:/capstone') 

library(readxl); library(dplyr); library(tidyr); library(ggplot2)
library(writexl); library(vegan); library(RColorBrewer)
library(tidyverse); library(tibble)
library(Maaslin2)

# ============================================================
# 1. Differential abundance analysis (Maaslin2)
# ============================================================

# Load metadata and OTU table
metadata <- read_excel("D:/capstone/Maaslin2 for HONGXI 13022026/Maaslin2 for HONGXI 13022026/run file/Gusto 697b microbiome file 12022026.xlsx", sheet="Metadata670") %>% 
  data.frame()
OTU <- read_excel("D:/capstone/Maaslin2 for HONGXI 13022026/Maaslin2 for HONGXI 13022026/run file/Gusto 697b microbiome file 12022026.xlsx", sheet="transposedGENUS") %>% 
  data.frame(check.names = FALSE)

# Set rownames
OTU <- column_to_rownames(OTU, var="GenusNames")
metadata <- column_to_rownames(metadata, var="SampleID")

# Ensure categorical variables are characters
metadata$SubjectID <- as.character(metadata$SubjectID)
metadata$Ethnicity <- as.character(metadata$Ethnicity)
metadata$Child_sex <- as.character(metadata$Child_sex)

# Add breastfeeding covariate
GUSTO_breastfeeding <- read_excel("D:/capstone/GUSTO breastfeeding 040521.xlsx") %>% 
  data.frame()
metadata$BF_Compiled <- GUSTO_breastfeeding$BF_Compiled[match(metadata$SubjectID, GUSTO_breastfeeding$subjectid)]

# Subset data for 24m and 48m analyses
metadata24_24 <- filter(metadata, USED_for_analysis_24stool_24screen==1)
metadata48_48 <- filter(metadata, USED_for_analysis_48Mstool_48Mscreen==1)

# ---------------- Maaslin2: 24m ----------------
Fit_24m <- Maaslin2(
  input_data = OTU,
  input_metadata = metadata24_24,
  min_abundance = 0.0001,
  min_prevalence = 0.1,
  normalization = "TSS",
  output = "24mScreen_24mStool_CPLM_400n",
  transform = "NONE",
  fixed_effects = c("Cont_Screentime_24m", "Ethnicity", "Child_sex", 
                    "Maternal_education_binary", "BF_Compiled", "Reads", "Sequencing_batch"),
  analysis_method = "CPLM",
  reference = c("Ethnicity,Chinese", "Child_sex,Male", 
                "Maternal_education_binary,Low", "Sequencing_batch,batch1")
)

# ---------------- Maaslin2: 48m ----------------
Fit_48m <- Maaslin2(
  input_data = OTU,
  input_metadata = metadata48_48,
  min_abundance = 0.0001,
  min_prevalence = 0.1,
  normalization = "TSS",
  output = "48mScreen_48mStool_CPLM_88n",
  transform = "NONE",
  fixed_effects = c("Cont_Screentime_48m", "Ethnicity", "Child_sex", 
                    "Maternal_education_binary", "BF_Compiled", "Reads", "Sequencing_batch"),
  analysis_method = "CPLM",
  reference = c("Ethnicity,Chinese", "Child_sex,Male", 
                "Maternal_education_binary,Low", "Sequencing_batch,batch1")
)

# ============================================================
# 2. Post-processing Maaslin2 results
# ============================================================

# Adjust p-values (BH) and export
nameoffile <- "24mScreen_24mStool_CPLM_400n"
rsDATA <- read_tsv(paste0(nameoffile, "/all_results.tsv"))

rsDATA <- filter(rsDATA, metadata %in% c("Cont_Screentime_48m", "Cont_Screentime_24m"))
rsDATA$BH_qcrit <- p.adjust(rsDATA$pval, method = "BH")

writexl::write_xlsx(list("24mScreen_24mStool_CPLM_400n" = rsDATA),
                    paste0(nameoffile, "_adjusted.xlsx"))

# # Repeat for 48m
# nameoffile <- "48mScreen_48mStool_CPLM_88n"
# rsDATA <- read_tsv(paste0(nameoffile, "/all_results.tsv"))
# 
# rsDATA <- filter(rsDATA, metadata %in% c("Cont_Screentime_48m", "Cont_Screentime_24m"))
# rsDATA$BH_qcrit <- p.adjust(rsDATA$pval, method = "BH")
# 
# writexl::write_xlsx(list("48mScreen_48mStool_CPLM_88n" = rsDATA),
#                     paste0(nameoffile, "_adjusted.xlsx"))

# ============================================================
# 3. Visualization: significant genera (forest plot)
# ============================================================

library(stringr)
rsDATA_sig <- rsDATA %>%
  filter(pval < 0.05) %>%   
  mutate(
    Genus = str_replace(feature, "^M24_|^M48_", ""),
    sig = BH_qcrit < 0.05   
  ) %>%
  arrange(coef) %>%
  mutate(Genus = factor(Genus, levels = Genus))

ggplot(rsDATA_sig, aes(x = Genus, y = coef, color = sig)) +
  geom_point(size = 3) +
  geom_errorbar(aes(ymin = coef - stderr, ymax = coef + stderr), width = 0.2) +
  coord_flip() +
  scale_color_manual(values = c("TRUE" = "red", "FALSE" = "grey")) +
  labs(
    title = "MaAsLin2 CPLM: Genera (p < 0.05)",
    x = "Bacterial Abundance",
    y = "Regression Coefficient (Estimate)",
    caption = "Error bars = ±SE; red = BH-adjusted significant (q < 0.05)"
  ) +
  theme_minimal(base_size = 13)

# ============================================================
# 4. Linear regression: ST vs brain measures
# ============================================================

# Load and merge datasets
st_main <- read_excel("Maaslin2 for HONGXI 13022026/Maaslin2 for HONGXI 13022026/DatasetwBacteria1237_forHX.xlsx")
GUSTO_breastfeeding <- read_excel("GUSTO breastfeeding 040521.xlsx")

st_main <- st_main %>%
  left_join(GUSTO_breastfeeding, by = c("SubjectID" = "subjectid"))

st_main$BF_Compiled <- as.factor(st_main$BF_Compiled)

library(dplyr)
library(gtsummary)



st_main_clean <- st_main %>%
  mutate(
    sex = factor(CID05SEX, levels = c(1,2), labels = c("Male","Female")),
    ethnicity = factor(MET01SEC, levels = c(1,2,3,4),
                       labels = c("Chinese","Malay","Indian","Others")),
    maternal_education = factor(MEW01EDUC,
                                levels = 1:6,
                                labels = c("No education",
                                           "Primary (PSLE)",
                                           "Secondary (GCE O/N Levels)",
                                           "ITE/NITEC",
                                           "A Levels/Polytechnic/Diploma",
                                           "University (Bachelors/Masters/PhD)")),
    Breast_Feeding = factor(BF_Compiled, levels = 1:3,
                         labels = c("Low/mainly formula", "Mid/mixed", "High/mainly breastfeeding"))
  )


st_main_clean %>%
  select(sex, ethnicity, maternal_education, Breast_Feeding,
         Cont_Screentime_24m, Cont_Screentime_48m) %>%
  tbl_summary(
    label = list(
      Cont_Screentime_24m ~ "Screen time at 24 months (hours/day)",
      Cont_Screentime_48m ~ "Screen time at 48 months (hours/day)"
    )
  )

sum(!is.na(st_main$Cont_Screentime_24m))
sum(!is.na(st_main$Cont_Screentime_48m))

visual_CC_integration <- read_excel("visual_control_integration_SC_slopes_4p5to7p5.xlsx")
EP_CC_SC_integration  <- read_excel("EP-CC_SC_integration_GUSTO_Y6.xlsx")

brain_network_integration <- full_join(visual_CC_integration, EP_CC_SC_integration, by = "subjid")

#gut microbiome data (selected significant genera)
M24SigGenera <- read_excel("Maaslin2 for HONGXI 13022026/Maaslin2 for HONGXI 13022026/M24SigGenera_n400.xlsx")
M48SigGenera <- read_excel("Maaslin2 for HONGXI 13022026/Maaslin2 for HONGXI 13022026/M48SigGenera_n88.xlsx")

library(stringr)

M24SigGenera$SubID <- str_remove(M24SigGenera$SampleID, "-24M$")
M48SigGenera$SubID <- str_remove(M48SigGenera$SampleID, "-48M$")
M24SigGenera <- M24SigGenera[,-1]
M48SigGenera <- M48SigGenera[,-1]

ids_24m <- M24SigGenera$SubID
brain_24m <- brain_network_integration[brain_network_integration$subjid %in% ids_24m, ]
st_24m    <- st_main[st_main$SubjectID %in% ids_24m, ]

ids_48m <- M48SigGenera$SubID
brain_48m <- brain_network_integration[brain_network_integration$subjid %in% ids_48m, ]
st_48m    <- st_main[st_main$SubjectID %in% ids_48m, ]

brain_24m$Cont_Screentime_24m <- st_24m$Cont_Screentime_24m[match(brain_24m$subjid, st_24m$SubjectID)]
brain_24m$CID05SEX   <- as.factor(st_24m$CID05SEX[match(brain_24m$subjid, st_24m$SubjectID)])
brain_24m$MET01SEC   <- as.factor(st_24m$MET01SEC[match(brain_24m$subjid, st_24m$SubjectID)])
brain_24m$MEW01EDUC  <- as.factor(st_24m$MEW01EDUC[match(brain_24m$subjid, st_24m$SubjectID)])
brain_24m$BF_Compiled <- as.factor(st_24m$BF_Compiled[match(brain_24m$subjid, st_24m$SubjectID)])

brain_48m$Cont_Screentime_48m <- st_48m$Cont_Screentime_48m[match(brain_48m$subjid, st_48m$SubjectID)]
brain_48m$CID05SEX   <- as.factor(st_48m$CID05SEX[match(brain_48m$subjid, st_48m$SubjectID)])
brain_48m$MET01SEC   <- as.factor(st_48m$MET01SEC[match(brain_48m$subjid, st_48m$SubjectID)])
brain_48m$MEW01EDUC  <- as.factor(st_48m$MEW01EDUC[match(brain_48m$subjid, st_48m$SubjectID)])
brain_48m$BF_Compiled <- as.factor(st_48m$BF_Compiled[match(brain_48m$subjid, st_48m$SubjectID)])

brain_24m <- brain_24m %>%
  rename(visual_cogcontrol_slope = `Visual-Cognitive Control Slope`)

brain_48m <- brain_48m %>%
  rename(visual_cogcontrol_slope = `Visual-Cognitive Control Slope`)


# ============================================================
# 5. Correlation analysis (Spearman + visualization)
# ============================================================

library(corrplot)
library(Hmisc)
library(GGally)

cor_vars_24 <- brain_24m %>%
  select(visual_cogcontrol_slope, CENxEmo, Cont_Screentime_24m)

cor_result_24 <- rcorr(as.matrix(cor_vars_24), type = "spearman")

ggpairs(
  cor_vars_24,
  columnLabels = c("Visual-CogControl Slope", "EP-CogControl Integration", "Screen Time (24m)"),
  upper = list(continuous = wrap("cor", method = "spearman", size = 4)),
  lower = list(continuous = wrap("smooth", alpha = 0.3, color = "steelblue")),
  diag  = list(continuous = wrap("densityDiag", fill = "steelblue", alpha = 0.5))
) +
  theme_bw() +
  labs(title = "Brain Network Integration & Screen Time Correlations")

cor_vars_48 <- brain_48m %>%
  select(visual_cogcontrol_slope, CENxEmo, Cont_Screentime_48m)

cor_result_48 <- rcorr(as.matrix(cor_vars_48), type = "spearman")

ggpairs(
  cor_vars_48,
  columnLabels = c("Visual-CogControl Slope", "EP-CogControl Integration", "Screen Time (48m)"),
  upper = list(continuous = wrap("cor", method = "spearman", size = 4)),
  lower = list(continuous = wrap("smooth", alpha = 0.3, color = "steelblue")),
  diag  = list(continuous = wrap("densityDiag", fill = "steelblue", alpha = 0.5))
) +
  theme_bw() +
  labs(title = "Brain Network Integration & Screen Time Correlations")

# ============================================================
# 6. Regression models (ST → brain)
# ============================================================

lm_visual_24 <- lm(visual_cogcontrol_slope ~ Cont_Screentime_24m + CID05SEX + MET01SEC + MEW01EDUC + BF_Compiled, data = brain_24m)
lm_EP_24     <- lm(CENxEmo ~ Cont_Screentime_24m + CID05SEX + MET01SEC + MEW01EDUC + BF_Compiled, data = brain_24m)

lm_visual_48 <- lm(visual_cogcontrol_slope ~ Cont_Screentime_48m + CID05SEX + MET01SEC + MEW01EDUC + BF_Compiled, data = brain_48m)
lm_EP_48     <- lm(CENxEmo ~ Cont_Screentime_48m + CID05SEX + MET01SEC + MEW01EDUC + BF_Compiled, data = brain_48m)

summary(lm_visual_24)
summary(lm_EP_24)

summary(lm_visual_48)
summary(lm_EP_48)

# ============================================================
# 7. Scatter plots with LM results (24m only)
# ============================================================

library(ggplot2)

get_lm_label <- function(model, var_name = "Cont_Screentime_24m") {
  sm <- summary(model)
  coef_tab <- sm$coefficients
  
  beta <- coef_tab[var_name, "Estimate"]
  pval <- coef_tab[var_name, "Pr(>|t|)"]
  r2   <- sm$r.squared
  
  p_text <- ifelse(pval < 0.001, "< 0.001", paste0("= ", round(pval, 3)))
  
  label <- paste0(
    "Adjusted LM\n",
    "β = ", round(beta, 3), "\n",
    "p ", p_text, "\n",
    "R² = ", round(r2, 3)
  )
  
  return(label)
}

label_ep24 <- get_lm_label(lm_EP_24)
label_visual24 <- get_lm_label(lm_visual_24)

# ---------------- EPCC vs ST (24m) ----------------
p_ep_24 <- ggplot(brain_24m, aes(x = Cont_Screentime_24m, y = CENxEmo)) +
  geom_point(size = 1.5, alpha = 0.8) +
  geom_smooth(method = "lm", se = TRUE) +
  annotate(
    "text",
    x = Inf, y = Inf,
    label = label_ep24,
    hjust = 1.1, vjust = 1.2,
    size = 4
  ) +
  labs(
    title = "24-Month Screen Time and EP-CC Integration",
    x = "Screen time at 24 months (hours/day)",
    y = "EP-CC integration (CENxEmo)"
  ) +
  theme_minimal(base_size = 13)

p_ep_24

# ---------------- Visual CC vs ST (24m) ----------------
p_visual_24 <- ggplot(brain_24m, aes(x = Cont_Screentime_24m, y = visual_cogcontrol_slope)) +
  geom_point(size = 1.5, alpha = 0.8) +
  geom_smooth(method = "lm", se = TRUE) +
  annotate(
    "text",
    x = Inf, y = Inf,
    label = label_visual24,
    hjust = 1.1, vjust = 1.2,
    size = 4
  ) +
  labs(
    title = "24-Month Screen Time and Visual Cognitive Control Integration",
    x = "Screen time at 24 months (hours/day)",
    y = "Visual cognitive control slope"
  ) +
  theme_minimal(base_size = 13)

p_visual_24

get_coef <- function(model, model_name) {
  result <- as.data.frame(summary(model)$coefficients)
  result$term <- rownames(result)
  result$model <- model_name
  rownames(result) <- NULL
  result[, c("model", "term", "Estimate", "Std. Error", "t value", "Pr(>|t|)")]
}

results_all <- rbind(
  get_coef(lm_visual_24, "24m: ST → Visual-CogControl"),
  get_coef(lm_EP_24,     "24m: ST → EP-CogControl"),
  get_coef(lm_visual_48, "48m: ST → Visual-CogControl"),
  get_coef(lm_EP_48,     "48m: ST → EP-CogControl")
)

plot_data <- results_all %>%
  filter(grepl("Screentime", term)) %>%
  rename(p_value = `Pr(>|t|)`) %>%
  mutate(
    p_value = as.numeric(p_value),
    beta = Estimate,
    se   = `Std. Error`,
    color = case_when(
      p_value < 0.05 ~ "red",
      TRUE           ~ "grey60"
    )
  )

ggplot(plot_data, aes(x = model, y = beta)) +
  geom_point(aes(color = color), size = 3) +
  geom_errorbar(aes(
    ymin = beta - se,
    ymax = beta + se,
    color = color
  ), width = 0.3) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
  coord_flip() +
  scale_color_identity() +
  labs(
    title = "Screen Time -> Brain topology network integration",
    x = "",
    y = "Regression Coefficient (Beta ± SE)"
  ) +
  theme_minimal(base_size = 13) +
  theme(
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank()
  )

ggplot(brain_24m, aes(x = Cont_Screentime_24m, y = visual_cogcontrol_slope)) +
  geom_point(alpha = 0.6, color = "black") +
  geom_smooth(method = "lm", color = "red", se = TRUE) +
  labs(
    title = "Screen Time (24m) vs Visual-Cognitive Control Integration",
    x = "Screen Time at 24 months",
    y = "Visual-Cognitive Control Slope"
  ) +
  theme_bw(base_size = 13)

ggplot(brain_48m, aes(x = Cont_Screentime_48m, y = visual_cogcontrol_slope)) +
  geom_point(alpha = 0.6, color = "black") +
  geom_smooth(method = "lm", color = "red", se = TRUE) +
  labs(
    title = "Screen Time (24m) vs Visual-Cognitive Control Integration",
    x = "Screen Time at 24 months",
    y = "Visual-Cognitive Control Slope"
  ) +
  theme_bw(base_size = 13)

# ============================================================
# 7. Bacteria → brain regression screening
# ============================================================

brain_bacteria_24m <- full_join(
  brain_24m,
  M24SigGenera,
  by = c("subjid" = "SubID")
)

bacteria_cols <- colnames(M24SigGenera)[colnames(M24SigGenera) != "SubID"]

# Log-transform bacteria (handle zeros with pseudo-count)
pseudo_eps <- 1e-6

for (bac in bacteria_cols) {
  brain_bacteria_24m[[paste0(bac, "_plog")]] <- 
    log(brain_bacteria_24m[[bac]] + pseudo_eps)
}


# Run LM for each bacterium
results_bacteria <- do.call(rbind, lapply(paste0(bacteria_cols, "_plog"), function(bac) {
  formula <- as.formula(paste("visual_cogcontrol_slope ~", bac, "+ CID05SEX + MET01SEC + MEW01EDUC + BF_Compiled"))
  model <- lm(formula, data = brain_bacteria_24m)
  coef_summary <- summary(model)$coefficients
  
  data.frame(
    bacteria = bac,
    beta     = coef_summary[bac, "Estimate"],
    se       = coef_summary[bac, "Std. Error"],
    t        = coef_summary[bac, "t value"],
    p_value  = coef_summary[bac, "Pr(>|t|)"]
  )
}))

candidate_bacteria <- results_bacteria$bacteria
results_bacteria$BH_qcrit <- p.adjust(results_bacteria$p_value, method = "FDR")

results_bacteria$bacteria <- results_bacteria$bacteria %>%
  str_remove("^M24_") %>%
  str_remove("_plog$")


results_bacteria$Bacteria <- factor(results_bacteria$bacteria,
                                    levels = results_bacteria$bacteria[order(results_bacteria$beta)])



# forest plot 
results_bacteria$sig_group <- ifelse(results_bacteria$p_value < 0.05, "p < 0.05", "ns")

ggplot(results_bacteria, aes(x = Bacteria, y = beta)) +
  geom_point(aes(color = sig_group), size = 3) +
  geom_errorbar(aes(ymin = beta - se, ymax = beta + se, color = sig_group), width = 0.3) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
  coord_flip() +
  scale_color_manual(values = c("p < 0.05" = "red", "ns" = "grey50")) +
  labs(
    title = "Linear regression: 24m Bacteria -> Visual-CogControl Slope",
    x = "Bacterial Abundance",
    y = "Regression Coefficient (Beta ± SE)",
    color = "Significance"
  ) +
  theme_minimal(base_size = 13)

ggplot(brain_bacteria_24m, 
       aes(x = M24_Haemophilus_plog, y = visual_cogcontrol_slope)) +
  geom_point(alpha = 0.6, color = "steelblue") +
  geom_smooth(method = "lm", color = "red", se = TRUE) +
  labs(
    title = "Ruminococcaceae.UCG.014 vs Visual-CogControl Slope",
    x = "Bacterial Abundance",
    y = "Visual-CogControl Slope"
  ) +
  theme_bw(base_size = 13)
# ============================================================
# 8. SEM (mediation: ST → bacteria → brain)
# ============================================================

library(lavaan)
sem_fits <- list() 

data_sem_batch <- brain_bacteria_24m %>%
  select(visual_cogcontrol_slope, Cont_Screentime_24m,
         CID05SEX, MET01SEC, MEW01EDUC, BF_Compiled,
         all_of(candidate_bacteria))



# Convert covariates to numeric for FIML compatibility
data_sem_batch$CID05SEX  <- as.numeric(as.character(data_sem_batch$CID05SEX))
data_sem_batch$MET01SEC  <- as.numeric(as.character(data_sem_batch$MET01SEC))
data_sem_batch$MEW01EDUC <- as.numeric(as.character(data_sem_batch$MEW01EDUC))
data_sem_batch$BF_Compiled <- as.numeric(as.character(data_sem_batch$BF_Compiled))


for (bac_log in candidate_bacteria) {
  
  model_syntax <- paste0('
    ', bac_log, ' ~ a*Cont_Screentime_24m + CID05SEX + MET01SEC + MEW01EDUC + BF_Compiled
    visual_cogcontrol_slope ~ b*', bac_log, ' + c*Cont_Screentime_24m + CID05SEX + MET01SEC + MEW01EDUC + BF_Compiled
    indirect := a*b
    direct   := c
    total    := a*b + c
  ')
  print(paste0("running: ", str_remove(str_remove(bac_log, '^M24_'), '_plog$')))
  
  fit <- sem(
    model_syntax,
    data      = data_sem_batch,
    missing   = "fiml",
    se        = "bootstrap",
    bootstrap = 2000
  )

  sem_fits[[bac_log]] <- fit
}



sem_results_batch <- lapply(names(sem_fits), function(bac) {
  fit <- sem_fits[[bac]]
  
  est <- parameterEstimates(fit, boot.ci.type = "bca.simple")
  
  # Extract key paths
  a_path <- est %>% filter(label == "a")
  b_path <- est %>% filter(label == "b")
  c_path <- est %>% filter(label == "c")
  ind    <- est %>% filter(lhs == "indirect")
  total  <- est %>% filter(lhs == "total")
  
  data.frame(
    Bacteria = bac,
    
    # a path (ST → bacteria) 
    a_est    = a_path$est,
    a_se     = a_path$se,
    a_ci_low = a_path$ci.lower,
    a_ci_high= a_path$ci.upper,
    a_p      = a_path$pvalue,
    
    # b path (bacteria → brain) 
    b_est    = b_path$est,
    b_se     = b_path$se,
    b_ci_low = b_path$ci.lower,
    b_ci_high= b_path$ci.upper,
    b_p      = b_path$pvalue,
    
    # c path (direct) 
    c_est    = c_path$est,
    c_se     = c_path$se,
    c_ci_low = c_path$ci.lower,
    c_ci_high= c_path$ci.upper,
    c_p      = c_path$pvalue,
    
    # indirect effect
    indirect_est     = ind$est,
    indirect_se      = ind$se,
    indirect_p       = ind$pvalue,
    indirect_ci_low  = ind$ci.lower,
    indirect_ci_high = ind$ci.upper,
    
    # total effect
    total_est    = total$est,
    total_ci_low = total$ci.lower,
    total_ci_high= total$ci.upper,
    total_p      = total$pvalue
  )
  
}) %>% bind_rows()

significant_indirect <- sem_results_batch %>%
  filter(!(indirect_ci_low < 0 & indirect_ci_high > 0))

significant_indirect

# visualize specific genus
fit <- sem_fits[["M24_Ruminococcaceae.UCG.014_plog"]]

library('lavaanPlot')

covariates <- c("CID05SEX", "MET01SEC", "MEW01EDUC", "BF_Compiled")

edges <- parameterEstimates(fit)

edge_colors <- ifelse(
  edges$rhs %in% covariates,
  "lightgrey",
  "black"
)


labels_sem <- c(
  # candidate genus
  M24_Collinsella_plog     = "Collinsella",
  M24_Ruminococcaceae.UCG.014_plog = 'Ruminococcaceae.UCG.014',
  M24_Holdemanella_plog = 'Holdemanella',
  
  visual_cogcontrol_slope = "Visual-CogControl slope",
  Cont_Screentime_24m     = "Screen Time (24m)",
  CID05SEX                = "Sex",
  MET01SEC                = "Maternal ethnicity",
  MEW01EDUC               = "Maternal education",
  BF_Compiled             = 'Breast Feeding'

)

# SEM plot
lavaanPlot2(
  fit,
  labels = labels_sem,
  coef_labels = TRUE,
  stars = c("regress"),
  
  node_options = list(
    fontname = "Helvetica",
    shape = "ellipse",
    style = "filled",
    fillcolor = "white"
  ),
  
  edge_options = list(color = "grey")
)



library(ggplot2)

bac <- "Collinsella"

bac_log_col <- paste0('M24_',bac, "_plog")

ggplot(brain_bacteria_24m, aes_string(x = bac_log_col, y = "visual_cogcontrol_slope")) +
  geom_point(alpha = 0.6, color = "steelblue") +
  geom_smooth(method = "lm", color = "red", se = TRUE) +
  labs(
    title = paste0(bac, " vs Visual-CogControl Slope"),
    x = paste0(bac, " (log-transformed, z-scored)"),
    y = "Visual-CogControl Slope"
  ) +
  theme_minimal(base_size = 13)


bac <- "Collinsella"

bac_log_col <- paste0('M24_',bac, "_plog")

ggplot(brain_bacteria_24m, aes_string(x = bac_log_col, y = "Cont_Screentime_24m")) +
  geom_point(alpha = 0.6, color = "steelblue") +
  geom_smooth(method = "lm", color = "red", se = TRUE) +
  labs(
    title = paste0(bac, " vs screen time 24m"),
    x = paste0(bac, " (log-transformed, z-scored)"),
    y = "screen time 24m"
  ) +
  theme_minimal(base_size = 13)


# ============================================================
# 9. Heatmap: bacteria × brain correlations
# ============================================================


library(reshape2)

bacteria_log_cols <- paste0(bacteria_cols, "_log")

brain_bacteria_24m[bacteria_log_cols] <- lapply(
  brain_bacteria_24m[bacteria_cols],
  function(x) as.numeric(scale(log(x + 1e-6)))
)

outcome_cols <- c("visual_cogcontrol_slope", "CENxEmo")

cor_matrix_list  <- list()
pval_matrix_list <- list()

for (outcome in outcome_cols) {
  r_vec <- p_vec <- numeric(length(bacteria_log_cols))
  names(r_vec) <- names(p_vec) <- bacteria_log_cols
  
  for (bac in bacteria_log_cols) {
    df_pair <- brain_bacteria_24m[, c(bac, outcome)]
    df_pair <- df_pair[complete.cases(df_pair), ]
    if (nrow(df_pair) < 5) { r_vec[bac] <- NA; p_vec[bac] <- NA; next }
    r_vec[bac] <- cor(df_pair[[bac]], df_pair[[outcome]], method = "spearman")
    p_vec[bac] <- cor.test(df_pair[[bac]], df_pair[[outcome]], method = "spearman")$p.value
  }
  cor_matrix_list[[outcome]]  <- r_vec
  pval_matrix_list[[outcome]] <- p_vec
}

cor_matrix  <- do.call(cbind, cor_matrix_list)
pval_matrix <- do.call(cbind, pval_matrix_list)
colnames(cor_matrix) <- colnames(pval_matrix) <- c("Visual-CogControl\nSlope", "EP-CogControl\nIntegration")

sig_matrix <- ifelse(pval_matrix < 0.001, "***",
                     ifelse(pval_matrix < 0.01,  "**",
                            ifelse(pval_matrix < 0.05,  "*", "")))

plot_data <- melt(cor_matrix, varnames = c("Bacteria", "Outcome"), value.name = "r") %>%
  left_join(
    melt(sig_matrix, varnames = c("Bacteria", "Outcome"), value.name = "sig"),
    by = c("Bacteria", "Outcome")
  ) %>%
  mutate(Bacteria = str_remove(str_remove(as.character(Bacteria), "^M24_"), "_log$"))

clean_levels <- str_remove(str_remove(
  names(sort(cor_matrix[, 1], decreasing = FALSE)),
  "^M24_"), "_log$"
)
plot_data$Bacteria <- factor(plot_data$Bacteria, levels = clean_levels)

p_heatmap <- ggplot(plot_data, aes(x = Outcome, y = Bacteria, fill = r)) +
  geom_tile(color = "white", linewidth = 0.6) +
  geom_text(aes(label = sig), size = 5, vjust = 0.75, color = "black") +
  scale_fill_gradient2(
    low = "#4575b4", mid = "white", high = "#d73027",
    midpoint = 0, limits = c(-1, 1), name = "Spearman r"
  ) +
  labs(
    title    = "Spearman Correlations: M24 Significant Genera × Brain Network Integration",
    subtitle = "* p<0.05  ** p<0.01  *** p<0.001",
    x = NULL, y = "Bacterial Genus (24-month)",
    caption  = paste0("N = ", nrow(brain_bacteria_24m), " (subjects with ≥2/3 key variables; pairwise complete for each correlation)")
  ) +
  theme_minimal(base_size = 13) +
  theme(
    plot.title    = element_text(face = "bold", size = 13, hjust = 0.5),
    plot.subtitle = element_text(size = 10, hjust = 0.5, color = "grey40"),
    axis.text.x   = element_text(size = 11, face = "bold"),
    axis.text.y   = element_text(size = 10),
    panel.grid    = element_blank()
  )

print(p_heatmap)
