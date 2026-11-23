##scripts/03_aboveground_SEM.R
#Test the links between coexistence mechanisms and aboveground functions in SEMs

library(lme4)
library(lmerTest)
library(lavaan)
library(pbapply)
library(corrplot)
library(ggplot2)
library(patchwork)
library(corrplot)
library(dplyr)
library(tidyr)
library(purrr)
library(broom)
library(stringr)

source("functions/useful SEM partial plot functions.R")
source("functions/useful SEM constrain functions.R")

head(df_coexistence_functions2)
scalevars_all_functions <-df_coexistence_functions2[, c("SD", "sownCWM_SLA", "sownMPD_SLA", "sownCWM_LDMC", "sownMPD_LDMC", "N", "F", "Pred.ND", "Pred.FD", "Pred.Indirect",
                                                        "obs.above.biomass", "NE.above.biomass", "obs.pathogen", "NE.pathogen", "obs.herbivory", "NE.herbivory", 
                                                        "obs.belowground_biomass","NE.belowground_biomass", "obs.soil_respiration", "NE.soil_respiration", "obs.Bglucosidase","NE.Bglucosidase", "obs.Phosphatase", "NE.Phosphatase",
                                                        "obs.organic.matter", "NE.organic.matter","obs.soil.feeding.rate", "NE.soil.feeding.rate", "obs.decomposition_rate", "NE.decomposition_rate")]

scalevars_all_functions1 <- scale(scalevars_all_functions)

cat.vars2 <- df_coexistence_functions2[,c("Plot_Nr", "Block", "composition", "N" ,"F")]
cat.vars2$Treatment[cat.vars2$N==0&cat.vars2$F==0] <- "control"
cat.vars2$Treatment[cat.vars2$N==1&cat.vars2$F==0] <- "nitrogen"
cat.vars2$Treatment[cat.vars2$N==0&cat.vars2$F==1] <- "fungicide"
cat.vars2$Treatment[cat.vars2$N==1&cat.vars2$F==1] <- "NF"

Bioscaled_all_functions <- cbind(cat.vars2, scalevars_all_functions1)
Bioscaled_all_functions$Treatment<-as.factor(Bioscaled_all_functions$Treatment)
head(Bioscaled_all_functions)

##Multigroup SEM across four treatments
##model string for the net effect of aboveground functions
model_string_net.above.functions <- '
NE.above.biomass ~ Pred.ND + Pred.FD + Pred.Indirect    
NE.pathogen ~ Pred.ND + Pred.FD + Pred.Indirect + NE.above.biomass
NE.herbivory ~ Pred.ND + Pred.FD + Pred.Indirect + NE.above.biomass
Pred.ND ~ Pred.Indirect

Pred.FD~~Pred.ND
Pred.FD~~Pred.Indirect
'
fituw_net.above_functions <- sem(model_string_net.above.functions, data = Bioscaled_all_functions,  group = "Treatment", fixed.x = FALSE)
fitMeasures(fituw_net.above_functions, c("chisq","df","pvalue","cfi","rmsea","srmr"))## cfi:1 rmsea:0, srmr0
summary(fituw_net.above_functions, standardized =TRUE, rsquare=TRUE)
modificationIndices(fituw_net.above_functions, sort.=TRUE, minimum.value=10)[1:10,]
sort.pars(fituw_net.above_functions, response = "NE.above.biomass", group.names = unique(Bioscaled_all_functions$Treatment))
sort.pars(fituw_net.above_functions, response = "NE.pathogen", group.names = unique(Bioscaled_all_functions$Treatment))
sort.pars(fituw_net.above_functions, response = "NE.herbivory", group.names = unique(Bioscaled_all_functions$Treatment))

##now I need to constrain the SEM model
constrain_fituw_net.above_functions <- test_stepwise_constraints_cfa(fituw_net.above_functions, Bioscaled_all_functions)
constrain_fituw_net.above_functions$final_fit
best_string_confituw_net.above_functions <- constrain_fituw_net.above_functions$final_model_string

confituw_net.above_functions <- sem(unlist(best_string_confituw_net.above_functions), data = Bioscaled_all_functions,  group = "Treatment", fixed.x = FALSE)
summary(confituw_net.above_functions, standardized =TRUE, rsquare=TRUE)
fitmeasures(confituw_net.above_functions, c("chisq","df","pvalue","chisq","df","pvalue", "cfi","rmsea","srmr"))## cfi:0.91 rmsea:0.12, srmr0.09
sort.pars(confituw_net.above_functions, response = "NE.above.biomass", group.names = unique(Bioscaled_all_functions$Treatment))
sort.pars(confituw_net.above_functions, response = "NE.pathogen", group.names = unique(Bioscaled_all_functions$Treatment))
sort.pars(confituw_net.above_functions, response = "NE.herbivory", group.names = unique(Bioscaled_all_functions$Treatment))
sort.pars(confituw_net.above_functions, response = "Pred.ND", group.names = unique(Bioscaled_all_functions$Treatment))

#Constrain model mannually
#Pred.ND on pathogen.infection N and No N
mcs1_net.above.funs <- constrain_path_cfa(confituw_net.above_functions, "NE.pathogen ~ Pred.ND", coef_name = "coef244N", groups_constrain = c(1,4))
fc1a_net.above.funs <- sem(mcs1_net.above.funs, data = Bioscaled_all_functions, group = "Treatment", fixed.x = FALSE)
mcs2_net.above.funs <- constrain_path_cfa(fc1a_net.above.funs, "NE.pathogen ~ Pred.ND", coef_name = "coef244NoN", groups_constrain = c(2,3))
fc1_net.above.funs <- sem(mcs2_net.above.funs, data = Bioscaled_all_functions, group = "Treatment", fixed.x = FALSE)
extract_paths_cfa(fc1_net.above.funs)
lavTestLRT(fc1_net.above.funs, confituw_net.above_functions)#accepted
fitmeasures(fc1_net.above.funs, c("chisq","df","pvalue","chisq","df","pvalue", "cfi","rmsea","srmr"))## cfi:0.91 rmsea:0.11, srmr0.10
sort.pars(fc1_net.above.funs, response = "NE.pathogen", group.names = unique(Bioscaled_all_functions$Treatment))
sort.pars(fc1_net.above.funs, response = "Pred.ND", group.names = unique(Bioscaled_all_functions$Treatment))

#Pred.Indirect on Pred.ND F and No F
mcs3_net.above.funs <- constrain_path_cfa(fc1_net.above.funs, "Pred.ND ~ Pred.Indirect", coef_name = "coef245F", groups_constrain = c(1,2))
fc2a_net.above.funs <- sem(mcs3_net.above.funs, data = Bioscaled_all_functions, group = "Treatment", fixed.x = FALSE)
mcs4_net.above.funs <- constrain_path_cfa(fc2a_net.above.funs, "Pred.ND ~ Pred.Indirect", coef_name = "coef245NoF", groups_constrain = c(3,4))
fc2_net.above.funs <- sem(mcs4_net.above.funs, data = Bioscaled_all_functions, group = "Treatment", fixed.x = FALSE)
extract_paths_cfa(fc2_net.above.funs)
lavTestLRT(fc1_net.above.funs, fc2_net.above.funs)#accepted
fitmeasures(fc2_net.above.funs, c("chisq","df","pvalue","chisq","df","pvalue", "cfi","rmsea","srmr"))## cfi:0.92 rmsea:0.10, srmr0.10
##Use this SEM as output for the aboveground functions.
sort.pars(fc2_net.above.funs, response = "NE.pathogen", group.names = unique(Bioscaled_all_functions$Treatment))
sort.pars(fc2_net.above.funs, response = "NE.herbivory", group.names = unique(Bioscaled_all_functions$Treatment))
sort.pars(fc2_net.above.funs, response = "NE.above.biomass", group.names = unique(Bioscaled_all_functions$Treatment))
sort.pars(fc2_net.above.funs, response = "Pred.ND", group.names = unique(Bioscaled_all_functions$Treatment))
summary(fc2_net.above.funs, standardized =TRUE, rsquare=TRUE)

##cfi in fc2_net.above.funs is a bit low though
score_tests_1 <- lavTestScore(fc2_net.above.funs, univariate = TRUE, epc = TRUE)
# Joint test of equality constraints
score_tests_1$test
# Individual constraints, ordered by their score-test statistic
score_tests_1$uni[order(score_tests_1$uni$X2, decreasing = TRUE),]
pt_1 <- parTable(fc2_net.above.funs)
pt_1[pt_1$op %in% c("~", "~~"), c("lhs", "op", "rhs", "group", "label", "plabel", "est", "se")]
# As the constrained SEM for aboveground functions are a bit poor in model fits
# First change the constrain of NE.herbivory~NE.biomass F and NoF
paths_above <- extract_paths_cfa(fc2_net.above.funs)

# Group order: NF, fungicide, control, nitrogen
new_labels_1 <- c("biomass_herb_N","biomass_herb_NoN","biomass_herb_NoN","biomass_herb_N")
for (g in seq_along(paths_above)) {
  paths_above[[g]] <- gsub("NE.above.biomasscoef_28", new_labels[g], paths_above[[g]], fixed = TRUE
  )
}
model_string_above_N <- paste(vapply(
    seq_along(paths_above),
    function(g) {
      paste0("group: ", g, "\n",
        paste(paths_above[[g]], collapse = "\n")
      )
    },
    character(1)
  ),
  collapse = "\n\n"
)

cat(model_string_above_N)
fc3_net.above.funs <- sem(model_string_above_N, data = Bioscaled_all_functions,  group = "Treatment", fixed.x = FALSE)
lavTestLRT(fc2_net.above.funs, fc3_net.above.funs)#reverse the constraining did not improve SEM fit significantly, so rejected the this.
fitmeasures(fc3_net.above.funs, c("chisq","df","pvalue","chisq","df","pvalue", "cfi","rmsea","srmr"))## cfi:0.936 rmsea:0.095, srmr0.0.098
sort.pars(fc3_net.above.funs, response = "NE.pathogen", group.names = unique(Bioscaled_all_functions$Treatment))
sort.pars(fc3_net.above.funs, response = "NE.herbivory", group.names = unique(Bioscaled_all_functions$Treatment))
sort.pars(fc3_net.above.funs, response = "NE.above.biomass", group.names = unique(Bioscaled_all_functions$Treatment))
sort.pars(fc3_net.above.funs, response = "Pred.ND", group.names = unique(Bioscaled_all_functions$Treatment))
summary(fc3_net.above.funs, standardized =TRUE, rsquare=TRUE)

##reverse another path
paths_above2 <- extract_paths_cfa(fc2_net.above.funs)
# Group order: NF, fungicide, control, nitrogen
new_labels_2 <- c("biomass_path_F","biomass_path_F","biomass_path_NoF","biomass_path_NoF")
for (g in seq_along(paths_above2)) {
  paths_above2[[g]] <- gsub("NE.above.biomasscoef_32", new_labels_2[g], paths_above2[[g]], fixed = TRUE
  )
}
model_string_above_N_F <- paste(vapply(
  seq_along(paths_above2),
  function(g) {
    paste0("group: ", g, "\n",
           paste(paths_above2[[g]], collapse = "\n")
    )
  },
  character(1)
),
collapse = "\n\n"
)
cat(model_string_above_N_F)

fc4_net.above.funs <- sem(model_string_above_N_F, data = Bioscaled_all_functions,  group = "Treatment", fixed.x = FALSE)
lavTestLRT(fc2_net.above.funs, fc4_net.above.funs)#improved significantly, so accepted
fitmeasures(fc4_net.above.funs, c("chisq","df","pvalue","chisq","df","pvalue", "cfi","rmsea","srmr"))
##p:0.272, cfi:0.965 rmsea:0.070, srmr0.089 (improved)
sort.pars(fc4_net.above.funs, response = "NE.pathogen", group.names = unique(Bioscaled_all_functions$Treatment))
sort.pars(fc4_net.above.funs, response = "NE.herbivory", group.names = unique(Bioscaled_all_functions$Treatment))
sort.pars(fc4_net.above.funs, response = "NE.above.biomass", group.names = unique(Bioscaled_all_functions$Treatment))
sort.pars(fc4_net.above.funs, response = "Pred.ND", group.names = unique(Bioscaled_all_functions$Treatment))
summary(fc4_net.above.funs, standardized =TRUE, rsquare=TRUE)
##SEM figure made in Adobe Illustrator


####standarized effect sizes and partial plots####
fit_above_no_fac <- fc4_net.above.funs
glabels_no_fac <- lavInspect(fit_above_no_fac, "group.label")

response_labels_above <- c(
  "NE.above.biomass" = "Aboveground biomass",
  "NE.pathogen"     = "Pathogen infection",
  "NE.herbivory"    = "Herbivory"
)

predictor_labels_above <- c(
  "Pred.ND"          = "ND",
  "Pred.FD"          = "FD",
  "Pred.Indirect"    = "Indirect",
  "NE.above.biomass" = "Biomass"
)

plot_above_no_fac <- standardizedSolution(
  fit_above_no_fac,
  type = "std.all",
  ci = TRUE,
  level = 0.95
) %>%
  filter(
    op == "~",
    lhs %in% names(response_labels_above),
    rhs %in% names(predictor_labels_above)
  ) %>%
  mutate(
    Treatment = factor(
      glabels_no_fac[group],
      levels = c("control", "fungicide", "nitrogen", "NF"),
      labels = c(
        "Control", "Fungicide",
        "Nitrogen", "Nitrogen + fungicide"
      )
    ),
    
    Response = unname(response_labels_above[lhs]),
    
    Predictor = factor(
      unname(predictor_labels_above[rhs]),
      levels = c("ND", "FD", "Indirect", "Biomass")
    ),
    
    point_type = case_when(
      is.na(pvalue) ~ "p unavailable",
      pvalue < 0.10 ~ "p < 0.10",
      TRUE          ~ "p >= 0.10"
    )
  )

response_order_top_to_bottom_above <- c(
  "Aboveground biomass",
  "Pathogen infection",
  "Herbivory"
)

response_order_bottom_to_top_above <- rev(
  response_order_top_to_bottom_above
)

plot_above_no_fac <- plot_above_no_fac %>%
  mutate(
    Response = factor(
      Response,
      levels = response_order_bottom_to_top_above
    ),
    
    y_base = as.numeric(Response),
    
    y_offset = case_when(
      Predictor == "ND"       ~  0.27,
      Predictor == "FD"       ~  0.09,
      Predictor == "Indirect" ~ -0.09,
      Predictor == "Biomass"  ~ -0.27
    ),
    
    y_pos = y_base + y_offset
  )

effect_cols_above <- c(
  "ND"       = "#79A9CC",
  "FD"       = "#E5B879",
  "Indirect" = "grey",
  "Biomass"  = "#95AD80"
)

effect_labels_above <- c(
  "ND"       = "Niche differences",
  "FD"       = "Competitive ability differences",
  "Indirect" = "Indirect interactions",
  "Biomass"  = "Aboveground biomass"
)

x_values_above_no_fac <- c(
  plot_above_no_fac$est.std,
  plot_above_no_fac$ci.lower,
  plot_above_no_fac$ci.upper
)

x_values_above_no_fac <- x_values_above_no_fac[
  is.finite(x_values_above_no_fac)
]

x_lim_above_no_fac <- max(c(0, abs(x_values_above_no_fac)))
x_lim_above_no_fac <- if (x_lim_above_no_fac > 0) {
  x_lim_above_no_fac * 1.05
} else {
  1
}

# -----------------------------
# 4. Plot
# -----------------------------
above_functions_plot_no_fac <- ggplot(
  plot_above_no_fac,
  aes(x = est.std, y = y_pos)
) +
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    color = "black",
    linewidth = 0.5
  ) +
  
  geom_segment(
    aes(
      x = ci.lower,
      xend = ci.upper,
      yend = y_pos,
      color = Predictor
    ),
    linewidth = 0.9,
    alpha = 1,
    show.legend = FALSE
  ) +
  
  # Open points: p >= 0.10 or unavailable
  geom_point(
    data = filter(plot_above_no_fac, point_type != "p < 0.10"),
    aes(color = Predictor),
    shape = 21,
    fill = "white",
    size = 2.8,
    stroke = 1.2,
    show.legend = FALSE
  ) +
  
  # Filled points: p < 0.10
  geom_point(
    data = filter(plot_above_no_fac, point_type == "p < 0.10"),
    aes(color = Predictor, fill = Predictor),
    shape = 21,
    size = 2.8,
    stroke = 1.2,
    show.legend = FALSE
  ) +
  
  # Predictor legend
  geom_point(
    aes(color = Predictor),
    shape = 16,
    alpha = 0,
    size = 2.8,
    show.legend = TRUE
  ) +
  
  facet_wrap(~ Treatment, nrow = 1, drop = FALSE) +
  
  coord_cartesian(
    xlim = c(-x_lim_above_no_fac, x_lim_above_no_fac)
  ) +
  
  scale_y_continuous(
    breaks = seq_along(response_order_bottom_to_top_above),
    labels = response_order_bottom_to_top_above,
    expand = expansion(add = c(0.4, 0.4))
  ) +
  
  scale_color_manual(
    values = effect_cols_above,
    limits = names(effect_cols_above),
    breaks = names(effect_cols_above),
    labels = unname(effect_labels_above[names(effect_cols_above)]),
    drop = FALSE
  ) +
  
  scale_fill_manual(
    values = effect_cols_above,
    limits = names(effect_cols_above),
    guide = "none"
  ) +
  
  guides(
    color = guide_legend(
      nrow = 2,
      byrow = TRUE,
      override.aes = list(alpha = 1, shape = 16, size = 3)
    )
  ) +
  
  labs(
    x = "Standardized direct path coefficient",
    y = NULL,
    color = NULL
  ) +
  
  theme_bw() +
  theme(
    panel.grid = element_blank(),
    strip.background = element_blank(),
    strip.text = element_text(size = 11, color = "black"),
    axis.title = element_text(size = 11, color = "black"),
    axis.text = element_text(size = 10, color = "black"),
    legend.position = "bottom",
    legend.text = element_text(size = 10),
    panel.spacing.x = grid::unit(0.8, "lines")
  )

above_functions_plot_no_fac
#ggsave('figures/above_functions_plot_no_fac.pdf', above_functions_plot_no_fac, width=8.5, height=4.4)

##partial plots
final_model_net.above_fit <- fc4_net.above.funs
# split data by group (treatment)
Bio_list_all_functions <- split(Bioscaled_all_functions, Bioscaled_all_functions$Treatment)
Bio_list_all_functions_unscaled <- split(scalevars_all_functions, interaction(scalevars_all_functions$N, scalevars_all_functions$F, sep = "_"))

names(Bio_list_all_functions_unscaled)
names(Bio_list_all_functions_unscaled) <- c("Control", "Nitrogen", "Fungicide", "NF")
Bio_list_all_functions_unscaled <- Bio_list_all_functions_unscaled[c("Control","Fungicide","NF","Nitrogen")]#order as the same 
# --- partial residuals for your predictors ---
names(Bio_list_all_functions)
group_labels <- c("control", "fungicide", "NF", "nitrogen")
cols <- c(nitrogen  = "#336699", fungicide  = "#990000", control  = "grey40", NF = "purple")
cols_use <- cols[group_labels]
## Keep model residuals from scaled fit (Effects of niche differences on NE.above.biomass)
pr_Omega_NE.above.biomass <- part.res.sem(final_model_net.above_fit, c("Pred.ND"), "NE.above.biomass", Bio_list_all_functions,
                                          groups = 1:length(Bio_list_all_functions), level = 1)#
names(pr_Omega_NE.above.biomass$partial_residuals) <- names(Bio_list_all_functions)

plot.res.sem3_1(fit_data = Bio_list_all_functions_unscaled, pred_term = "Pred.ND",
                residual_list = pr_Omega_NE.above.biomass, 
                cols = cols_use, alpha = 0.8, group_labels = c("control",  "fungicide",  "NF",  "nitrogen"),
                group_combinations = list(c(1,2,3,4)), 
                show_group_labels = FALSE,
                xlab = "Niche differences", ylab = "Net aboveground biomass", 
                pch = 21, cex = 1.1, lwd = 0.5, lty=1)

pr_Omega_NE.pathogen <- part.res.sem(final_model_net.above_fit, c("Pred.ND"), "NE.pathogen", Bio_list_all_functions,
                                     groups = 1:length(Bio_list_all_functions), level = 1)
names(pr_Omega_NE.pathogen$partial_residuals) <- names(Bio_list_all_functions)

plot.res.sem3_1(fit_data = Bio_list_all_functions_unscaled, pred_term = "Pred.ND", 
                residual_list = pr_Omega_NE.pathogen,
                cols = cols_use, alpha = 0.8,
                xlab = "Niche differences", ylab = "Net pathogen infection", 
                group_labels = c("control", "fungicide", "NF", "Nitrogen"),
                combined_line_col = c("#99CCFF","#99CCFF"),
                group_combinations = list(c(1,2),c(3,4)),
                show_regression = c(TRUE, FALSE),
                show_group_labels = FALSE,
                pch = 21, cex = 1.1, lwd = 0.5, lty=2)#as in SEM the relationship was only without N, showing one regression

pr_Omega_NE.herbivory <- part.res.sem(final_model_net.above_fit, c("Pred.ND"), "NE.herbivory", Bio_list_all_functions,
                                      groups = 1:length(Bio_list_all_functions), level = 1)
names(pr_Omega_NE.herbivory$partial_residuals) <- names(Bio_list_all_functions)

plot.res.sem3_1(Bio_list_all_functions_unscaled, "Pred.ND", residual_list = pr_Omega_NE.herbivory,
                cols = cols_use, alpha = 0.8,
                xlab = "Niche differences", ylab = "Net herbivory damage", 
                group_labels = c("control",  "fungicide",  "NF",  "nitrogen"),
                show_regression = c(T, T, F, F),
                show_group_labels = FALSE,
                pch = 21, cex = 1.1, lwd = 0.5, lty=1)

pr_ind_NE.herbivory <- part.res.sem(final_model_net.above_fit, c("Pred.Indirect"), "NE.herbivory", Bio_list_all_functions,
                                    groups = 1:length(Bio_list_all_functions), level = 1)
names(pr_ind_NE.herbivory$partial_residuals) <- names(Bio_list_all_functions)

plot.res.sem3_1(Bio_list_all_functions_unscaled, "Pred.Indirect", residual_list = pr_ind_NE.herbivory,
                cols = cols_use, alpha = 0.8,
                xlab = "Overall importance of indirect interactions", ylab = "Net herbivory damage", 
                group_labels = c("Control",  "fungcide",  "NF",  "nitrogen"),
                show_regression = c(F, T, F, F),
                show_group_labels = FALSE,
                pch = 21, cex = 1.1, lwd = 0.5, lty=1)

pr_theta_NE.herbivory <- part.res.sem(final_model_net.above_fit, c("Pred.FD"), "NE.herbivory", Bio_list_all_functions,
                                      groups = 1:length(Bio_list_all_functions), level = 1)
names(pr_theta_NE.herbivory$partial_residuals) <- names(Bio_list_all_functions)

plot.res.sem3_1(fit_data = Bio_list_all_functions_unscaled, pred_term = "Pred.FD",
                residual_list = pr_theta_NE.herbivory, 
                cols = cols_use, alpha = 0.8, group_labels = c("control",  "fungicide",  "NF",  "nitrogen"),
                group_combinations = list(c(1,2,3,4)), 
                show_group_labels = FALSE,
                xlab = "Competitive ability differences", ylab = "Net herbivory damage", 
                combined_line_col = c("black"), pch = 21, cex = 1.1, lwd = 0.5, lty=1)

#####
panel_label <- function(label, x = 0.03, y = 0.97) {
  text(x = grconvertX(x, from = "nfc", to = "user"),
    y = grconvertY(y, from = "nfc", to = "user"),
    labels = label,
    adj = c(0, 1),
    xpd = NA,
    cex = 1.2,
    font = 1
  )
}
pdf("figures/Fig.S1_SEM_partial_residuals_above_functions.pdf", width = 9, height = 7)

par(mfrow = c(2,2),      # 2 rows × 3 columns
    mar = c(4,4,1.5,1),  # margins
    oma = c(0,0,0,0))

## Panel 1
plot.res.sem3_1(fit_data = Bio_list_all_functions_unscaled, pred_term = "Pred.ND",
                residual_list = pr_Omega_NE.above.biomass, 
                cols = cols_use, alpha = 0.8, group_labels = c("control",  "fungicide",  "NF",  "nitrogen"),
                group_combinations = list(c(1,2,3,4)), 
                show_group_labels = FALSE,
                xlab = "Niche differences", ylab = "Net aboveground biomass", 
                pch = 21, cex = 1.1, lwd = 0.5, lty=1)
panel_label("A")
## Panel 2
plot.res.sem3_1(fit_data = Bio_list_all_functions_unscaled, pred_term = "Pred.ND", 
                residual_list = pr_Omega_NE.pathogen,
                cols = cols_use, alpha = 0.8,
                xlab = "Niche differences", ylab = "Net pathogen infection", 
                group_labels = c("control", "fungicide", "NF", "Nitrogen"),
                combined_line_col = c("#99CCFF","#99CCFF"),
                group_combinations = list(c(1,2),c(3,4)),
                show_regression = c(TRUE, FALSE),
                show_group_labels = FALSE,
                pch = 21, cex = 1.1, lwd = 0.5, lty=2)#as in SEM the relationship was only without N, showing one regression
panel_label("B")
## Panel 3
plot.res.sem3_1(Bio_list_all_functions_unscaled, "Pred.ND", residual_list = pr_Omega_NE.herbivory,
                cols = cols_use, alpha = 0.8,
                xlab = "Niche differences", ylab = "Net herbivory damage", 
                group_labels = c("control",  "fungicide",  "NF",  "nitrogen"),
                show_regression = c(T, T, F, F),
                show_group_labels = FALSE,
                pch = 21, cex = 1.1, lwd = 0.5, lty=1)
panel_label("C")
## Panel 4
plot.res.sem3_1(fit_data = Bio_list_all_functions_unscaled, pred_term = "Pred.FD",
                residual_list = pr_theta_NE.herbivory, 
                cols = cols_use, alpha = 0.8, group_labels = c("control",  "fungicide",  "NF",  "nitrogen"),
                group_combinations = list(c(1,2,3,4)), 
                show_group_labels = FALSE,
                xlab = "Competitive ability differences", ylab = "Net herbivory damage", 
                combined_line_col = c("black"), pch = 21, cex = 1.1, lwd = 0.5, lty=1)
panel_label("D")
dev.off()

## Panel 5 (not shown)
plot.res.sem3_1(Bio_list_all_functions_unscaled, "Pred.Indirect", residual_list = pr_ind_NE.herbivory,
                cols = cols_use, alpha = 0.8,
                xlab = "Overall importance of indirect interactions", ylab = "Net herbivory damage", 
                group_labels = c("Control",  "fungcide",  "NF",  "nitrogen"),
                show_regression = c(F, T, F, F),
                show_group_labels = FALSE,
                pch = 21, cex = 1.1, lwd = 0.5, lty=1)
mtext("E", side=3, line=0.2, adj=-0.35, cex=1.2, font=1)
