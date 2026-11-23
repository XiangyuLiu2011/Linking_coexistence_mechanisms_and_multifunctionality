##scripts/04_belowground_SEM.R
#Test the links between coexistence mechanisms and belowground functions in SEMs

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

head(Bioscaled_all_functions)

M_cors_below_functions <- cor(
  Bioscaled_all_functions[, c(14:16,18,20,22,24,26,28,30,32,34,36)],
  use = "complete.obs",
  method = "pearson"
)

corrplot::corrplot(
  M_cors_below_functions,
  method = "color",
  col = colorRampPalette(c("blue","white","red"))(200),
  type = "lower",
  order = "hclust",
  addCoef.col = "black",
  number.cex = 0.5,
  tl.cex = 0.55,
  tl.col = "black",
  tl.srt = 45,
  cl.cex = 0.7,
  mar = c(1, 1, 2, 1),
  insig = "blank",
  diag = FALSE,
  addgrid.col = "grey80"
)

##Multigroup SEM across four treatments
##model string for the net effect of belowground functions
model_string_net.below.functions <- '
NE.above.biomass ~ Pred.ND + Pred.FD + Pred.Indirect    
NE.belowground_biomass ~ Pred.ND + Pred.FD + Pred.Indirect + NE.above.biomass
NE.soil_respiration ~ Pred.ND + Pred.FD + Pred.Indirect + NE.above.biomass + NE.belowground_biomass
NE.Bglucosidase ~ Pred.ND + Pred.FD + Pred.Indirect + NE.above.biomass + NE.belowground_biomass
NE.Phosphatase ~ Pred.ND + Pred.FD + Pred.Indirect + NE.above.biomass + NE.belowground_biomass
NE.organic.matter ~ Pred.ND + Pred.FD + Pred.Indirect + NE.above.biomass + NE.belowground_biomass
NE.soil.feeding.rate ~ Pred.ND + Pred.FD + Pred.Indirect + NE.above.biomass + NE.belowground_biomass
NE.decomposition_rate ~ Pred.ND + Pred.FD + Pred.Indirect + NE.above.biomass + NE.belowground_biomass   
Pred.ND ~ Pred.Indirect

Pred.ND~~Pred.FD
Pred.FD~~Pred.Indirect
'
fituw_net.below_functions <- sem(model_string_net.below.functions, data = Bioscaled_all_functions,  group = "Treatment", fixed.x = FALSE, se = "standard")
fitMeasures(fituw_net.below_functions, c("chisq","df","pvalue","cfi","rmsea","srmr"))## cfi:1 rmsea:0 ,srmr0
sort.pars(fituw_net.below_functions, response = "NE.above.biomass", group.names = unique(Bioscaled_all_functions$Treatment))
summary(fituw_net.below_functions, standardized =TRUE, rsquare=TRUE)
##now I need to constrain the SEM model
constrain_fituw_net.below_functions <- test_stepwise_constraints_cfa(fituw_net.below_functions, Bioscaled_all_functions)
constrain_fituw_net.below_functions$final_fit
best_string_confituw_net.below_functions <- constrain_fituw_net.below_functions$final_model_string

confituw_net.below_functions <- sem(unlist(best_string_confituw_net.below_functions), data = Bioscaled_all_functions,  group = "Treatment", fixed.x = FALSE)
summary(confituw_net.below_functions, standardized =TRUE, rsquare=TRUE)
fitmeasures(confituw_net.below_functions, c("chisq","df","pvalue","cfi","rmsea","srmr"))## cfi:0.95 rmsea:0.053, srmr0.115
sort.pars(confituw_net.below_functions, response = "NE.above.biomass",  group.names = unique(Bioscaled_all_functions$Treatment))#ND p<0.10
sort.pars(confituw_net.below_functions, response = "NE.belowground_biomass", group.names = unique(Bioscaled_all_functions$Treatment))#ND p<0.10
sort.pars(confituw_net.below_functions, response = "NE.soil_respiration", group.names = unique(Bioscaled_all_functions$Treatment))#ND p<0.10
sort.pars(confituw_net.below_functions, response = "NE.organic.matter", group.names = unique(Bioscaled_all_functions$Treatment))#ND p<0.10
sort.pars(confituw_net.below_functions, response = "NE.Bglucosidase", group.names = unique(Bioscaled_all_functions$Treatment))#ND p<0.10
sort.pars(confituw_net.below_functions, response = "NE.Phosphatase", group.names = unique(Bioscaled_all_functions$Treatment))#ND p<0.10
sort.pars(confituw_net.below_functions, response = "NE.soil.feeding.rate",group.names = unique(Bioscaled_all_functions$Treatment))#ND p<0.10
sort.pars(confituw_net.below_functions, response = "NE.decomposition_rate", group.names = unique(Bioscaled_all_functions$Treatment))#ND p<0.10
sort.pars(confituw_net.below_functions, response = "Pred.ND", group.names = unique(Bioscaled_all_functions$Treatment))

#Constrain model mannually
#NE.above.biomass on NE.soil.feeding.rate N and No N
mcs1_confituw_below_NE <- constrain_path_cfa(confituw_net.below_functions, "NE.soil.feeding.rate ~ NE.above.biomass", coef_name = "coef245N", groups_constrain = c(1,4))
fc1a_confituw_below_NE <- sem(mcs1_confituw_below_NE, data = Bioscaled_all_functions, group = "Treatment", fixed.x = FALSE)
mcs2_confituw_below_NE <- constrain_path_cfa(fc1a_confituw_below_NE, "NE.soil.feeding.rate ~ NE.above.biomass", coef_name = "coef245NoN", groups_constrain = c(2,3))
fc1_confituw_below_NE<- sem(mcs2_confituw_below_NE, data = Bioscaled_all_functions, group = "Treatment", fixed.x = FALSE)
extract_paths_cfa(fc1_confituw_below_NE)
lavTestLRT(fc1_confituw_below_NE, confituw_net.below_functions)#accepted
sort.pars(fc1_confituw_below_NE, response = "NE.soil.feeding.rate",group.names = unique(Bioscaled_all_functions$Treatment))#ND p<0.10
sort.pars(fc1_confituw_below_NE, response = "NE.decomposition_rate",group.names = unique(Bioscaled_all_functions$Treatment))#ND p<0.10

#NE.below.biomass on NE.decomposition_rate F and No F
mcs3_confituw_below_NE <- constrain_path_cfa(fc1_confituw_below_NE, "NE.decomposition_rate ~ NE.belowground_biomass", coef_name = "coef245F", groups_constrain = c(1,2))
fc2a_confituw_below_NE <- sem(mcs3_confituw_below_NE, data = Bioscaled_all_functions, group = "Treatment", fixed.x = FALSE)
mcs4_confituw_below_NE <- constrain_path_cfa(fc2a_confituw_below_NE, "NE.decomposition_rate ~ NE.belowground_biomass", coef_name = "coef245NoF", groups_constrain = c(3,4))
fc2_confituw_below_NE<- sem(mcs4_confituw_below_NE, data = Bioscaled_all_functions, group = "Treatment", fixed.x = FALSE)
extract_paths_cfa(fc2_confituw_below_NE)
lavTestLRT(fc1_confituw_below_NE, fc2_confituw_below_NE)#accepted
sort.pars(fc2_confituw_below_NE, response = "NE.decomposition_rate",group.names = unique(Bioscaled_all_functions$Treatment))#ND p<0.10

#Pred.ND on NE.decomposition_rate F and No F
mcs5_confituw_below_NE <- constrain_path_cfa(fc2_confituw_below_NE, "NE.decomposition_rate ~ Pred.ND", coef_name = "coef246F", groups_constrain = c(1,2))
fc3a_confituw_below_NE <- sem(mcs5_confituw_below_NE, data = Bioscaled_all_functions, group = "Treatment", fixed.x = FALSE)
mcs6_confituw_below_NE <- constrain_path_cfa(fc3a_confituw_below_NE, "NE.decomposition_rate ~ Pred.ND", coef_name = "coef246NoF", groups_constrain = c(3,4))
fc3_confituw_below_NE<- sem(mcs6_confituw_below_NE, data = Bioscaled_all_functions, group = "Treatment", fixed.x = FALSE)
extract_paths_cfa(fc3_confituw_below_NE)
lavTestLRT(fc3_confituw_below_NE, fc2_confituw_below_NE)#accepted
sort.pars(fc3_confituw_below_NE, response = "NE.above.biomass",  group.names = unique(Bioscaled_all_functions$Treatment))#ND p<0.10
sort.pars(fc3_confituw_below_NE, response = "NE.belowground_biomass", group.names = unique(Bioscaled_all_functions$Treatment))#ND p<0.10
sort.pars(fc3_confituw_below_NE, response = "NE.soil_respiration", group.names = unique(Bioscaled_all_functions$Treatment))#ND p<0.10
sort.pars(fc3_confituw_below_NE, response = "NE.organic.matter", group.names = unique(Bioscaled_all_functions$Treatment))#ND p<0.10
sort.pars(fc3_confituw_below_NE, response = "NE.Bglucosidase", group.names = unique(Bioscaled_all_functions$Treatment))#ND p<0.10
sort.pars(fc3_confituw_below_NE, response = "NE.Phosphatase", group.names = unique(Bioscaled_all_functions$Treatment))#ND p<0.10
sort.pars(fc3_confituw_below_NE, response = "NE.soil.feeding.rate",group.names = unique(Bioscaled_all_functions$Treatment))#ND p<0.10
sort.pars(fc3_confituw_below_NE, response = "NE.decomposition_rate", group.names = unique(Bioscaled_all_functions$Treatment))#ND p<0.10
sort.pars(fc3_confituw_below_NE, response = "Pred.ND", group.names = unique(Bioscaled_all_functions$Treatment))
fitmeasures(fc3_confituw_below_NE, c("chisq","df","pvalue","cfi","rmsea","srmr"))## cfi:0.94, rmsea:0.06 ,srmr0.12
summary(fc3_confituw_below_NE, standardized =TRUE, rsquare=TRUE)

####standarized effect sizes and partial plots####
# -----------------------------
# 1. Extract standardized direct effects
# -----------------------------
glabels <- lavInspect(fc3_confituw_below_NE, "group.label")

std_direct_below <- standardizedSolution(
  fc3_confituw_below_NE,
  ci = TRUE
) %>%
  filter(
    op == "~",
    lhs %in% c(
      "NE.belowground_biomass",
      "NE.soil_respiration",
      "NE.organic.matter",
      "NE.Bglucosidase",
      "NE.Phosphatase",
      "NE.soil.feeding.rate",
      "NE.decomposition_rate"
    ),
    rhs %in% c(
      "Pred.ND",
      "Pred.FD",
      "Pred.Indirect",
      "NE.above.biomass",
      "NE.belowground_biomass"
    )
  ) %>%
  mutate(
    Treatment = glabels[group],
    
    Response = recode(
      lhs,
      "NE.belowground_biomass" = "Root biomass",
      "NE.soil_respiration" = "Soil respiration",
      "NE.organic.matter" = "Soil organic matter",
      "NE.Bglucosidase" = "β-glucosidase",
      "NE.Phosphatase" = "Phosphatase",
      "NE.soil.feeding.rate" = "Soil feeding rate",
      "NE.decomposition_rate" = "Decomposition rate"
    ),
    
    Predictor = recode(
      rhs,
      "Pred.ND" = "Niche differences",
      "Pred.FD" = "Competitive ability differences",
      "Pred.Indirect" = "Indirect interactions",
      "NE.above.biomass" = "Aboveground biomass",
      "NE.belowground_biomass" = "Root biomass"
    ),
    
    point_type = ifelse(pvalue < 0.10, "p < 0.10", "p >= 0.10"),
    point_type = factor(point_type, levels = c("p >= 0.10", "p < 0.10"))
  )

# -----------------------------
# 2. Keep only ND and biomass effects
# -----------------------------
plot_below_ND_biomass <- std_direct_below %>%
  filter(
    Predictor %in% c(
      "Niche differences",
      "Aboveground biomass",
      "Root biomass"
    )
  ) %>%
  mutate(
    Treatment = factor(
      Treatment,
      levels = c("control", "fungicide", "nitrogen", "NF"),
      labels = c(
        "Control",
        "Fungicide",
        "Nitrogen",
        "Nitrogen and fungicide combined"
      )
    ),
    
    Response = factor(
      Response,
      levels = c(
        "Decomposition rate",
        "Soil feeding rate",
        "Phosphatase",
        "β-glucosidase",
        "Soil organic matter",
        "Soil respiration",
        "Root biomass"
      )
    ),
    
    Response_lab = str_wrap(as.character(Response), width = 18),
    
    Predictor = factor(
      Predictor,
      levels = c(
        "Niche differences",
        "Aboveground biomass",
        "Root biomass"
      )
    )
  )

# -----------------------------
# 3. Calculate global mean ± SE across belowground functions
# -----------------------------
# Note: this is a descriptive summary across functions, not a SEM-estimated CI.

plot_below_global_mean <- plot_below_ND_biomass %>%
  group_by(Treatment, Predictor) %>%
  summarise(
    mean_est = mean(est.std, na.rm = TRUE),
    n_fun = sum(!is.na(est.std)),
    sd_est = sd(est.std, na.rm = TRUE),
    se_est = ifelse(n_fun > 1, sd_est / sqrt(n_fun), 0),
    ci.lower = mean_est - se_est,
    ci.upper = mean_est + se_est,
    .groups = "drop"
  ) %>%
  transmute(
    Treatment,
    Predictor,
    est.std = mean_est,
    ci.lower,
    ci.upper,
    Response = "Global mean",
    Response_lab = "Global mean",
    point_type = "global mean",
    n_fun
  )
# -----------------------------
# 4. Combine function-level effects and global means
# -----------------------------

plot_below_all <- bind_rows(
  plot_below_ND_biomass,
  plot_below_global_mean
) %>%
  mutate(
    Response_lab = factor(
      Response_lab,
      levels = c(
        "Global mean",
        str_wrap("Decomposition rate", width = 18),
        str_wrap("Soil feeding rate", width = 18),
        str_wrap("Phosphatase", width = 18),
        str_wrap("β-glucosidase", width = 18),
        str_wrap("Soil organic matter", width = 18),
        str_wrap("Soil respiration", width = 18),
        str_wrap("Root biomass", width = 18)
      )
    ),
    
    Predictor = factor(
      Predictor,
      levels = c(
        "Niche differences",
        "Aboveground biomass",
        "Root biomass"
      )
    )
  )

x_lim2 <- max(
  abs(c(plot_below_all$ci.lower, plot_below_all$ci.upper)),
  na.rm = TRUE
)
pd2 <- position_dodge(width = 0.65)

# -----------------------------
# 5. Plot
# -----------------------------
cols_pred <- c("Niche differences" = "#79A9CC", "Aboveground biomass" = "#95AD80","Root biomass"  = "#D1BC7B")

response_order_top_to_bottom <- c(
  "Root biomass",
  "Soil organic matter",
  "Soil feeding rate",
  "Decomposition rate",
  "Soil respiration",
  "Phosphatase",
  "β-glucosidase",
  "Global mean"
)
response_order_bottom_to_top <- rev(response_order_top_to_bottom)

plot_below_all2 <- plot_below_all %>%
  mutate(
    Response_lab = as.character(Response_lab),
    
    # If labels were wrapped before, recreate clean labels here
    Response_lab = case_when(
      grepl("Root biomass", Response_lab) ~ "Root biomass",
      grepl("Soil organic\nmatter", Response_lab) ~ "Soil organic matter",
      grepl("Soil feeding rate", Response_lab) ~ "Soil feeding rate",
      grepl("Decomposition rate", Response_lab) ~ "Decomposition rate",
      grepl("Soil respiration", Response_lab) ~ "Soil respiration",
      grepl("Phosphatase", Response_lab) ~ "Phosphatase",
      grepl("glucosidase", Response_lab) ~ "β-glucosidase",
      grepl("Global mean", Response_lab) ~ "Global mean",
      TRUE ~ Response_lab
    ),
    
    Response_lab = factor(
      Response_lab,
      levels = response_order_bottom_to_top
    ),
    
    Predictor = factor(
      Predictor,
      levels = c(
        "Niche differences",
        "Aboveground biomass",
        "Root biomass"
      )
    ),
    
    y_base = as.numeric(Response_lab),
    
    # Predictor order from top to bottom within each function:
    # Niche differences highest, aboveground biomass middle, root biomass lowest
    y_offset = case_when(
      Predictor == "Niche differences" ~  0.22,
      Predictor == "Aboveground biomass" ~ 0,
      Predictor == "Root biomass" ~ -0.22
    ),
    
    y_pos = y_base + y_offset
  )

x_lim2 <- max(
  abs(c(plot_below_all2$ci.lower, plot_below_all2$ci.upper)),
  na.rm = TRUE
)

below_ND_biomass_plot <- ggplot(
  plot_below_all2,
  aes(x = est.std, y = y_pos)
) +
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    color = "grey40"
  ) +
  
  # Individual function 95% CIs
  geom_segment(
    data = subset(plot_below_all2, point_type != "global mean"),
    aes(
      x = ci.lower,
      xend = ci.upper,
      y = y_pos,
      yend = y_pos,
      color = Predictor
    ),
    alpha = 0.85,
    linewidth = 0.7
  ) +
  
  # Global mean ± SE
  geom_segment(
    data = subset(plot_below_all2, point_type == "global mean"),
    aes(
      x = ci.lower,
      xend = ci.upper,
      y = y_pos,
      yend = y_pos,
      color = Predictor
    ),
    linewidth = 0.9
  ) +
  
  # Non-significant points: open
  geom_point(
    data = subset(plot_below_all2, point_type == "p >= 0.10"),
    aes(color = Predictor),
    shape = 21,
    fill = "white",
    alpha = 0.85,
    size = 2,
    stroke = 0.8
  ) +
  
  # p < 0.10 points: filled with predictor color
  geom_point(
    data = subset(plot_below_all2, point_type == "p < 0.10"),
    aes(color = Predictor, fill = Predictor),
    shape = 21,
    alpha = 0.85,
    size = 2,
    stroke = 0.8
  ) +
  
  # Global mean points: open, coloured outline
  geom_point(
    data = subset(plot_below_all2, point_type == "global mean"),
    aes(color = Predictor),
    shape = 21,
    fill = "white",
    size = 3,
    stroke = 1,
    alpha = 1
  ) +
  
  facet_wrap(~ Treatment, nrow = 1) +
  scale_x_continuous() +
  coord_cartesian(xlim = c(-x_lim2, 0.75)) +
  scale_y_continuous(
    breaks = seq_along(response_order_bottom_to_top),
    labels = response_order_bottom_to_top,
    expand = expansion(mult = c(0.03, 0.06))
  ) +
  scale_color_manual(
    values = cols_pred,
    breaks = c(
      "Niche differences",
      "Aboveground biomass",
      "Root biomass"
    )
  ) +
  scale_fill_manual(
    values = cols_pred,
    breaks = c(
      "Niche differences",
      "Aboveground biomass",
      "Root biomass"
    )
  ) +
  labs(
    x = "Standardized effects of niche differences and biomass",
    y = "",
    color = "",
    fill = ""
  ) +
  theme_bw() +
  theme(
    panel.grid = element_blank(),
    strip.background = element_blank(),
    strip.text = element_text(size = 11, color = "black"),
    axis.title = element_text(size = 11, color = "black"),
    axis.text = element_text(size = 10, color = "black"),
    legend.position = "bottom"
  )

below_ND_biomass_plot
#ggsave('figures/Fig4.pdf', below_ND_biomass_plot, width=8.5, height=6.4)

#####
##Partial plots for belowground functions
pr_Omega_NE.decomposition_rate <- part.res.sem(fc3_confituw_below_NE, c("Pred.ND"), "NE.decomposition_rate", Bio_list_all_functions,
                                               groups = 1:length(Bio_list_all_functions), level = 1)
names(pr_Omega_NE.decomposition_rate$partial_residuals) <- names(Bio_list_all_functions)

pr_Omega_NE.soil.feeding <- part.res.sem(fc3_confituw_below_NE, c("Pred.ND"), "NE.soil.feeding.rate", Bio_list_all_functions,
                                         groups = 1:length(Bio_list_all_functions), level = 1)
names(pr_Omega_NE.soil.feeding$partial_residuals) <- names(Bio_list_all_functions)


pr_theta_NE.soil.respiration <- part.res.sem(fc3_confituw_below_NE, c("Pred.FD"), "NE.soil_respiration", Bio_list_all_functions,
                                             groups = 1:length(Bio_list_all_functions), level = 1)
names(pr_theta_NE.soil.respiration$partial_residuals) <- names(Bio_list_all_functions)

pr_theta_NE.Phosphatase <- part.res.sem(fc3_confituw_below_NE, c("Pred.FD"), "NE.Phosphatase", Bio_list_all_functions,
                                        groups = 1:length(Bio_list_all_functions), level = 1)
names(pr_theta_NE.Phosphatase$partial_residuals) <- names(Bio_list_all_functions)
##
panel_label <- function(label, x = 0.03, y = 0.97, cex = 1.1) {
  text(
    x = grconvertX(x, from = "nfc", to = "user"),
    y = grconvertY(y, from = "nfc", to = "user"),
    labels = label,
    adj = c(0, 1),
    xpd = NA,
    cex = cex,
    font = 1
  )
}
pdf("figures/Fig.S2_SEM_partial_residuals_below_functions.pdf", width = 8, height = 8)
layout(matrix(1:4, nrow = 2, byrow = TRUE))
par(mar = c(4,4,1.5,1), las = 1)

plot.res.sem3_1(fit_data = Bio_list_all_functions_unscaled, pred_term = "Pred.ND",
                residual_list = pr_Omega_NE.decomposition_rate, 
                cols = cols_use, alpha = 0.8, 
                group_labels = c("control",  "fungicide",  "NF",  "nitrogen"),
                show_group_labels = FALSE,
                group_combinations = list(c(1,4),c(2,3)),
                show_regression = c(F, T),
                xlab = "Niche differences", ylab = "Net decomposition rate",
                combined_line_col = c("#FF6666", "#FF6666"),
                pch = 21, cex = 1.1, lwd = 0.5, lty=1)
panel_label("A")

plot.res.sem3_1(fit_data = Bio_list_all_functions_unscaled, pred_term = "Pred.ND",
                residual_list = pr_Omega_NE.soil.feeding, 
                cols = cols_use, alpha = 0.8, 
                show_group_labels = FALSE,
                group_labels = c("control",  "fungicide",  "NF",  "nitrogen"),
                show_regression = c(F, T, F, T),
                xlab = "Niche differences", ylab = "Net soil feeding rate",
                pch = 21, cex = 1.1, lwd = 0.8, lty=1)
panel_label("B")

plot.res.sem3_1(fit_data = Bio_list_all_functions_unscaled, pred_term = "Pred.FD",
                residual_list = pr_theta_NE.soil.respiration, 
                cols = cols_use, alpha = 0.8, 
                show_group_labels = FALSE,
                group_combinations = list(c(1,2,3, 4)),
                group_labels = c("control",  "fungicide",  "NF",  "nitrogen"),
                show_regression = c(T),combined_line_col = c("black"),
                xlab = "Competitive ability differences", ylab = "Net soil respiration",
                pch = 21, cex = 1.1, lwd = 0.8, lty=1)
panel_label("C")

plot.res.sem3_1(fit_data = Bio_list_all_functions_unscaled, pred_term = "Pred.FD",
                residual_list = pr_theta_NE.Phosphatase, 
                cols = cols_use, alpha = 0.8, 
                group_combinations = list(c(1,2,3,4)),
                group_labels = c("control",  "fungicide",  "NF",  "nitrogen"),
                show_group_labels = FALSE,
                show_regression = c(T),combined_line_col = c("black"),
                xlab = "Competitive ability differences", ylab = "Net soil phosphatase",
                pch = 21, cex = 1.1, lwd = 0.8, lty=1)
panel_label("D")
dev.off()
##
pr_biomass_NE.soil.SOM <- part.res.sem(fc3_confituw_below_NE, c("NE.above.biomass"), "NE.organic.matter", Bio_list_all_functions,
                                       groups = 1:length(Bio_list_all_functions), level = 1)
names(pr_biomass_NE.soil.SOM$partial_residuals) <- names(Bio_list_all_functions)

pr_biomass_NE.soil.respiration <- part.res.sem(fc3_confituw_below_NE, c("NE.above.biomass"), "NE.soil_respiration", Bio_list_all_functions,
                                               groups = 1:length(Bio_list_all_functions), level = 1)
names(pr_biomass_NE.soil.respiration$partial_residuals) <- names(Bio_list_all_functions)

pr_biomass_NE.Phosphatase <- part.res.sem(fc3_confituw_below_NE, c("NE.above.biomass"), "NE.Phosphatase", Bio_list_all_functions,
                                          groups = 1:length(Bio_list_all_functions), level = 1)
names(pr_biomass_NE.Phosphatase$partial_residuals) <- names(Bio_list_all_functions)

pr_biomass_NE.soil.feeding.rate <- part.res.sem(fc3_confituw_below_NE, c("NE.above.biomass"), "NE.soil.feeding.rate", Bio_list_all_functions,
                                                groups = 1:length(Bio_list_all_functions), level = 1)
names(pr_biomass_NE.soil.feeding.rate$partial_residuals) <- names(Bio_list_all_functions)

pr_biomass_NE.soil.feeding.rate2 <- part.res.sem(fc3_confituw_below_NE, c("NE.belowground_biomass"), "NE.soil.feeding.rate", Bio_list_all_functions,
                                                groups = 1:length(Bio_list_all_functions), level = 1)
names(pr_biomass_NE.soil.feeding.rate2$partial_residuals) <- names(Bio_list_all_functions)

pr_biomass_NE.soil.respiration2 <- part.res.sem(fc3_confituw_below_NE, c("NE.belowground_biomass"), "NE.soil_respiration", Bio_list_all_functions,
                                               groups = 1:length(Bio_list_all_functions), level = 1)
names(pr_biomass_NE.soil.respiration2$partial_residuals) <- names(Bio_list_all_functions)

pr_biomass_NE.soil.decomposition <- part.res.sem(fc3_confituw_below_NE, c("NE.belowground_biomass"), "NE.decomposition_rate", Bio_list_all_functions,
                                                groups = 1:length(Bio_list_all_functions), level = 1)
names(pr_biomass_NE.soil.decomposition$partial_residuals) <- names(Bio_list_all_functions)

##
panel_label <- function(label, x = 0.03, y = 0.97, cex = 1.1) {
  text(x = grconvertX(x, from = "nfc", to = "user"),
    y = grconvertY(y, from = "nfc", to = "user"),
    labels = label,
    adj = c(0, 1),
    xpd = NA,
    cex = cex,
    font = 1
  )
}

pdf("figures/Fig.S3_SEM_partial_residuals_below_functions.pdf", width = 12, height = 7)
layout(matrix(c(1, 2, 3, 4, 5, 6, 7, 0),, nrow = 2, byrow = TRUE))
par(mar = c(4,4,1.5,1), las = 1)

plot.res.sem3_1(fit_data = Bio_list_all_functions_unscaled, pred_term = "NE.above.biomass",
                residual_list = pr_biomass_NE.soil.respiration, 
                cols = cols_use, alpha = 0.8, 
                group_labels = c("control",  "fungicide",  "NF",  "nitrogen"),
                show_regression = c(T, T, T, F),
                show_group_labels = FALSE,
                xlab = "Net aboveground biomass", ylab = "Net soil respiration",
                pch = 21, cex = 1.1, lwd = 0.8, lty=1)
panel_label("A")

plot.res.sem3_1(fit_data = Bio_list_all_functions_unscaled, pred_term = "NE.above.biomass",
                residual_list = pr_biomass_NE.soil.feeding.rate, 
                cols = cols_use, alpha = 0.8, 
                group_labels = c("control",  "fungicide",  "NF",  "nitrogen"),
                show_group_labels = FALSE,
                group_combinations = list(c(1,2),c(3,4)),
                show_regression = c(T, T), combined_line_col = c("#99CCFF", "#99CCFF"),
                xlab = "Net aboveground biomass", ylab = "Net soil feeding activity",
                pch = 21, cex = 1.1, lwd = 0.8, lty=c(2,1) )
panel_label("B")

plot.res.sem3_1(fit_data = Bio_list_all_functions_unscaled, pred_term = "NE.above.biomass",
                residual_list = pr_biomass_NE.soil.SOM, 
                cols = cols_use, alpha = 0.8, 
                group_labels = c("control",  "fungicide",  "NF",  "nitrogen"),
                show_regression = c(T, F, T, T),
                show_group_labels = FALSE,
                xlab = "Net aboveground biomass", ylab = "Net soil organic matter",
                pch = 21, cex = 1.1, lwd = 0.8 , lty=1)
panel_label("C")

plot.res.sem3_1(fit_data = Bio_list_all_functions_unscaled, pred_term = "NE.above.biomass",
                residual_list = pr_biomass_NE.Phosphatase, 
                cols = cols_use, alpha = 0.8, 
                group_combinations = list(c(1,2,3,4)),
                group_labels = c("control",  "fungicide",  "NF",  "nitrogen"),
                show_group_labels = FALSE,
                show_regression = c(T),combined_line_col = c("black"),
                xlab = "Net aboveground biomass", ylab = "Net soil Phosphatase activity",
                pch = 21, cex = 1.1, lwd = 0.8, lty=1)
panel_label("D")

plot.res.sem3_1(fit_data = Bio_list_all_functions_unscaled, pred_term = "NE.belowground_biomass",
                residual_list = pr_biomass_NE.soil.respiration2, 
                cols = cols_use, alpha = 0.8, 
                group_labels = c("control",  "fungicide",  "NF",  "nitrogen"),
                show_regression = c(F, T, T, F),
                show_group_labels = FALSE,
                xlab = "Net root biomass", ylab = "Net soil respiration",
                pch = 21, cex = 1.1, lwd = 0.8, lty=1)
panel_label("E")

plot.res.sem3_1(fit_data = Bio_list_all_functions_unscaled, pred_term = "NE.belowground_biomass",
                residual_list = pr_biomass_NE.soil.feeding.rate2, 
                cols = cols_use, alpha = 0.8, 
                group_labels = c("control",  "fungicide",  "NF",  "nitrogen"),
                show_group_labels = FALSE,
                group_combinations = list(c(1,2,3,4)),
                show_regression = c(T), combined_line_col = c("black"),
                xlab = "Net root biomass", ylab = "Net soil feeding activity",
                pch = 21, cex = 1.1, lwd = 0.8, lty=1)
panel_label("F")

plot.res.sem3_1(fit_data = Bio_list_all_functions_unscaled, pred_term = "NE.belowground_biomass",
                residual_list = pr_biomass_NE.soil.decomposition, 
                cols = cols_use, alpha = 0.8, 
                group_labels = c("control",  "fungicide",  "NF",  "nitrogen"),
                group_combinations = list(c(1,4),c(2,3)),
                show_regression = c(T, T), combined_line_col = c("#FF6666", "#FF6666"),
                show_group_labels = FALSE,
                xlab = "Net root biomass", ylab = "Net soil decomposition",
                pch = 21, cex = 1.1, lwd = 0.8, lty=c(2,1))
panel_label("G")
dev.off()
##
fun_labels <- c(
  "Aboveground biomass",
  "Pathogen infection",
  "Herbivory damage",
  "Root biomass",
  "Soil organic matter",
  "Decomposition rate",
  "Soil respiration",
  "Phosphatase",
  "Beta-glucosidase",
  "Soil feeding rate"
)
fun_order <- c(
  "NE.above.biomass",
  "NE.pathogen",
  "NE.herbivory",
  "NE.belowground_biomass",
  "NE.organic.matter",
  "NE.decomposition_rate",
  "NE.soil_respiration",
  "NE.Phosphatase",
  "NE.Bglucosidase",
  "NE.soil.feeding.rate"
)
M_cors_below_functions <- cor(
  Bioscaled_all_functions[, fun_order],
  use = "complete.obs",
  method = "pearson"
)

colnames(M_cors_below_functions) <- fun_labels
rownames(M_cors_below_functions) <- fun_labels

P_cors_below_functions <- corrplot::cor.mtest(
  Bioscaled_all_functions[, fun_order],
  method = "pearson",
  conf.level = 0.95)$p
colnames(P_cors_below_functions) <- fun_labels
rownames(P_cors_below_functions) <- fun_labels

png(
  filename = "figures/Figure.S3.png",
  width = 1800,
  height = 1600,
  res = 300
)

corr_result <- corrplot::corrplot(
  M_cors_below_functions,
  method = "color",
  col = colorRampPalette(
    c("blue", "white", "red")
  )(200),
  type = "lower",
  
  # Do not add coefficients automatically
  addCoef.col = NULL,
  
  tl.cex = 0.55,
  tl.col = "black",
  tl.srt = 45,
  cl.cex = 0.7,
  mar = c(1, 1, 2, 1),
  diag = FALSE,
  addgrid.col = "grey80",
  
  # Supply P values without hiding non-significant cells
  p.mat = P_cors_below_functions,
  sig.level = 0.05,
  insig = "n"
)

#### Extract cell positions returned by corrplot ####
cor_positions <- corr_result$corrPos

# Exclude diagonal if it is present
cor_positions <- cor_positions[cor_positions$xName != cor_positions$yName,]

#### Separate significant and non-significant correlations ####
sig_positions <- cor_positions[cor_positions$p.value < 0.05,]

nonsig_positions <- cor_positions[cor_positions$p.value >= 0.05,]

#### Add non-significant coefficients in normal font ####

text(
  x = nonsig_positions$x,
  y = nonsig_positions$y,
  labels = sprintf("%.2f", nonsig_positions$corr),
  cex = 0.50,
  font = 1,
  col = "black"
)

#### Add significant coefficients in bold ####
text(
  x = sig_positions$x,
  y = sig_positions$y,
  labels = sprintf("%.2f", sig_positions$corr),
  cex = 0.55,
  font = 2,
  col = "black"
)

dev.off()

######
##correlation between functions in each treatment
dir.create(
  "figures",
  showWarnings = FALSE,
  recursive = TRUE
)

output_file <- file.path(
  "figures",
  "Figure.S3_treatment_correlations.pdf"
)

#### Open PDF device ####

pdf(
  file = output_file,
  width = 14,
  height = 12,
  onefile = TRUE
)

par(
  mfrow = c(2, 2),
  oma = c(0, 0, 3, 0)
)

cor_results <- list()

trt_order <- c(
  "control",
  "nitrogen",
  "fungicide",
  "NF"
)

trt_labels <- c(
  control = "Control",
  nitrogen = "Nitrogen",
  fungicide = "Fungicide",
  NF = "Nitrogen + fungicide"
)

for (trt in trt_order) {
  
  row_keep <- as.character(
    Bioscaled_all_functions$Treatment
  ) == trt
  
  dat_trt <- Bioscaled_all_functions[
    row_keep,
    fun_order,
    drop = FALSE
  ]
  
  cor_results[[trt]] <- plot_corr_panel(
    data = dat_trt,
    panel_title = trt_labels[trt]
  )
}

mtext(
  "Correlations among ecosystem functions across environmental contexts",
  outer = TRUE,
  side = 3,
  line = 1,
  font = 2,
  cex = 1.25
)

dev.off()

message(
  "Figure saved to: ",
  normalizePath(output_file)
)
