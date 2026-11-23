##scripts/02_multigroup_SEMs_for_multifunctionality.R
#Test the links between coexistence mechanisms and multifunctionality gain in SEMs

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
library(tibble)
source("functions/useful SEM constrain functions.R")

head(MegaData_net)
MegaData_net <- MegaData_net %>%
  mutate(Treatment = case_when(
      N == 0 & F == 0 ~ "control",
      N == 0 & F == 1 ~ "fungicide",
      N == 1 & F == 0 ~ "nitrogen",
      N == 1 & F == 1 ~ "NF",
      TRUE ~ NA_character_
    ),
    Treatment = factor(Treatment, levels = c("control", "nitrogen", "fungicide", "NF")
    )
  )
table(MegaData_net$Treatment)

scalevars1_new <- MegaData_net[, c("Threshold", "SD", "sownCWM_SLA", "sownMPD_SLA", "N", "F", "m", 
                                   "Pred.ND", "Pred.FD", "Pred.Indirect")]

scalevars1.2_new <- scale(scalevars1_new)

cat.vars1_new <- MegaData_net[,c("Plot_Nr", "Block", "composition", "Treatment", "Threshold")]
names(cat.vars1_new)[5] <- "Threshold_level"

Bioscaled1_new <- cbind(cat.vars1_new, scalevars1.2_new)
Bioscaled1_new$Threshold_level<-as.factor(Bioscaled1_new$Threshold_level)
names(Bioscaled1_new)[c(12,13:15)] <- c("net.MF", "ND", "FD", "Indirect")
head(Bioscaled1_new)

##SEM string
model_string_net_MF <- '
net.MF ~ ND + FD + Indirect 
ND ~ Indirect

FD~~ND
FD~~Indirect
'
##I run SEM for each threshold
Bioscaled1_level1_new <- subset(Bioscaled1_new, Threshold_level==0.5)
fituw_muiti1_new <- sem(model_string_net_MF, data = Bioscaled1_level1_new,  group = "Treatment", fixed.x = FALSE)
fitMeasures(fituw_muiti1_new, c("chisq","df","pvalue", "cfi","rmsea","srmr"))## cfi:1, rmsea:0.00 ,srmr0.031
summary(fituw_muiti1_new, standardized =TRUE, rsquare=TRUE)
sort.pars(fituw_muiti1_new, response = "net.MF", group.names = unique(Bioscaled1_level1_new$Treatment))

##now I need to constrain the SEM model
constrain_model1_new <- test_stepwise_constraints_cfa(fituw_muiti1_new, Bioscaled1_level1_new)
constrain_model1_new$final_fit
best_string1_new <- constrain_model1_new$final_model_string
confituw_multi1_new<- sem(unlist(best_string1_new), data = Bioscaled1_level1_new,  group = "Treatment", fixed.x = FALSE)
summary(confituw_multi1_new, standardized =TRUE, rsquare=TRUE)
fitmeasures(confituw_multi1_new, c("chisq","df","pvalue", "cfi","rmsea","srmr"))## cfi:0.977, rmsea:0.081 ,srmr0.078
sort.pars(confituw_multi1_new, response = "net.MF", group.names = unique(Bioscaled1_level1_new$Treatment))
sort.pars(confituw_multi1_new, response = "ND", group.names = unique(Bioscaled1_level1_new$Treatment))

#constrain model mannually
mcs1_confituw_multi1_new <- constrain_path_cfa(confituw_multi1_new, "ND ~ Indirect", coef_name = "coef244F", groups_constrain = c(1,2))
fc1a_confituw_multi1_new <- sem(mcs1_confituw_multi1_new, data = Bioscaled1_level1_new, group = "Treatment", fixed.x = FALSE)
mcs2_confituw_multi1_new <- constrain_path_cfa(fc1a_confituw_multi1_new, "ND ~ Indirect", coef_name = "coef244NoF", groups_constrain = c(3,4))
fc1_confituw_multi1_new <- sem(mcs2_confituw_multi1_new, data = Bioscaled1_level1_new, group = "Treatment", fixed.x = FALSE)
extract_paths_cfa(fc1_confituw_multi1_new)
lavTestLRT(fc1_confituw_multi1_new, confituw_multi1_new)#accepted
summary(fc1_confituw_multi1_new, standardized =TRUE, rsquare=TRUE)
fitmeasures(fc1_confituw_multi1_new, c("chisq","df","pvalue","cfi","rmsea","srmr"))## cfi:1 rmsea:0, srmr0.079
sort.pars(fc1_confituw_multi1_new, response = "net.MF", group.names = unique(Bioscaled1_level1_new$Treatment))
sort.pars(fc1_confituw_multi1_new, response = "ND", group.names = unique(Bioscaled1_level1_new$Treatment))
#ND and FD equally influence net.MF

##
Bioscaled1_level2_new <- subset(Bioscaled1_new, Threshold_level==0.55)
fituw_muiti2_new <- sem(model_string_net_MF, data = Bioscaled1_level2_new,  group = "Treatment", fixed.x = FALSE)
fitMeasures(fituw_muiti2_new, c("chisq","df","pvalue", "cfi","rmsea","srmr"))## cfi:1, rmsea:0.00 ,srmr0.00
summary(fituw_muiti2_new, standardized =TRUE, rsquare=TRUE)
sort.pars(fituw_muiti2_new, response = "net.MF", group.names = unique(Bioscaled1_level2_new$Treatment))

##now I need to constrain the SEM model
constrain_model2_new <- test_stepwise_constraints_cfa(fituw_muiti2_new, Bioscaled1_level2_new)
constrain_model2_new$final_fit
best_string2_new <- constrain_model2_new$final_model_string
confituw_multi2_new<- sem(unlist(best_string2_new), data = Bioscaled1_level2_new,  group = "Treatment", fixed.x = FALSE)
summary(confituw_multi2_new, standardized =TRUE, rsquare=TRUE)
fitmeasures(confituw_multi2_new, c("chisq","df","pvalue","cfi","rmsea","srmr"))## cfi:1, rmsea:0 ,srmr0.064
sort.pars(confituw_multi2_new, response = "net.MF", group.names = unique(Bioscaled1_level2_new$Treatment))
sort.pars(confituw_multi2_new, response = "ND", group.names = unique(Bioscaled1_level2_new$Treatment))

#constrain model mannually
mcs1_confituw_multi2_new <- constrain_path_cfa(confituw_multi2_new, "ND ~ Indirect", coef_name = "coef244F", groups_constrain = c(1,2))
fc1a_confituw_multi2_new <- sem(mcs1_confituw_multi2_new, data = Bioscaled1_level2_new, group = "Treatment", fixed.x = FALSE)
mcs2_confituw_multi2_new <- constrain_path_cfa(fc1a_confituw_multi2_new, "ND ~ Indirect", coef_name = "coef244NoF", groups_constrain = c(3,4))
fc1_confituw_multi2_new <- sem(mcs2_confituw_multi2_new, data = Bioscaled1_level2_new, group = "Treatment", fixed.x = FALSE)
extract_paths_cfa(fc1_confituw_multi2_new)
lavTestLRT(fc1_confituw_multi2_new, confituw_multi2_new)#accepted
summary(fc1_confituw_multi2_new, standardized =TRUE, rsquare=TRUE)
fitmeasures(fc1_confituw_multi2_new, c("chisq","df","pvalue","cfi","rmsea","srmr"))## cfi:1 rmsea:0, srmr0.064
sort.pars(fc1_confituw_multi2_new, response = "net.MF", group.names = unique(Bioscaled1_level2_new$Treatment))
sort.pars(fc1_confituw_multi2_new, response = "ND", group.names = unique(Bioscaled1_level2_new$Treatment))
#ND and FD equally influence net.MF

##
Bioscaled1_level3_new <- subset(Bioscaled1_new, Threshold_level==0.60)
fituw_muiti3_new <- sem(model_string_net_MF, data = Bioscaled1_level3_new,  group = "Treatment", fixed.x = FALSE)
fitMeasures(fituw_muiti3_new, c("chisq","df","pvalue", "cfi","rmsea","srmr"))## cfi:1, rmsea:0.00 ,srmr0.00
summary(fituw_muiti3_new, standardized =TRUE, rsquare=TRUE)
sort.pars(fituw_muiti3_new, response = "net.MF", group.names = unique(Bioscaled1_level3_new$Treatment))

##now I need to constrain the SEM model
constrain_model3_new <- test_stepwise_constraints_cfa(fituw_muiti3_new, Bioscaled1_level3_new)
constrain_model3_new$final_fit
best_string3_new <- constrain_model3_new$final_model_string
confituw_multi3_new<- sem(unlist(best_string3_new), data = Bioscaled1_level3_new,  group = "Treatment", fixed.x = FALSE)
summary(confituw_multi3_new, standardized =TRUE, rsquare=TRUE)
fitmeasures(confituw_multi3_new, c("cfi","rmsea","srmr"))## cfi:0.986, rmsea:0.063 ,srmr0.074
sort.pars(confituw_multi3_new, response = "net.MF", group.names = unique(Bioscaled1_level3_new$Treatment))
sort.pars(confituw_multi3_new, response = "ND", group.names = unique(Bioscaled1_level3_new$Treatment))
#constrain model mannually
mcs1_confituw_multi3_new <- constrain_path_cfa(confituw_multi3_new, "ND ~ Indirect", coef_name = "coef244F", groups_constrain = c(1,2))
fc1a_confituw_multi3_new <- sem(mcs1_confituw_multi3_new, data = Bioscaled1_level3_new, group = "Treatment", fixed.x = FALSE)
mcs2_confituw_multi3_new <- constrain_path_cfa(fc1a_confituw_multi3_new, "ND ~ Indirect", coef_name = "coef244NoF", groups_constrain = c(3,4))
fc1_confituw_multi3_new <- sem(mcs2_confituw_multi3_new, data = Bioscaled1_level3_new, group = "Treatment", fixed.x = FALSE)
extract_paths_cfa(fc1_confituw_multi3_new)
lavTestLRT(fc1_confituw_multi3_new, confituw_multi3_new)#accepted
summary(fc1_confituw_multi3_new, standardized =TRUE, rsquare=TRUE)
fitmeasures(fc1_confituw_multi3_new, c("chisq","df","pvalue","cfi","rmsea","srmr"))## cfi:1 rmsea:0, srmr0.074
sort.pars(fc1_confituw_multi3_new, response = "net.MF", group.names = unique(Bioscaled1_level3_new$Treatment))
sort.pars(fc1_confituw_multi3_new, response = "ND", group.names = unique(Bioscaled1_level3_new$Treatment))
#ND and FD equally influence net.MF

##
Bioscaled1_level4_new <- subset(Bioscaled1_new, Threshold_level==0.65)
fituw_muiti4_new <- sem(model_string_net_MF, data = Bioscaled1_level4_new,  group = "Treatment", fixed.x = FALSE)
fitMeasures(fituw_muiti4_new, c("chisq","df","pvalue", "cfi","rmsea","srmr"))## cfi:1, rmsea:0.00 ,srmr0.019
summary(fituw_muiti4_new, standardized =TRUE, rsquare=TRUE)
sort.pars(fituw_muiti4_new, response = "net.MF", group.names = unique(Bioscaled1_level4_new$Treatment))

##now I need to constrain the SEM model
constrain_model4_new <- test_stepwise_constraints_cfa(fituw_muiti4_new, Bioscaled1_level4_new)
constrain_model4_new$final_fit
best_string4_new <- constrain_model4_new$final_model_string
confituw_multi4_new<- sem(unlist(best_string4_new), data = Bioscaled1_level4_new,  group = "Treatment", fixed.x = FALSE)
summary(confituw_multi4_new, standardized =TRUE, rsquare=TRUE)
fitmeasures(confituw_multi4_new, c("cfi","rmsea","srmr"))## cfi:1, rmsea:0 ,srmr0.034
sort.pars(confituw_multi4_new, response = "net.MF", group.names = unique(Bioscaled1_level4_new$Treatment))
sort.pars(confituw_multi4_new, response = "ND", group.names = unique(Bioscaled1_level4_new$Treatment))
#constrain model mannually
mcs1_confituw_multi4_new <- constrain_path_cfa(confituw_multi4_new, "ND ~ Indirect", coef_name = "coef244F", groups_constrain = c(1,2))
fc1a_confituw_multi4_new <- sem(mcs1_confituw_multi4_new, data = Bioscaled1_level4_new, group = "Treatment", fixed.x = FALSE)
mcs2_confituw_multi4_new <- constrain_path_cfa(fc1a_confituw_multi4_new, "ND ~ Indirect", coef_name = "coef244NoF", groups_constrain = c(3,4))
fc1_confituw_multi4_new <- sem(mcs2_confituw_multi4_new, data = Bioscaled1_level4_new, group = "Treatment", fixed.x = FALSE)
extract_paths_cfa(fc1_confituw_multi4_new)
lavTestLRT(fc1_confituw_multi4_new, confituw_multi4_new)#accepted
summary(fc1_confituw_multi4_new, standardized =TRUE, rsquare=TRUE)
fitmeasures(fc1_confituw_multi4_new, c("chisq","df","pvalue","cfi","rmsea","srmr"))## cfi:1 rmsea:0, srmr0.036
sort.pars(fc1_confituw_multi4_new, response = "net.MF", group.names = unique(Bioscaled1_level4_new$Treatment))
sort.pars(fc1_confituw_multi4_new, response = "ND", group.names = unique(Bioscaled1_level4_new$Treatment))
#ND and FD equally influence net.MF

##
Bioscaled1_level5_new <- subset(Bioscaled1_new, Threshold_level==0.7)
fituw_muiti5_new <- sem(model_string_net_MF, data = Bioscaled1_level5_new,  group = "Treatment", fixed.x = FALSE)
fitMeasures(fituw_muiti5_new, c("chisq","df","pvalue", "cfi","rmsea","srmr"))## cfi:1, rmsea:0.00 ,srmr0.019
summary(fituw_muiti5_new, standardized =TRUE, rsquare=TRUE)
sort.pars(fituw_muiti5_new, response = "net.MF", group.names = unique(Bioscaled1_level5_new$Treatment))

##now I need to constrain the SEM model
constrain_model5_new <- test_stepwise_constraints_cfa(fituw_muiti5_new, Bioscaled1_level5_new)
constrain_model5_new$final_fit
best_string5_new <- constrain_model5_new$final_model_string
confituw_multi5_new<- sem(unlist(best_string5_new), data = Bioscaled1_level5_new,  group = "Treatment", fixed.x = FALSE)
summary(confituw_multi5_new, standardized =TRUE, rsquare=TRUE)
fitmeasures(confituw_multi5_new, c("chisq","df","pvalue","cfi","rmsea","srmr"))## cfi:1, rmsea:0 ,srmr0.059
sort.pars(confituw_multi5_new, response = "net.MF", group.names = unique(Bioscaled1_level5_new$Treatment))
sort.pars(confituw_multi5_new, response = "ND", group.names = unique(Bioscaled1_level5_new$Treatment))
#constrain model mannually
mcs1_confituw_multi5_new <- constrain_path_cfa(confituw_multi5_new, "ND ~ Indirect", coef_name = "coef244F", groups_constrain = c(1,2))
fc1a_confituw_multi5_new <- sem(mcs1_confituw_multi5_new, data = Bioscaled1_level5_new, group = "Treatment", fixed.x = FALSE)
mcs2_confituw_multi5_new <- constrain_path_cfa(fc1a_confituw_multi5_new, "ND ~ Indirect", coef_name = "coef244NoF", groups_constrain = c(3,4))
fc1_confituw_multi5_new <- sem(mcs2_confituw_multi5_new, data = Bioscaled1_level5_new, group = "Treatment", fixed.x = FALSE)
extract_paths_cfa(fc1_confituw_multi5_new)
lavTestLRT(fc1_confituw_multi5_new, confituw_multi5_new)#accepted
summary(fc1_confituw_multi5_new, standardized =TRUE, rsquare=TRUE)
fitmeasures(fc1_confituw_multi5_new, c("chisq","df","pvalue","cfi","rmsea","srmr"))## cfi:1 rmsea:0, srmr0.06
sort.pars(fc1_confituw_multi5_new, response = "net.MF", group.names = unique(Bioscaled1_level5_new$Treatment))
sort.pars(fc1_confituw_multi5_new, response = "ND", group.names = unique(Bioscaled1_level5_new$Treatment))

##
Bioscaled1_level6_new <- subset(Bioscaled1_new, Threshold_level==0.75)
fituw_muiti6_new <- sem(model_string_net_MF, data = Bioscaled1_level6_new,  group = "Treatment", fixed.x = FALSE)
fitMeasures(fituw_muiti6_new, c("chisq","df","pvalue", "cfi","rmsea","srmr"))## cfi:1, rmsea:0.00 ,srmr0.019
summary(fituw_muiti6_new, standardized =TRUE, rsquare=TRUE)
sort.pars(fituw_muiti6_new, response = "net.MF", group.names = unique(Bioscaled1_level6_new$Treatment))

##now I need to constrain the SEM model
constrain_model6_new <- test_stepwise_constraints_cfa(fituw_muiti6_new, Bioscaled1_level6_new)
constrain_model6_new$final_fit
best_string6_new <- constrain_model6_new$final_model_string
confituw_multi6_new<- sem(unlist(best_string6_new), data = Bioscaled1_level6_new,  group = "Treatment", fixed.x = FALSE)
summary(confituw_multi6_new, standardized =TRUE, rsquare=TRUE)
fitmeasures(confituw_multi6_new, c("chisq","df","pvalue","cfi","rmsea","srmr"))## cfi:1, rmsea:0 ,srmr0.052
sort.pars(confituw_multi6_new, response = "net.MF", group.names = unique(Bioscaled1_level6_new$Treatment))
sort.pars(confituw_multi6_new, response = "ND", group.names = unique(Bioscaled1_level6_new$Treatment))
#constrain model mannually
mcs1_confituw_multi6_new <- constrain_path_cfa(confituw_multi6_new, "ND ~ Indirect", coef_name = "coef244F", groups_constrain = c(1,2))
fc1a_confituw_multi6_new <- sem(mcs1_confituw_multi6_new, data = Bioscaled1_level6_new, group = "Treatment", fixed.x = FALSE)
mcs2_confituw_multi6_new <- constrain_path_cfa(fc1a_confituw_multi6_new, "ND ~ Indirect", coef_name = "coef244NoF", groups_constrain = c(3,4))
fc1_confituw_multi6_new <- sem(mcs2_confituw_multi6_new, data = Bioscaled1_level6_new, group = "Treatment", fixed.x = FALSE)
extract_paths_cfa(fc1_confituw_multi6_new)
lavTestLRT(fc1_confituw_multi6_new, confituw_multi6_new)#accepted
summary(fc1_confituw_multi6_new, standardized =TRUE, rsquare=TRUE)
fitmeasures(fc1_confituw_multi6_new, c("chisq","df","pvalue","cfi","rmsea","srmr"))## cfi:1 rmsea:0, srmr0.047
sort.pars(fc1_confituw_multi6_new, response = "net.MF", group.names = unique(Bioscaled1_level6_new$Treatment))
sort.pars(fc1_confituw_multi6_new, response = "ND", group.names = unique(Bioscaled1_level6_new$Treatment))
#ND and FD equally influence net.MF

##
Bioscaled1_level7_new <- subset(Bioscaled1_new, Threshold_level==0.80)
fituw_muiti7_new <- sem(model_string_net_MF, data = Bioscaled1_level7_new,  group = "Treatment", fixed.x = FALSE)
fitMeasures(fituw_muiti7_new, c("chisq","df","pvalue", "cfi","rmsea","srmr"))## cfi:1, rmsea:0.00 ,srmr0.019
summary(fituw_muiti7_new, standardized =TRUE, rsquare=TRUE)
sort.pars(fituw_muiti7_new, response = "net.MF", group.names = unique(Bioscaled1_level7_new$Treatment))

##now I need to constrain the SEM model
constrain_model7_new <- test_stepwise_constraints_cfa(fituw_muiti7_new, Bioscaled1_level7_new)
constrain_model7_new$final_fit
best_string7_new <- constrain_model7_new$final_model_string
confituw_multi7_new<- sem(unlist(best_string7_new), data = Bioscaled1_level7_new,  group = "Treatment", fixed.x = FALSE)
summary(confituw_multi7_new, standardized =TRUE, rsquare=TRUE)
fitmeasures(confituw_multi7_new, c("chisq","df","pvalue", "cfi","rmsea","srmr"))## cfi:0.991, rmsea:0.051 ,srmr0.063
sort.pars(confituw_multi7_new, response = "net.MF", group.names = unique(Bioscaled1_level7_new$Treatment))
sort.pars(confituw_multi7_new, response = "ND", group.names = unique(Bioscaled1_level7_new$Treatment))
#constrain model mannually
mcs1_confituw_multi7_new <- constrain_path_cfa(confituw_multi7_new, "ND ~ Indirect", coef_name = "coef244F", groups_constrain = c(1,2))
fc1a_confituw_multi7_new <- sem(mcs1_confituw_multi7_new, data = Bioscaled1_level7_new, group = "Treatment", fixed.x = FALSE)
mcs2_confituw_multi7_new <- constrain_path_cfa(fc1a_confituw_multi7_new, "ND ~ Indirect", coef_name = "coef244NoF", groups_constrain = c(3,4))
fc1_confituw_multi7_new <- sem(mcs2_confituw_multi7_new, data = Bioscaled1_level7_new, group = "Treatment", fixed.x = FALSE)
extract_paths_cfa(fc1_confituw_multi7_new)
lavTestLRT(fc1_confituw_multi7_new, confituw_multi7_new)#accepted
summary(fc1_confituw_multi7_new, standardized =TRUE, rsquare=TRUE)
fitmeasures(fc1_confituw_multi7_new, c("chisq","df","pvalue","cfi","rmsea","srmr"))## cfi:1 rmsea:0, srmr0.065
sort.pars(fc1_confituw_multi7_new, response = "net.MF", group.names = unique(Bioscaled1_level7_new$Treatment))
sort.pars(fc1_confituw_multi7_new, response = "ND", group.names = unique(Bioscaled1_level7_new$Treatment))
#ND and FD equally influence net.MF

##visualize the effect sizes across thresholds
##visualization based on SEM outputs (updated on 9th Feb. 2026)
treatment_names1 <- unique(Bioscaled1_level7_new$Treatment)

extract_one_SEM <- function(fit, threshold, response = "net.MF") {
  sort.pars(fit, response = response, group.names = treatment_names1) %>%
    as_tibble() %>%
    filter(lhs == response, op == "~") %>%
    transmute(
      Threshold       = threshold,
      Response.var    = lhs,
      Explanatory.var = rhs,
      Treatment       = group,
      Path.coef       = est,
      se              = se,
      pvalue          = pvalue,
      ci.lower        = ci.lower,
      ci.upper        = ci.upper
    )
}
#This contains the results for observed MF
SEM.output_net.MF.new <- bind_rows(
  extract_one_SEM(fc1_confituw_multi1_new, 0.50),
  extract_one_SEM(fc1_confituw_multi2_new, 0.55),
  extract_one_SEM(fc1_confituw_multi3_new, 0.60),
  extract_one_SEM(fc1_confituw_multi4_new, 0.65),
  extract_one_SEM(fc1_confituw_multi5_new, 0.70),
  extract_one_SEM(fc1_confituw_multi6_new, 0.75),
  extract_one_SEM(fc1_confituw_multi7_new, 0.80) 
)
View(SEM.output_net.MF.new)

#####
df_plot_SEM_ND_new <- SEM.output_net.MF.new %>%
  filter(Response.var == "net.MF",
         Explanatory.var == "ND") %>%
  group_by(Threshold) %>%
  mutate(
    same_coef = n_distinct(Path.coef) == 1
  ) %>%
  ungroup() %>%
  mutate(
    # point style
    point_type = ifelse(pvalue >= 0.10, "open", "solid"),
    # significance symbols
    sig_label = case_when(
      pvalue < 0.001 ~ "***",
      pvalue < 0.01  ~ "**",
      pvalue < 0.05  ~ "*",
      pvalue < 0.10  ~ "#",
      TRUE           ~ ""
    )
  )
table(df_plot_SEM_ND_new$Treatment)

pd <- position_dodge(0.035)  # smaller dodge so error bars are narrow
cols <- c("nitrogen"  = "#336699", "fungicide" = "#CC6666", "control" = "grey40", "NF" = "purple" )
df_plot_SEM_ND_new$Treatment <- factor(df_plot_SEM_ND_new$Treatment, levels = c("control", "nitrogen", "fungicide", "NF"))
df_plot_SEM_ND_new$point_type <- factor(df_plot_SEM_ND_new$point_type, levels = c("open", "solid"))

SEM1_ND_new <- ggplot(df_plot_SEM_ND_new, aes(x = Threshold, y = Path.coef)) +
  geom_errorbar(aes(ymin = ci.lower, ymax = ci.upper, color = Treatment, group = Treatment),
                width = 0.02, position = pd) + geom_point(aes(shape = point_type, color = Treatment, group = Treatment), size = 3, fill = "white", position = pd) +
  #geom_text(aes(label = sig_label, color = Treatment, group = Treatment), position = pd, hjust = -0.6, size = 4) + 
  scale_shape_manual(values = c("open" = 1, "solid" = 16), labels = c("open" = "p ≥ 0.10", "solid" = "p < 0.10")) +
  scale_color_manual(values = cols, labels = c("nitrogen"  = "Nitrogen", "fungicide" = "Fungicide", "control" = "Control", "NF" = "N and F combined")) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey40") + #facet_wrap(~ Treatment) +
  scale_x_continuous(limits = c(0.48, 0.82), breaks  = seq(0.5, 0.8, by = 0.05), labels  = seq(0.5, 0.8, by = 0.05)) +
  coord_flip() + theme_minimal() + theme(panel.grid = element_blank(),
                                         panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5),
                                         axis.line = element_line(color = "black", linewidth = 0.5),
                                         axis.ticks = element_line(color = "black", linewidth = 0.5),
                                         strip.background = element_blank(),
                                         strip.text = element_text(color = "black", size = 11),
                                         axis.title = element_text(color = "black", size = 11),
                                         axis.text = element_text(color = "black", size = 10),
                                         legend.position = "") + labs(title = "", x = "", y = "Niche differences", shape = "Significance", color = "Treatment")

SEM1_ND_new
#ggsave('Output/ND.effects.on.obs.MF_plot.tiff', width=6, height=8, bg = "white")

df_plot_SEM_FD_new <- SEM.output_net.MF.new %>%
  filter(Response.var == "net.MF",
         Explanatory.var == "FD") %>%
  group_by(Threshold) %>%
  mutate(
    same_coef = n_distinct(Path.coef) == 1
  ) %>%
  ungroup() %>%
  mutate(
    # point style
    point_type = ifelse(pvalue >= 0.10, "open", "solid"),
    # significance symbols
    sig_label = case_when(
      pvalue < 0.001 ~ "***",
      pvalue < 0.01  ~ "**",
      pvalue < 0.05  ~ "*",
      pvalue < 0.10  ~ "#",
      TRUE           ~ ""
    )
  )

df_plot_SEM_FD_new$Treatment <- factor(df_plot_SEM_FD_new$Treatment, levels = c("control", "nitrogen", "fungicide", "NF"))
df_plot_SEM_FD_new$point_type <- factor(df_plot_SEM_FD_new$point_type, levels = c("open", "solid"))

SEM1_FD_new <- ggplot(df_plot_SEM_FD_new, aes(x = Threshold, y = Path.coef)) +
  geom_errorbar(aes(ymin = ci.lower, ymax = ci.upper, color = Treatment, group = Treatment),
                width = 0.02, position = pd) + geom_point(aes(shape = point_type, color = Treatment, group = Treatment), size = 3, fill = "white", position = pd) +
  #geom_text(aes(label = sig_label, color = Treatment, group = Treatment), position = pd, hjust = -0.6, size = 4) + 
  scale_shape_manual(values = c("open" = 1, "solid" = 16), labels = c("open" = "p ≥ 0.10", "solid" = "p < 0.10")) +
  scale_color_manual(values = cols, labels = c("nitrogen"  = "Nitrogen", "fungicide" = "Fungicide", "control" = "Control", "NF" = "N and F combined")) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey40") + #facet_wrap(~ Treatment) +
  scale_x_continuous(limits = c(0.48, 0.82), breaks  = seq(0.5, 0.8, by = 0.05), labels  = seq(0.5, 0.8, by = 0.05)) +
  coord_flip() + theme_minimal() + theme(panel.grid = element_blank(),
                                         panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5),
                                         axis.line = element_line(color = "black", linewidth = 0.5),
                                         axis.ticks = element_line(color = "black", linewidth = 0.5),
                                         strip.background = element_blank(),
                                         strip.text = element_text(color = "black",size = 11),
                                         axis.title = element_text(color = "black",size = 11),
                                         axis.text = element_text(color = "black",size = 10),
                                         legend.position = "") + labs(title = "", x = "", y = "Competitive ability differences", shape = "Significance", color = "Treatment")
SEM1_FD_new

df_plot_SEM_IND_new <- SEM.output_net.MF.new %>%
  filter(Response.var == "net.MF",
         Explanatory.var == "Indirect") %>%
  group_by(Threshold) %>%
  mutate(
    same_coef = n_distinct(Path.coef) == 1
  ) %>%
  ungroup() %>%
  mutate(
    # point style
    point_type = ifelse(pvalue >= 0.10, "open", "solid"),
    # significance symbols
    sig_label = case_when(
      pvalue < 0.001 ~ "***",
      pvalue < 0.01  ~ "**",
      pvalue < 0.05  ~ "*",
      pvalue < 0.10  ~ "#",
      TRUE           ~ ""
    )
  )

df_plot_SEM_IND_new$Treatment <- factor(df_plot_SEM_IND_new$Treatment, levels = c("control", "nitrogen", "fungicide", "NF"))
df_plot_SEM_IND_new$point_type <- factor(df_plot_SEM_IND_new$point_type, levels = c("open", "solid"))

SEM1_IND_new <- ggplot(df_plot_SEM_IND_new, aes(x = Threshold, y = Path.coef)) +
  geom_errorbar(aes(ymin = ci.lower, ymax = ci.upper, color = Treatment, group = Treatment),
                width = 0.02, position = pd) + geom_point(aes(shape = point_type, color = Treatment, group = Treatment), size = 3, fill = "white", position = pd) +
  #geom_text(aes(label = sig_label, color = Treatment, group = Treatment), position = pd, hjust = -0.6, size = 4) + 
  scale_shape_manual(values = c("open" = 1, "solid" = 16), labels = c(expression(italic(p) >= 0.10), expression(italic(p) < 0.10))) +
  scale_color_manual(values = cols, labels = c("nitrogen"  = "Nitrogen addition", "fungicide" = "Fungicide application", "control" = "Control", "NF" = "N and F combined")) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey40") + #facet_wrap(~ Treatment) +
  scale_x_continuous(limits = c(0.48, 0.82), breaks  = seq(0.5, 0.8, by = 0.05), labels  = seq(0.5, 0.8, by = 0.05)) +
  coord_flip() + theme_minimal() + theme(panel.grid = element_blank(),
                                         panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5),
                                         axis.line = element_line(color = "black", linewidth = 0.5),
                                         axis.ticks = element_line(color = "black", linewidth = 0.5),
                                         strip.background = element_blank(),
                                         strip.text = element_text(color = "black",size = 11),
                                         axis.title = element_text(color = "black",size = 11),
                                         axis.text = element_text(color = "black",size = 10),
                                         legend.position = "right") + labs(title = "", x = "", y = "Indirect interactions", shape = "Significance", color = "Treatment")
SEM1_IND_new
#Net.MF_sem.paths <- SEM1_ND_new + SEM1_FD_new + SEM1_IND_new + plot_layout(ncol = 3) + plot_annotation(tag_levels = list(c("B", "C", "D")))
#ggsave('figures/Fig2.pdf', Net.MF_sem.paths, width=8.5, height=6)


##Another way of visualziation, aligning better with my submission in figure.2
effect_cols <- c("ND" = "#79A9CC",  # stronger green than #E5ECDE
                 "FD" = "#E5B879",  # stronger orange than #FDEFDD
                 "Indirect" = "grey"   # medium grey
)

effect_labels <- c("ND" = "Niche differences",
                   "FD" = "Competitive ability differences",
                   "Indirect" = "Indirect interactions"
)

treatment_labels <- c("control" = "Control",
                      "fungicide" = "Fungicide",
                       "nitrogen"  = "Nitrogen",
                       "NF"  = "Nitrogen + fungicide"
)

df_plot_SEM_all <- SEM.output_net.MF.new %>%
  filter(
    Response.var == "net.MF",
    Explanatory.var %in% c("ND", "FD", "Indirect")
  ) %>%
  mutate(
    Treatment = factor(
      Treatment,
      levels = c("control", "fungicide", "nitrogen", "NF")
    ),
    Explanatory.var = factor(
      Explanatory.var,
      levels = c("ND", "FD", "Indirect")
    ),
    point_type = factor(
      if_else(pvalue < 0.10, "solid", "open"),
      levels = c("open", "solid")
    )
  )

# Reverse the dodge order so that, after coord_flip(),
# estimates appear top-to-bottom as ND, FD, Indirect
pd_effect <- position_dodge(width = 0.035)

Net.MF_sem.paths <- ggplot(
  df_plot_SEM_all,
  aes(x = Threshold, y = Path.coef, colour = Explanatory.var, group = Explanatory.var)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "black", linewidth = 0.4) +
  geom_errorbar(
    aes(ymin = ci.lower, ymax = ci.upper),
    position = pd_effect,
    width = 0, linewidth = 0.65
  ) +
  geom_point(aes(shape = point_type, fill= point_type), position = pd_effect, size = 2.8, stroke = 1.2) +
  facet_wrap(~ Treatment,
    nrow = 1, labeller = as_labeller(treatment_labels)
  ) +
  scale_colour_manual(
    name = "Coexistence mechanism",
    values = effect_cols,
    breaks = c("ND", "FD", "Indirect"),
    labels = effect_labels
  ) + 
  scale_shape_manual(
    name = "Significance",
    values = c("open" = 21, "solid" = 16)
  ) +
  scale_fill_manual(
    values = c("open" = "white", "solid" = "white"),
    guide = "none"
  ) +
  scale_x_continuous(
    limits = c(0.48, 0.82),
    breaks = seq(0.50, 0.80, by = 0.05),
    labels = sprintf("%.2f", seq(0.50, 0.80, by = 0.05))
  ) +
  coord_flip() +
  labs(
    x = "Multifunctionality threshold",
    y = "Constrained path coefficients"
  ) +
  theme_minimal(base_size = 11) +
  theme(
    panel.grid = element_blank(),
    panel.border = element_rect(
      colour = "black", fill = NA, linewidth = 0.5
    ),
    axis.ticks = element_line(colour = "black", linewidth = 0.5),
    axis.text = element_text(colour = "black", size = 10),
    axis.title = element_text(colour = "black", size = 11),
    strip.text = element_text(
      colour = "black", size = 11, face = "plain"
    ),
    panel.spacing = grid::unit(0.8, "lines"),
    legend.position = "bottom",
    legend.box = "vertical"
  ) +
  guides(
    shape = "none",
    fill = "none",
    colour = guide_legend(
      nrow = 1,
      override.aes = list(shape = 16, size = 3)
    )
  )
Net.MF_sem.paths#Panel B in figure.2 (SEM in panel A was made in adobe illlustar)
ggsave("figures/Net_MF_SEM_paths_by_treatment.pdf", plot = Net.MF_sem.paths, width = 12, height = 7, units = "in", dpi = 600)
