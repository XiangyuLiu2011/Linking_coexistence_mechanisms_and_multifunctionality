##scripts/01_Net_effects_multiple_functions.R
#This script was used to calculate multi-functionality gain based on the net effect of each function

library(dplyr)
library(purrr)
library(ggplot2)
source("functions/multidiv.R")#a function for multi-threshold multifuntionality

#load the compiled dataset of above- and belowground functions and coexistence mechanisms
sown.coexistence.no_facilitation<-read.csv("data/df_sown_coexistence_mechanisms_no_facilitation.csv")
merged_df_multifunctionality<-read.csv("data/df_multifunctionality_2025.11.12.csv")
sp_comp<-read.table("data/species_plot_composition.txt",  header = T, sep="\t")#Load the composition data
SLA<-read.csv("data/plot.info.sla.csv")#A mistake has been corrected on 29th Jan. 2026
plot_descriptions<-read.csv("data/Plot.info.csv")

df_sp_comp <- merge(sp_comp, SLA, all.x = F, by = c("Block", "Plot_Nr", "N", "F", "SD", "FD" ) )
df_sp_comp_vip<-subset(df_sp_comp, VIP==1)#for 216 plots (VIP plots)
plot_info <- plot_descriptions[plot_descriptions$Status %in%"VIP",]

sown.coexistence.Jun <- subset(sown.coexistence.no_facilitation, season=="June")  
sown.coexistence.Aug <- subset(sown.coexistence.no_facilitation, season=="August")
names(sown.coexistence.Jun)[2] <- c("Plot_Nr")
head(sown.coexistence.Jun)
names(sown.coexistence.Aug)[2] <- c("Plot_Nr")
head(sown.coexistence.Aug)

#First, calculate the net effect for each funtion
df_MegaData_functions <- merge(merged_df_multifunctionality[,c(2:21)], df_sp_comp_vip, all.x = F, by = c("Block", "Plot_Nr", "SD" ) )
Mi_MegaData_functions <- df_MegaData_functions[df_MegaData_functions$SD %in% 1,]
summary(Mi_MegaData_functions)#Carbon storage, OM has one NA, but decomposition has 8 NAs
colnames(Mi_MegaData_functions)
#there were some NAs, but they were not replaced by mean across different treatments later
Mi_MegaData_functions[which(is.na(Mi_MegaData_functions$Organic.matter)=="TRUE"),]
Mi_MegaData_functions[which(is.na(Mi_MegaData_functions$Decomposition_rate)=="TRUE"),]
Mi_MegaData_functions[which(is.na(Mi_MegaData_functions$Carbon_storage)=="TRUE"),]

##Each function one by one
#1.Aboveground biomass
colnames(Mi_MegaData_functions)[8] <- "Mi_above.biomass"

df_above.biomass <- merge(df_MegaData_functions[,c(1:8,21:27)], Mi_MegaData_functions[,c(8,21:22,24)], by=c("N", "F", "Species"), all.x=T)
df_above.biomass2 <- df_above.biomass[!df_above.biomass$SD %in% 1,]
colnames(df_above.biomass2)[11] <- "Yoi"
#Now it is time to exclude As and Hs (reason: they did not established well and were not able to estimate coexistence mechanisms as well)
df_above.biomass3 <- df_above.biomass2[-which(df_above.biomass2$Species%in%c("Anthriscus sylvestris","Heracleum sphondylium")),]

df_above.biomass3 <- merge(df_above.biomass3,
                           df_above.biomass3 %>% group_by(Plot_Nr) %>% summarise(Num.sps=length(Species)),
                           by=c("Plot_Nr"))

df_above.biomass3$RYei <- 1/df_above.biomass3$Num.sps#expected relative abundance
df_above.biomass3$Yei <- df_above.biomass3$RYei*df_above.biomass3$Mi#expected functioning

Plot_level_NE_above.biomass <- df_above.biomass3 %>%
  group_by(Plot_Nr) %>%
  summarise(Yoi = unique(Yoi), sum_Yei = sum(Yei), NE = Yoi - sum_Yei) %>% ungroup()

Plot_level_NE_above.biomass <- merge(plot_info, Plot_level_NE_above.biomass, by=c("Plot_Nr"))
names(Plot_level_NE_above.biomass)[9:11] <- c("obs.above.biomass", "exp.above.biomass", "NE.above.biomass")

##2. Herbivory
colnames(Mi_MegaData_functions)[10] <- "Mi_herbivory"

df_herbivory <- merge(df_MegaData_functions[,c(1:7,10,21:27)], Mi_MegaData_functions[,c(10,21:22,24)], by=c("N", "F", "Species"), all.x=T)
df_herbivory2 <- df_herbivory[!df_herbivory$SD %in% 1,]
colnames(df_herbivory2)[11] <- "Yoi_herbivory"
#Now it is time to exclude As and Hs (reason: they did not established well and not included in coexistence as well)
df_herbivory3 <- df_herbivory2[-which(df_herbivory2$Species%in%c("Anthriscus sylvestris","Heracleum sphondylium")),]

df_herbivory3 <- merge(df_herbivory3,
                       df_herbivory3 %>% group_by(Plot_Nr) %>% summarise(Num.sps=length(Species)),
                       by=c("Plot_Nr"))

df_herbivory3$RYei <- 1/df_herbivory3$Num.sps#expected relative abundance
df_herbivory3$Yei <- df_herbivory3$RYei*df_herbivory3$Mi_herbivory#expected functioning
Plot_level_NE_herbivory <- df_herbivory3 %>%
  group_by(Plot_Nr) %>%
  summarise(Yoi_herbivory = unique(Yoi_herbivory),
            sum_Yei = sum(Yei),
            NE = Yoi_herbivory - sum_Yei
  ) %>% ungroup()
names(Plot_level_NE_herbivory)[2:4] <- c("obs.herbivory", "exp.herbivory", "NE.herbivory")

##3. Pathogen
colnames(Mi_MegaData_functions)[9] <- "Mi_pathogen"
df_pathogen <- merge(df_MegaData_functions[,c(1:7,9,21:27)], Mi_MegaData_functions[,c(9,21:22,24)], by=c("N", "F", "Species"), all.x=T)
df_pathogen2 <- df_pathogen[!df_pathogen$SD %in% 1,]
colnames(df_pathogen2)[11] <- "Yoi_pathogen"
#Now it is time to exclude As and Hs (reason: they did not established well and not included in coexistence as well)
df_pathogen3 <- df_pathogen2[-which(df_pathogen2$Species%in%c("Anthriscus sylvestris","Heracleum sphondylium")),]

df_pathogen3 <- merge(df_pathogen3,
                      df_pathogen3 %>% group_by(Plot_Nr) %>% summarise(Num.sps=length(Species)),
                      by=c("Plot_Nr"))

df_pathogen3$RYei <- 1/df_pathogen3$Num.sps#expected relative abundance
df_pathogen3$Yei <- df_pathogen3$RYei*df_pathogen3$Mi_pathogen#expected multifunctionality

Plot_level_NE_pathogen <- df_pathogen3 %>%
  group_by(Plot_Nr) %>%
  summarise(Yoi_pathogen = unique(Yoi_pathogen),
            sum_Yei = sum(Yei),
            NE = Yoi_pathogen - sum_Yei
  ) %>% ungroup()
names(Plot_level_NE_pathogen)[2:4] <- c("obs.pathogen", "exp.pathogen", "NE.pathogen")

##4. Plant_N_uptake
colnames(Mi_MegaData_functions)[11] <- "Mi_Plant_N_uptake"
df_plant_N_uptake <- merge(df_MegaData_functions[,c(1:7,11,21:27)], Mi_MegaData_functions[,c(11,21:22,24)], by=c("N", "F", "Species"), all.x=T)
df_plant_N_uptake2 <- df_plant_N_uptake[!df_plant_N_uptake$SD %in% 1,]
colnames(df_plant_N_uptake2)[11] <- "Yoi_plant_N_uptake"
#Now it is time to exclude As and Hs (reason: they did not established well and not included in coexistence as well)
df_plant_N_uptake3 <- df_plant_N_uptake2[-which(df_plant_N_uptake2$Species%in%c("Anthriscus sylvestris","Heracleum sphondylium")),]

df_plant_N_uptake3  <- merge(df_plant_N_uptake3 ,
                             df_plant_N_uptake3  %>% group_by(Plot_Nr) %>% summarise(Num.sps=length(Species)),by=c("Plot_Nr"))

df_plant_N_uptake3$RYei <- 1/df_plant_N_uptake3 $Num.sps#expected relative abundance
df_plant_N_uptake3$Yei <- df_plant_N_uptake3$RYei*df_plant_N_uptake3$Mi_Plant_N_uptake#expected multifunctionality

Plot_level_NE_plant_N_uptake <- df_plant_N_uptake3 %>%
  group_by(Plot_Nr) %>%
  summarise(Yoi_plant_N_uptake = unique(Yoi_plant_N_uptake),
            sum_Yei = sum(Yei),
            NE = Yoi_plant_N_uptake - sum_Yei
  ) %>% ungroup()
names(Plot_level_NE_plant_N_uptake)[2:4] <- c("obs.plant_N_uptake", "exp.plant_N_uptake", "NE.plant_N_uptake")
##5. Plant_P_uptake
colnames(Mi_MegaData_functions)[12] <- "Mi_Plant_P_uptake"
df_plant_P_uptake <- merge(df_MegaData_functions[,c(1:7,12,21:27)], Mi_MegaData_functions[,c(12,21:22,24)], by=c("N", "F", "Species"), all.x=T)

df_plant_P_uptake2 <- df_plant_P_uptake[!df_plant_P_uptake$SD %in% 1,]
colnames(df_plant_P_uptake2)[11] <- "Yoi_plant_P_uptake"
#Now it is time to exclude As and Hs (reason: they did not established well and not included in coexistence as well)
df_plant_P_uptake3 <- df_plant_P_uptake2[-which(df_plant_P_uptake2$Species%in%c("Anthriscus sylvestris","Heracleum sphondylium")),]
df_plant_P_uptake3 <- merge(df_plant_P_uptake3 ,
                            df_plant_P_uptake3  %>% group_by(Plot_Nr) %>% summarise(Num.sps=length(Species)),by=c("Plot_Nr"))

df_plant_P_uptake3$RYei <- 1/df_plant_P_uptake3 $Num.sps#expected relative abundance
df_plant_P_uptake3$Yei <- df_plant_P_uptake3$RYei*df_plant_P_uptake3$Mi_Plant_P_uptake#expected multifunctionality

Plot_level_NE_plant_P_uptake <- df_plant_P_uptake3 %>%
  group_by(Plot_Nr) %>%
  summarise(Yoi_plant_P_uptake = unique(Yoi_plant_P_uptake),
            sum_Yei = sum(Yei),
            NE = Yoi_plant_P_uptake - sum_Yei
  ) %>% ungroup()
names(Plot_level_NE_plant_P_uptake)[2:4] <- c("obs.plant_P_uptake", "exp.plant_P_uptake", "NE.plant_P_uptake")
##6. root biomass
colnames(Mi_MegaData_functions)[13] <- "Mi_Belowground_biomass"
df_belowground_biomass <- merge(df_MegaData_functions[,c(1:7,13,21:27)], Mi_MegaData_functions[,c(13,21:22,24)], by=c("N", "F", "Species"), all.x=T)

df_belowground_biomass2 <- df_belowground_biomass[!df_belowground_biomass$SD %in% 1,]
colnames(df_belowground_biomass2)[11] <- "Yoi_Belowground_biomass"
#Now it is time to exclude As and Hs (reason: they did not established well and not included in coexistence as well)
df_belowground_biomass3 <- df_belowground_biomass2[-which(df_belowground_biomass2$Species%in%c("Anthriscus sylvestris","Heracleum sphondylium")),]
df_belowground_biomass3 <- merge(df_belowground_biomass3 ,
                                 df_belowground_biomass3  %>% group_by(Plot_Nr) %>% summarise(Num.sps=length(Species)),by=c("Plot_Nr"))

df_belowground_biomass3$RYei <- 1/df_belowground_biomass3$Num.sps#expected relative abundance
df_belowground_biomass3$Yei <- df_belowground_biomass3$RYei*df_belowground_biomass3$Mi_Belowground_biomass#expected multifunctionality

Plot_level_NE_belowground_biomass <- df_belowground_biomass3 %>%
  group_by(Plot_Nr) %>%
  summarise(Yoi_Belowground_biomass = unique(Yoi_Belowground_biomass),
            sum_Yei = sum(Yei),
            NE = Yoi_Belowground_biomass - sum_Yei
  ) %>% ungroup()
names(Plot_level_NE_belowground_biomass)[2:4] <- c("obs.belowground_biomass", "exp.belowground_biomass", "NE.belowground_biomass")
##7. Soil_respiration
colnames(Mi_MegaData_functions)[14] <- "Mi_Soil_respiration"
df_Soil_respiration <- merge(df_MegaData_functions[,c(1:7,14,21:27)], Mi_MegaData_functions[,c(14,21:22,24)], by=c("N", "F", "Species"), all.x=T)

df_Soil_respiration2 <- df_Soil_respiration[!df_Soil_respiration$SD %in% 1,]
colnames(df_Soil_respiration2)[11] <- "Yoi_Soil_respiration"
#Now it is time to exclude As and Hs (reason: they did not established well and not included in coexistence as well)
df_Soil_respiration3 <- df_Soil_respiration2[-which(df_Soil_respiration2$Species%in%c("Anthriscus sylvestris","Heracleum sphondylium")),]
df_Soil_respiration3 <- merge(df_Soil_respiration3 ,
                              df_Soil_respiration3  %>% group_by(Plot_Nr) %>% summarise(Num.sps=length(Species)),by=c("Plot_Nr"))

df_Soil_respiration3$RYei <- 1/df_Soil_respiration3$Num.sps#expected relative abundance
df_Soil_respiration3$Yei <- df_Soil_respiration3$RYei*df_Soil_respiration3$Mi_Soil_respiration#expected multifunctionality

Plot_level_NE_Soil_respiration <-df_Soil_respiration3 %>%
  group_by(Plot_Nr) %>%
  summarise(Yoi_Soil_respiration = unique(Yoi_Soil_respiration),
            sum_Yei = sum(Yei),
            NE = Yoi_Soil_respiration - sum_Yei
  ) %>% ungroup()
names(Plot_level_NE_Soil_respiration)[2:4] <- c("obs.soil_respiration", "exp.soil_respiration", "NE.soil_respiration")
##8. Bglucosidase
colnames(Mi_MegaData_functions)[15] <- "Mi_Bglucosidase"
df_Bglucosidase <- merge(df_MegaData_functions[,c(1:7,15,21:27)], Mi_MegaData_functions[,c(15,21:22,24)], by=c("N", "F", "Species"), all.x=T)

df_Bglucosidase2 <- df_Bglucosidase[!df_Bglucosidase$SD %in% 1,]
colnames(df_Bglucosidase2)[11] <- "Yoi_Bglucosidase"
#Now it is time to exclude As and Hs (reason: they did not established well and not included in coexistence as well)
df_Bglucosidase3 <- df_Bglucosidase2[-which(df_Bglucosidase2$Species%in%c("Anthriscus sylvestris","Heracleum sphondylium")),]
df_Bglucosidase3 <- merge(df_Bglucosidase3,
                          df_Bglucosidase3 %>% group_by(Plot_Nr) %>% summarise(Num.sps=length(Species)),by=c("Plot_Nr"))

df_Bglucosidase3$RYei <- 1/df_Bglucosidase3$Num.sps#expected relative abundance
df_Bglucosidase3$Yei <- df_Bglucosidase3$RYei*df_Bglucosidase3$Mi_Bglucosidase#expected multifunctionality

Plot_level_NE_Bglucosidase <-df_Bglucosidase3 %>%
  group_by(Plot_Nr) %>%
  summarise(Yoi_Bglucosidase = unique(Yoi_Bglucosidase),
            sum_Yei = sum(Yei),
            NE = Yoi_Bglucosidase - sum_Yei
  ) %>% ungroup()
names(Plot_level_NE_Bglucosidase)[2:4] <- c("obs.Bglucosidase", "exp.Bglucosidase", "NE.Bglucosidase")
##9. Phosphatase
colnames(Mi_MegaData_functions)[16] <- "Mi_Phosphatase"
df_Phosphatase <- merge(df_MegaData_functions[,c(1:7,16,21:27)], Mi_MegaData_functions[,c(16,21:22,24)], by=c("N", "F", "Species"), all.x=T)

df_Phosphatase2 <- df_Phosphatase[!df_Phosphatase$SD %in% 1,]
colnames(df_Phosphatase2)[11] <- "Yoi_Phosphatase"
#Now it is time to exclude As and Hs (reason: they did not established well and not included in coexistence as well)
df_Phosphatase3 <- df_Phosphatase2[-which(df_Phosphatase2$Species%in%c("Anthriscus sylvestris","Heracleum sphondylium")),]
df_Phosphatase3 <- merge(df_Phosphatase3,
                         df_Phosphatase3%>% group_by(Plot_Nr) %>% summarise(Num.sps=length(Species)),by=c("Plot_Nr"))

df_Phosphatase3$RYei <- 1/df_Phosphatase3$Num.sps#expected relative abundance
df_Phosphatase3$Yei <- df_Phosphatase3$RYei*df_Phosphatase3$Mi_Phosphatase#expected multifunctionality

Plot_level_NE_Phosphatase <- df_Phosphatase3%>%
  group_by(Plot_Nr) %>%
  summarise(Yoi_Phosphatase = unique(Yoi_Phosphatase),
            sum_Yei = sum(Yei),
            NE = Yoi_Phosphatase - sum_Yei
  ) %>% ungroup()
names(Plot_level_NE_Phosphatase)[2:4] <- c("obs.Phosphatase", "exp.Phosphatase", "NE.Phosphatase")
##10. Carbon_storage
colnames(Mi_MegaData_functions)[17] <- "Mi_Carbon_storage"
df_carbon_storage <- merge(df_MegaData_functions[,c(1:7,17,21:27)], Mi_MegaData_functions[,c(17,21:22,24)], by=c("N", "F", "Species"), all.x=T)

df_carbon_storage2 <- df_carbon_storage[!df_carbon_storage$SD %in% 1,]
colnames(df_carbon_storage2)[11] <- "Yoi_Carbon_storage"
#Now it is time to exclude As and Hs (reason: they did not established well and not included in coexistence as well)
df_carbon_storage3 <- df_carbon_storage2[-which(df_carbon_storage2$Species%in%c("Anthriscus sylvestris","Heracleum sphondylium")),]
df_carbon_storage3 <- df_carbon_storage3 %>%
  group_by(Species) %>% mutate(Mi_Carbon_storage = ifelse(
    is.na(Mi_Carbon_storage), mean(Mi_Carbon_storage, na.rm = TRUE), Mi_Carbon_storage
  )) %>% ungroup()
df_carbon_storage3 <- merge(df_carbon_storage3,
                            df_carbon_storage3%>% group_by(Plot_Nr) %>% summarise(Num.sps=length(Species)),by=c("Plot_Nr"))

df_carbon_storage3$RYei <- 1/df_carbon_storage3$Num.sps#expected relative abundance
df_carbon_storage3$Yei <- df_carbon_storage3$RYei*df_carbon_storage3$Mi_Carbon_storage#expected multifunctionality

Plot_level_NE_carbon_storage <- df_carbon_storage3%>%
  group_by(Plot_Nr) %>%
  summarise(Yoi_Carbon_storage = unique(Yoi_Carbon_storage),
            sum_Yei = sum(Yei),
            NE = Yoi_Carbon_storage - sum_Yei
  ) %>% ungroup()
names(Plot_level_NE_carbon_storage)[2:4] <- c("obs.carbon_storage", "exp.carbon_storage", "NE.carbon_storage")
##subset(df_carbon_storage3, Plot_Nr %in% c(21, 49, 70))
##Plot 21, 49 and 70 there were missing values
##11. Organic.matter
colnames(Mi_MegaData_functions)[18] <- "Mi_Organic.matter"
df_Organic.matter <- merge(df_MegaData_functions[,c(1:7,18,21:27)], Mi_MegaData_functions[,c(18,21:22,24)], by=c("N", "F", "Species"), all.x=T)

df_Organic.matter2 <- df_Organic.matter[!df_Organic.matter$SD %in% 1,]
colnames(df_Organic.matter2)[11] <- "Yoi_Organic.matter"
#Now it is time to exclude As and Hs (reason: they did not established well and not included in coexistence as well)
df_Organic.matter3 <- df_Organic.matter2[-which(df_Organic.matter2$Species%in%c("Anthriscus sylvestris","Heracleum sphondylium")),]
df_Organic.matter3 <- df_Organic.matter3 %>%
  group_by(Species) %>% mutate(Mi_Organic.matter = ifelse(
    is.na(Mi_Organic.matter), mean(Mi_Organic.matter, na.rm = TRUE), Mi_Organic.matter
  )) %>% ungroup()
df_Organic.matter3 <- merge(df_Organic.matter3,
                            df_Organic.matter3%>% group_by(Plot_Nr) %>% summarise(Num.sps=length(Species)),by=c("Plot_Nr"))

df_Organic.matter3$RYei <- 1/df_Organic.matter3$Num.sps#expected relative abundance
df_Organic.matter3$Yei <- df_Organic.matter3$RYei*df_Organic.matter3$Mi_Organic.matter#expected multifunctionality

Plot_level_NE_Organic.matter <- df_Organic.matter3%>%
  group_by(Plot_Nr) %>%
  summarise(Yoi_Organic.matter = unique(Yoi_Organic.matter),
            sum_Yei = sum(Yei),
            NE = Yoi_Organic.matter - sum_Yei
  ) %>% ungroup()
names(Plot_level_NE_Organic.matter)[2:4] <- c("obs.organic.matter", "exp.organic.matter", "NE.organic.matter")

##12. soil.feeding.rate
colnames(Mi_MegaData_functions)[19] <- "Mi_soil.feeding.rate"
df_soil.feeding.rate <- merge(df_MegaData_functions[,c(1:7,19,21:27)], Mi_MegaData_functions[,c(19,21:22,24)], by=c("N", "F", "Species"), all.x=T)

df_soil.feeding.rate2 <- df_soil.feeding.rate[!df_soil.feeding.rate$SD %in% 1,]
colnames(df_soil.feeding.rate2)[11] <- "Yoi_soil.feeding.rate"
#Now it is time to exclude As and Hs (reason: they did not established well and not included in coexistence as well)
df_soil.feeding.rate3 <- df_soil.feeding.rate2[-which(df_soil.feeding.rate2$Species%in%c("Anthriscus sylvestris","Heracleum sphondylium")),]

df_soil.feeding.rate3 <- merge(df_soil.feeding.rate3,
                               df_soil.feeding.rate3%>% group_by(Plot_Nr) %>% summarise(Num.sps=length(Species)),by=c("Plot_Nr"))

df_soil.feeding.rate3$RYei <- 1/df_soil.feeding.rate3$Num.sps#expected relative abundance
df_soil.feeding.rate3$Yei <- df_soil.feeding.rate3$RYei*df_soil.feeding.rate3$Mi_soil.feeding.rate#expected multifunctionality

Plot_level_NE_soil.feeding.rate <- df_soil.feeding.rate3 %>%
  group_by(Plot_Nr) %>%
  summarise(Yoi_soil.feeding.rate = unique(Yoi_soil.feeding.rate),
            sum_Yei = sum(Yei),
            NE = Yoi_soil.feeding.rate - sum_Yei
  ) %>% ungroup()
names(Plot_level_NE_soil.feeding.rate)[2:4] <- c("obs.soil.feeding.rate", "exp.soil.feeding.rate", "NE.soil.feeding.rate")
##13. decomposition_rate
colnames(Mi_MegaData_functions)[20] <- "Mi_decomposition_rate"
df_decomposition_rate <- merge(df_MegaData_functions[,c(1:7,20,21:27)], Mi_MegaData_functions[,c(20,21:22,24)], by=c("N", "F", "Species"), all.x=T)
df_decomposition_rate2 <- df_decomposition_rate[!df_decomposition_rate$SD %in% 1,]
colnames(df_decomposition_rate2)[11] <- "Yoi_decomposition_rate"
#Now it is time to exclude As and Hs (reason: they did not established well and not included in coexistence as well)
df_decomposition_rate3 <- df_decomposition_rate2[-which(df_decomposition_rate2$Species%in%c("Anthriscus sylvestris","Heracleum sphondylium")),]
df_decomposition_rate3 <- df_decomposition_rate3%>%
  group_by(Species) %>% mutate(Mi_decomposition_rate = ifelse(
    is.na(Mi_decomposition_rate), mean(Mi_decomposition_rate, na.rm = TRUE), Mi_decomposition_rate
  )) %>% ungroup()

df_decomposition_rate3 <- merge(df_decomposition_rate3,
                                df_decomposition_rate3%>% group_by(Plot_Nr) %>% summarise(Num.sps=length(Species)),by=c("Plot_Nr"))

df_decomposition_rate3$RYei <- 1/df_decomposition_rate3$Num.sps#expected relative abundance
df_decomposition_rate3$Yei <- df_decomposition_rate3$RYei*df_decomposition_rate3$Mi_decomposition_rate#expected multifunctionality

Plot_level_NE_decomposition_rate <- df_decomposition_rate3 %>%
  group_by(Plot_Nr) %>%
  summarise(Yoi_decomposition_rate = unique(Yoi_decomposition_rate),
            sum_Yei = sum(Yei),
            NE = Yoi_decomposition_rate - sum_Yei
  ) %>% ungroup()
names(Plot_level_NE_decomposition_rate)[2:4] <- c("obs.decomposition_rate", "exp.decomposition_rate", "NE.decomposition_rate")

##combine together
all_NE_functions <- list(
  Plot_level_NE_above.biomass,
  Plot_level_NE_pathogen,
  Plot_level_NE_herbivory,
  Plot_level_NE_plant_N_uptake,
  Plot_level_NE_plant_P_uptake,
  Plot_level_NE_belowground_biomass,
  Plot_level_NE_Soil_respiration,
  Plot_level_NE_Bglucosidase,
  Plot_level_NE_Phosphatase,
  Plot_level_NE_Organic.matter,
  Plot_level_NE_soil.feeding.rate,
  Plot_level_NE_decomposition_rate,
  Plot_level_NE_carbon_storage
)#13 functions in total

merged_NE_functions <- reduce(all_NE_functions, ~ merge(.x, .y, by = "Plot_Nr", all = TRUE))
df_coexistence_functions <- merge(merged_NE_functions, sown.coexistence.Jun[,c(2:3,11:13)], by=c("Plot_Nr"), all.x=T)

df_coexistence_functions2 <- merge(df_coexistence_functions, SLA[,c(2:3,10:13)], all.x = F, by = c("Block","Plot_Nr") )
names(df_coexistence_functions2)[52:54] <- c("sownCWM_SLA", "sownMPD_SLA", "sownCWM_LDMC")
##A subset of data of 4 and 8 species plots
df_coexistence_functions2 <- df_coexistence_functions2[!df_coexistence_functions2$SD %in% 20,]##only work the the 4 and 8 species plots
names(df_coexistence_functions2)[c(49:51)] <- c("Pred.ND", "Pred.FD", "Pred.Indirect")

##Next, I calculate multifunctionality gain use net effects of individual functions
head(df_coexistence_functions2)
hist(df_coexistence_functions2$NE.above.biomass, main="NE.above.biomass", xlab="Values", col="skyblue", border="black")#
shapiro.test(df_coexistence_functions2$NE.above.biomass)#p>0.05, normal distribution

hist(df_coexistence_functions2$NE.pathogen, main="NE.pathogen", xlab="Values", col="skyblue", border="black")#
shapiro.test(df_coexistence_functions2$NE.pathogen)#p>0.05, normal distribution

hist(df_coexistence_functions2$NE.herbivory, main="NE.herbivory", xlab="Values", col="skyblue", border="black")#
shapiro.test(df_coexistence_functions2$NE.herbivory)#p<0.001

hist(df_coexistence_functions2$NE.belowground_biomass, main="NE.belowground_biomass", xlab="Values", col="skyblue", border="black")#
shapiro.test(df_coexistence_functions2$NE.belowground_biomass)#p<0.001

hist(df_coexistence_functions2$NE.soil_respiration, main="NE.soil_respiration", xlab="Values", col="skyblue", border="black")#
shapiro.test(df_coexistence_functions2$NE.soil_respiration)#p>0.05

hist(df_coexistence_functions2$NE.Bglucosidase, main="NE.Bglucosidase", xlab="Values", col="skyblue", border="black")#
shapiro.test(df_coexistence_functions2$NE.Bglucosidase)#p<0.01

hist(df_coexistence_functions2$NE.Phosphatase, main="NE.Phosphatase", xlab="Values", col="skyblue", border="black")#
shapiro.test(df_coexistence_functions2$NE.Phosphatase)#p<0.01

hist(df_coexistence_functions2$NE.soil.feeding.rate, main="NE.soil.feeding.rate", xlab="Values", col="skyblue", border="black")#
shapiro.test(df_coexistence_functions2$NE.soil.feeding.rate)#p>0.05

hist(df_coexistence_functions2$NE.decomposition_rate, main="NE.decomposition_rate", xlab="Values", col="skyblue", border="black")#
shapiro.test(df_coexistence_functions2$NE.decomposition_rate)#p>0.05

hist(df_coexistence_functions2$NE.organic.matter, main="NE.organic.matter", xlab="Values", col="skyblue", border="black")#
shapiro.test(df_coexistence_functions2$NE.organic.matter)#p<0.001

# Calculating multifunctionality from the set of "net functions" indicated, for each "i" threshold 
# scaling can be by any function specified in "sc", i.e. max, mean, sd etc.
# here sc = maxx scales each function using the mean of the fives maximum values
# sc = qtle scales each function using the 0.95 quantile
multi_all_net <- data.frame() 
for(i in seq(0.5, 0.8, by = 0.05)){
  multi <- multidiv(
    df_coexistence_functions2[c("NE.above.biomass", "NE.pathogen","NE.herbivory", 
                                "NE.belowground_biomass", "NE.soil_respiration", "NE.Bglucosidase", "NE.Phosphatase", "NE.organic.matter", "NE.soil.feeding.rate", "NE.decomposition_rate")]
    , threshold = i, sc = maxx
  )
  multi <- cbind(df_coexistence_functions2["Plot_Nr"], multi)
  multi$Threshold <- rep(i,length(multi[,1]))
  multi_all_net = rbind(multi_all_net, multi)
}

MegaData_net <- merge(multi_all_net[c("Plot_Nr", "m", "Threshold")], 
                      df_coexistence_functions2[c("Block", "Plot_Nr", "SD", "FD", "N", "F", "composition", 
                                                  "Pred.ND", "Pred.FD", "Pred.Indirect",  "sownCWM_SLA", "sownMPD_SLA")])

MegaData_net$Plot_Nr = as.factor(MegaData_net$Plot_Nr)
MegaData_net$Block = as.factor(MegaData_net$Block)
MegaData_net$Threshold_num = as.numeric(MegaData_net$Threshold)
MegaData_net$Threshold_num = scale(MegaData_net$Threshold_num)

##Just a simple check
ggplot(MegaData_net, aes(y = m, x = SD, color = as.factor(Threshold))) +
  geom_smooth(method = "lm", se = T, linewidth = 1.2, span = 0.5)+  
  scale_x_continuous(breaks = c(4, 8)) +  # Set custom x-axis breaks
  scale_color_viridis_d(option = "turbo") + facet_wrap(~ Threshold) +# Set colors
  theme_minimal() + theme(panel.grid = element_blank(), 
                          panel.border = element_rect(color = "black", fill = NA, linewidth = 1),
                          axis.line = element_line(color = "black", linewidth = 0.5),  
                          axis.ticks = element_line(color = "black", linewidth = 0.5))+ #
  labs(x = "Sown richness", y = "New net multifunctionality", color = "Threshold")

ggplot(MegaData_net, aes(x = Pred.ND, y = m)) +
  geom_hline(yintercept = 0, linetype = 2, colour = "grey70") +
  geom_point(size = 2.2, alpha = 0.7) +
  geom_smooth(method = "lm", se = TRUE) +
  facet_wrap(~ Threshold, scales = "free_y") +
  labs(x = "Predicted niche differences",
    y = "Ecosystem multifunctionality"
  ) +
  theme_bw() +
  theme(
    panel.grid = element_blank(),
    strip.background = element_rect(fill = "white")
  )

ggplot(df_coexistence_functions2, aes(x = Pred.ND, y = NE.above.biomass)) +
  geom_hline(yintercept = 0, linetype = 2, colour = "grey70") +
  geom_point(size = 2.2, alpha = 0.7) +
  geom_smooth(method = "lm", se = TRUE) +
  labs(x = "Predicted niche differences",
       y = "NE.belowground_biomass"
  ) +
  theme_bw() +
  theme(
    panel.grid = element_blank(),
    strip.background = element_rect(fill = "white")
  )

#########
##some checks
function_cols <- c(
  "NE.above.biomass",
  "NE.pathogen",
  "NE.herbivory", 
  "NE.soil_respiration",
  "NE.Bglucosidase",
  "NE.Phosphatase",
  "NE.organic.matter",
  "NE.soil.feeding.rate",
  "NE.decomposition_rate",
  "NE.belowground_biomass"
)

function_cols <- function_cols[function_cols %in% names(df_coexistence_functions2)]

scale_values <- sapply(df_coexistence_functions2[function_cols],  qtle)
scale_values#mean values of the top five functions
thresholds <- seq(0.5, 0.8, by = 0.05)
#how many plots pass the threshold then?
pass_table <- do.call(rbind, lapply(function_cols, function(fun) {
  
  x <- df_coexistence_functions2[[fun]]
  sc_value <- qtle(x)#check for maxx and qtle (95% quantiles)
  
  data.frame(
    Function = fun,
    Scale_value = sc_value,
    Threshold = thresholds,
    Raw_value_needed = thresholds * sc_value,
    N_plots_passing = sapply(thresholds, function(th) {
      sum(x > th * sc_value, na.rm = TRUE)
    })
  )
}))

pass_table
