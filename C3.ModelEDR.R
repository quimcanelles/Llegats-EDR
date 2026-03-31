#### LLEGATS WP1 ####-
#### C2.Model

library(dplyr); library(ggplot2); library(tidyr); library(gridExtra);library(ggrepel); library(RColorBrewer)
library(corrplot); library(sjPlot); library(car); library(rstatix); library(mgcv); library(spdep); library(readxl)

source("Rscripts/funcsEDR.R")


#Load
data = read.csv("Outputs/ModelData/ModelDataEDR.csv")
names(data)

data = data %>% 
  mutate(sp = dplyr::recode(sp,"44and" = "44","44bar" = "44",
                     "45and" = "45","45bar" = "45"))

#ParaData
sapply(data, function(x) sum(is.na(x)))
data <- data[!is.na(data$BA_total), ]
data <- data[!is.na(data$For_NoFor56), ]

#
columns_logst <- c("BA_total", "BA_mainSp","Dn_mean","Dn_sd","Dn_gini","n_trees","n_sp",
                   "dDis_all","dDis_forest","dDis_Noforest","dDis_own","LengthS1","LengthS2","LengthTraj",    
                   "RelPosAll_mean","RelPosAll_min","RelPosAll_max","RelPosFor_mean","RelPosFor_min","RelPosFor_max",
                   "tmean_wc","prep_wc","SoilQuality","Conti")
datalog = data
datalog[paste0(columns_logst, "_log")] <- log(datalog[columns_logst] + 1)

#
cols_to_scale <- c(columns_logst, paste0(columns_logst, "_log"))
datast = datalog
datast[, cols_to_scale] <- lapply(datalog[, cols_to_scale], scale)



### 1. Exporing data ####

#### 1.0. Burned plots ####
#Coords IFN
real_coor_spain <- read_excel("C:/Users/quimc/OneDrive - udl.cat/Dades/IFN/COORD IFN3-4 MEJORADAS_ED50-ETRS89_MÁXIMA ACTUALIDAD_24_07_2025/COORD IFN3-4 MEJORADAS_ED50-ETRS89_MÁXIMA ACTUALIDAD_24_07_2025.xlsx") %>%
  filter(!is.na(XETRS89_H30) & !is.na(YETRS89_H30))
pts <- st_as_sf(real_coor_spain,coords = c("XETRS89_H30", "YETRS89_H30"),crs = 25830,remove = FALSE)
pts$is_ifn <- TRUE

#Incendis
fires = st_read("C:/Users/quimc/OneDrive - udl.cat/Dades/Fires_Spain/Fires_Spain.shp") %>% 
  filter(anyo > 1985 & anyo < 2016)
#st_crs(fires); st_crs(pts)

#Intersecció
idx_burned <- st_intersects(pts, fires, sparse = FALSE)
pts$burned_8615 <- apply(idx_burned, 1, any)

filtros_fire <- pts %>% filter(burned_8615) %>% pull(Codigo)

datast = datast %>% filter(!Codigo %in% filtros_fire)



#### 1.1. Normal and qqplot ####
create_density_qqplot

names(datast)

create_density_qqplot(datast, "dDis_all")
create_density_qqplot(datast, "dDis_all_log")
create_density_qqplot(datast, "dDis_forest")
create_density_qqplot(datast, "dDis_forest_log")
create_density_qqplot(datast, "LengthTraj")
create_density_qqplot(datast, "LengthTraj_log")
create_density_qqplot(datast, "RelPosAll_mean")
create_density_qqplot(datast, "RelPosAll_mean_log")
create_density_qqplot(datast, "RelPosFor_mean")
create_density_qqplot(datast, "RelPosFor_mean_log")

create_density_qqplot(datast, "tmean_wc")
create_density_qqplot(datast, "tmean_wc_log")
create_density_qqplot(datast, "prep_wc")
create_density_qqplot(datast, "prep_wc_log")
create_density_qqplot(datast, "SoilQuality")
create_density_qqplot(datast, "SoilQuality_log")
create_density_qqplot(datast, "Conti")
create_density_qqplot(datast, "Conti_log")



#### 1.2 Correlation and VIF ####
names(datast)

###Correlation
cor_matrix <- round(cor(na.omit(datast[, c(#"BA_total_log","Dn_mean_log","Dn_sd_log","Dn_gini","n_sp_log","n_trees_log",
                                           "dDis_all","LengthTraj","RelPosAll_mean",
                                            "tmean_wc","prep_wc_log","SoilQuality","Conti")])),3) #
corrplot(cor_matrix, method = "color")
## ntrees està relacionat amb BA i DN. Eliminar ntrees
##DnSd i DnGini correlacionats, només un
#Prep i Conti estan 0.65. Es pot gnorar Conti.

###VIF
mod = lm(RelPosAll_mean ~ as.factor(For_NoFor56)+tmean_wc_log + prep_wc_log + SoilQuality + Conti, data = datast) #dDis_all, LengthTraj, RelPosAll_mean
vif(mod)


#### 1.3. Preliminar plots ####
PlotBoxplot_fn(datast,"For_NoFor56", "dDis_all", sub_sp="24") #dDis_forest
PlotBoxplot_fn(datast,"For_NoFor56", "LengthTraj", sub_sp="45bar")
PlotBoxplot_fn(datast,"For_NoFor56", "RelPosAll_mean", sub_sp="45bar") #RelPosFor_mean





### 2. Models ####
#### Summary data ####
summary <- data %>%
  group_by(sp, For_NoFor56) %>%
  summarise(
    dDis_all_mean = mean(dDis_all, na.rm = TRUE),
    dDis_all_min  = min(dDis_all, na.rm = TRUE),
    dDis_all_max  = max(dDis_all, na.rm = TRUE),
    
    RelPosAll_mean_mean = mean(RelPosAll_mean, na.rm = TRUE),
    RelPosAll_mean_min  = min(RelPosAll_mean, na.rm = TRUE),
    RelPosAll_mean_max  = max(RelPosAll_mean, na.rm = TRUE),
    
    LengthTraj_mean = mean(LengthTraj, na.rm = TRUE),
    LengthTraj_min  = min(LengthTraj, na.rm = TRUE),
    LengthTraj_max  = max(LengthTraj, na.rm = TRUE),
    
    n = n(),
    .groups = "drop"
  )

summary_wide <- summary %>%
  select(-n) %>%   # si no vols considerar la mida de mostra
  pivot_longer(
    cols = -c(sp, For_NoFor56),
    names_to = "metric",
    values_to = "value"
  ) %>%
  pivot_wider(
    names_from = For_NoFor56,
    values_from = value
  ) %>% 
  mutate(percent = 100*(NoForest-Forest)/Forest,
         diff = NoForest-Forest)



#### All spp ####
ModTestEDR_fn #Considerar si incloure Conti com a variable predictiva o no.

#Arrange data
datast = datast %>%   mutate(
  For_NoFor56 = factor(For_NoFor56),
  SoilQuality = as.numeric(SoilQuality),
  Region      = factor(Region),
  tmean_wc = as.numeric(tmean_wc),
  prep_wc_log = as.numeric(prep_wc_log),
  dDis_all = as.numeric(dDis_all),
  RelPosAll_mean = as.numeric(RelPosAll_mean),
  LengthTraj = as.numeric(LengthTraj))

modDis_all = ModTestEDR_fn(datast, var="dDis_all")
modLength_all = ModTestEDR_fn(datast, var="LengthTraj")
modRelPos_all = ModTestEDR_fn(datast, var="RelPosAll_mean")

modDis_all$MoranGamm
modLength_all$MoranGamm
modRelPos_all$MoranGamm

modDis_all$gammSum
modLength_all$gammSum
modRelPos_all$gammSum


#Plot
tab_xtab(var.row = data$sp, var.col = data$For_NoFor56, show.row.prc = T)
plot_grpfrq(var.cnt = data$sp, var.grp = data$For_NoFor56)

plot_model(modDis_all$gamm,type = "pred",terms = "For_NoFor56",ci.lvl = 0.95)
plot_model(modRelPos_all$gamm,type = "pred",terms = "For_NoFor56",ci.lvl = 0.95)
plot_model(modLength_all$gamm,type = "pred",terms = "For_NoFor56",ci.lvl = 0.95)



#### Per spp ####
ModEDRsp = list()
for (isp in c("21", "23", "24", "25", "26", "44", "45", "46", "47" )){
  #isp="71"
  #Results
  modDis_spp = ModTestEDR_fn(datast, var="dDis_all", sub_sp=isp)
  modLength_spp = ModTestEDR_fn(datast, var="LengthTraj", sub_sp=isp)
  modRelPos_spp = ModTestEDR_fn(datast, var="RelPosAll_mean", sub_sp=isp)
  
  Mod_ls <- list(modDis_spp = modDis_spp, modLength_spp = modLength_spp, modRelPos_spp = modRelPos_spp)
  
  ModEDRsp[[isp]] <- Mod_ls
  
  cat(paste("Species", isp, "\n"))
}

## Moran
spp <- names(ModEDRsp)
mods <- unique(unlist(lapply(ModEDRsp, names)))

Moran_df <- matrix(NA_real_,nrow = length(spp),ncol = length(mods),
                   dimnames = list(spp, mods)) |> as.data.frame()
for (i in spp) {
  for (m in mods) {
    Moran_df[i, m] <- tryCatch(ModEDRsp[[i]][[m]]$MoranGamm$p.value, #MoranLm$p.value
                               error = function(e) NA_real_)
  }
}
#@ Un cop provat amb MoranGamm i MoranLm, dona molts menys problemes Gamm. Ens quedem aquest model


#Models
ModEDRsp$"24"$modLength_spp$gammSum
plot_model(ModEDRsp$"24"$modLength_spp$gamm, show.values = T)
tab_model(ModEDRsp$"24"$modLength_spp$gamm)


##Interpretació
#@ Es pot mirar també sobre el model (lm), però els resultats no son gaire millors a més dels problemes amb Moran
Results_df <- do.call(rbind,
                      lapply(names(ModEDRsp), function(sp) {
                        do.call(rbind,
                                lapply(names(ModEDRsp[[sp]]), function(modname) {
                                  extract_gamm_terms(mod = ModEDRsp[[sp]][[modname]],sp = sp,var_resp = modname)
                                })
                        )
                      })
)
Results_df$signif <- Results_df$p_val < 0.05


#For no For
ForNoFor_df = Results_df %>%
  filter(var_expl=="For_NoFor56NoForest")%>%
  select(sp, var_resp, estimate, p_val, signif) %>%
  arrange(var_resp, sp)

ggplot(ForNoFor_df,aes(x = sp,y = var_resp,fill = signif)) +
  geom_tile(color = "grey30") +
  scale_fill_manual(values = c("TRUE" = "coral3","FALSE" = "grey80"),name = "p < 0.05") +
  theme_minimal() +
  labs(x = "Espècie",y = "Variable resposta",title = "Significació de For_NoFor56")

ggplot(ForNoFor_df,aes(x = sp,y = var_resp)) +
  geom_point(aes(color = estimate,shape = signif),size = 4) +
  scale_color_gradient2(low = "coral3",mid = "white",high = "aquamarine4",midpoint = 0) +
  theme_minimal() +
  labs(color = "Estimate",shape = "p < 0.05")

#% de canvi entre Forest NoForest
kk = data %>% 
  group_by(For_NoFor56, sp) %>% 
  summarise(mDis = mean(dDis_all),
            mPos = mean(RelPosAll_mean),
            mLength = mean(LengthTraj)) %>%
  tidyr::pivot_wider(
    names_from = For_NoFor56,
    values_from = c(mDis, mPos, mLength)) %>%
  mutate(
    perc_mDis    = (mDis_NoForest    - mDis_Forest)    / mDis_Forest    * 100,
    perc_mPos    = (mPos_NoForest    - mPos_Forest)    / mPos_Forest    * 100,
    perc_mLength = (mLength_NoForest - mLength_Forest) / mLength_Forest * 100)%>%
  select(sp, starts_with("perc_"))


#Other var
var = "tmean_wc" #"tmean_wc" "prep_wc_log" "Conti"           
Results_df %>%
  filter(var_expl==var)%>%
  select(sp, var_resp, estimate, p_val, signif) %>%
  arrange(var_resp, sp)%>%
  ggplot()+
  # aes(x = sp,y = var_resp,fill = signif) +
  #   geom_tile(color = "grey30") +
  #   scale_fill_manual(values = c("TRUE" = "coral3","FALSE" = "grey80"),name = "p < 0.05") +
  #   theme_minimal() +
  #   labs(x = "Espècie",y = "Variable resposta",title = paste("Significació de", var))
  aes(x = sp,y = var_resp) +
  geom_point(aes(color = estimate,shape = signif),size = 4) +
  scale_color_gradient2(low = "coral3",mid = "white",high = "aquamarine4",midpoint = 0) +
  theme_minimal() +
  labs(color = "Estimate",shape = "p < 0.05",title = paste("Significació de", var))



##Plots
