
#### LLEGATS WP1 ####-
#### B3.AnalisiIFN_EDR
#### From IFN234 data, build CAPs, cluster and EDR

#Library
library(devtools);library(tidyverse);library(vegclust); library(gdata); library(ecoregime); library(purrr); library(readxl)
library(vegan); library(ecotraj); library(dbscan); library(stringr); library(cluster); library(ggplot2); library(sf)
# devtools::install_github(repo = "ameztegui/IFNr", dependencies = T, build_vignettes = F)
# install.packages("C:/Users/quimc/AppData/Local/R/win-library/4.4/IFNr_0.2.0.tar.gz", repos = NULL, type = "source")
library(IFNr)


#Load
load("C:/Users/quimc/OneDrive - udl.cat/Dades/IFN/IFN2_Spain.Rdata")
load("C:/Users/quimc/OneDrive - udl.cat/Dades/IFN/IFN3_Spain.Rdata")
load("C:/Users/quimc/OneDrive - udl.cat/Dades/IFN/IFN4_Spain.Rdata")
gdata::keep(PCDatosMap_IFN2, PCEspParc_IFN3, PCParcelas_IFN3, PCEspParc_IFN4, PCParcelas_IFN4,
            PCMayores_IFN2, PCMayores_IFN3, PCMayores_IFN4, sure=T)

source("Rscripts/funcsEDR.R")

#Arrange Quercus ilex ballota
parceles_045_245 <- PCMayores_IFN4 %>%filter(Especie %in% c("045", "245")) %>%
  distinct(Codigo, Especie) %>%count(Codigo) %>%filter(n == 2) #@ A les provincies d'interès no hi ha barreja de Ilex ilex i Ballota

ballota = PCMayores_IFN4 %>%filter(Sps_name=="Quercus ilex ssp. ballota") %>% distinct(Codigo) %>% pull(Codigo)

PCMayores_IFN2$Especie[PCMayores_IFN2$Especie == 45 & !(PCMayores_IFN2$Codigo %in% ballota)] <- 245
PCMayores_IFN3$Especie[PCMayores_IFN3$Especie == "045" & !(PCMayores_IFN3$Codigo %in% ballota)] <- "245"
PCMayores_IFN3$Sps_name[PCMayores_IFN3$Sps_name == "Quercus ilex" & !(PCMayores_IFN3$Codigo %in% ballota)] <- "Quercus ilex ssp. ballota"


#Useful df
prov_code = PCMayores_IFN3 %>% dplyr::select(Provincia, Prov_Name, CCAA)%>%
  distinct(Provincia, Prov_Name, CCAA)
sp_code = PCMayores_IFN3 %>% dplyr::select(Especie, Sps_name)%>%
  distinct(Especie, Sps_name)%>%
  filter(!is.na(Especie))



### 1. Clean data ####

##IFN2 
# quitar plantaciones 
no_plant_ifn2 <- PCDatosMap_IFN2 |> 
  filter(MASAB1 != "1"| is.na(MASAB1)) |> pull(Codigo)

# Quitar gestión (cortas)
no_cortas_ifn2 <- PCDatosMap_IFN2 |> 
  filter(CORTAS == "0" | is.na(CORTAS))|> pull(Codigo)

# Quitar gestión (mejora)
no_mejora_ifn2 <- PCDatosMap_IFN2 |> 
  filter(TRAVUELO1 == "0" | is.na(TRAVUELO1))|> pull(Codigo)


## IFN3 
# quitar plantaciones 
no_plant_ifn3 <- PCEspParc_IFN3 |> 
  filter(OrgMasa1 == "1") |> pull(Codigo)

# Quitar gestión (cortas)
no_cortas_ifn3 <- PCParcelas_IFN3 |> 
  filter(CortaReg == "0" | is.na(CortaReg))|> pull(Codigo)

# Quitar gestión (mejora)
no_mejora_ifn3 <- PCParcelas_IFN3 |> 
  filter(MejVue1 == "0" | is.na(MejVue1))|> pull(Codigo)


## IFN4 
# quitar plantaciones 
no_plant_ifn4 <- PCEspParc_IFN4 |> 
  filter(OrgMasa1 == "1") |> pull(Codigo)

# Quitar gestión (cortas)
no_cortas_ifn4 <- PCParcelas_IFN4 |> 
  filter(CortaReg == "0" | is.na(CortaReg))|> pull(Codigo)

# Quitar gestión (mejora)
no_mejora_ifn4 <- PCParcelas_IFN4 |> 
  filter(MejVue1 == "0" | is.na(MejVue1))|> pull(Codigo)

# Quitar tocones
no_tocones_ifn4 <- PCMayores_IFN4 |> 
  mutate(Tocon = if_else(OrdenIf4 == "444", "Si","No")) |> 
  group_by(Codigo, Tipo_Parc, Tocon) |> 
  summarise(N = n()) |> 
  mutate(freq = N/sum(N)) |> 
  filter(!Tocon == "Si" & freq > 0.3) |> 
  pull(Codigo)


## Global
filtros_IFN2 <- Reduce(intersect, 
                       list(no_plant_ifn2,no_cortas_ifn2,no_mejora_ifn2))

filtros_IFN3 <- Reduce(intersect, 
                       list(no_plant_ifn3,no_cortas_ifn3,no_mejora_ifn3))


filtros_IFN4 <- Reduce(intersect, 
                       list(no_plant_ifn4,no_cortas_ifn4,
                            no_mejora_ifn4,no_tocones_ifn4))

filtros_glob  <- Reduce(intersect, list(filtros_IFN2, filtros_IFN3,filtros_IFN4))
rm(no_cortas_ifn2, no_cortas_ifn3, no_cortas_ifn4, no_mejora_ifn2, no_mejora_ifn3, no_mejora_ifn4,
   no_plant_ifn2, no_plant_ifn3, no_plant_ifn4, no_tocones_ifn4,
   PCDatosMap_IFN2, PCEspParc_IFN3, PCEspParc_IFN4, PCParcelas_IFN3,PCParcelas_IFN4)
#*** això és per tot ESP.
#*** considera que per NAV no ens serveix IFN2



#### Burned plots ####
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

filtros_glob2 <- setdiff(filtros_glob,filtros_fire)






### 2. Abundance table and CAP ####
#### 2.0. DF main info ####
data = read.csv("Outputs/ModelData/ModelData_test.csv") #creat a WP1Landscape

df_parcelas = data%>%
  select(Parcela, Codigo, Tipo_Parc, prov, region, CoordX, CoordY, BA_total, 
         BA_mainSp,top_sp_BA,Dn_mean,Dn_sd,Dn_gini,n_trees,top_sp_trees,n_sp,For_NoFor56,
         tmean_wc, prep_wc, SoilQuality, Conti)%>%
  filter(region %in% c("AND","CAT")) %>%
  mutate(Codigo = substr(Parcela, 1, 6))%>%
  mutate(Region = case_when(
    prov == 8 ~ "Barcelona",
    prov %in% c(23,14) ~ "AndaluciaN",
    prov %in% c(11, 29) ~ "AndaluciaS"))%>%
  distinct()

## Treure deveses
ggplot(filter(df_parcelas, top_sp_BA==45), aes(x = Dn_mean, y = n_trees, color = Region)) +
  geom_point(size = 2) +                      
  labs(x = "Dn_mean",y = "Density (n_trees)",title = "Quercus ilex") +
  theme_minimal(base_size = 14) +               
  scale_color_brewer(palette = "Set1")

id_deveses = df_parcelas %>% filter(top_sp_BA==45) %>%
  filter(Dn_mean > 30 & n_trees < 200) %>%
  pull(Codigo)



#### 2.1 Abundace table per cd, sp and plot ####
# IFN2
PCMayores_IFN2_v2 = PCMayores_IFN2 %>% 
  mutate(Especie = str_pad(as.character(Especie), width = 3, pad = "0"))%>%
  mutate(Tipo_Parc="A1") %>% #no existeix Tipo_Parc a IFN2, però és necessari per get_BA()
  mutate(Parcela = paste0(Codigo, Tipo_Parc))%>%
  left_join(prov_code) %>%
  left_join(sp_code)

ab_ifn2 <- get_BA(IFN = "IFN2", df = filter(PCMayores_IFN2_v2, Codigo %in% filtros_glob), #filtros_IFN2
                  per_CD = TRUE , per_species = TRUE) %>%
  mutate(Edition = 2)%>%
  mutate(Parcela = paste0(Codigo, Tipo_Parc))

# IFN3
ab_ifn3 <- get_BA(IFN = "IFN3", df = filter(PCMayores_IFN3, Codigo %in% filtros_glob), #filtros_IFN3
                  per_CD = TRUE , per_species = TRUE) %>% 
  mutate(Edition = 3)%>%
  mutate(Parcela = paste0(Codigo, Tipo_Parc))

# IFN4
ab_ifn4 <- get_BA(IFN = "IFN4", df = filter(PCMayores_IFN4, Codigo %in% filtros_glob), #filtros_IFN4
                  per_CD = TRUE , per_species = TRUE) %>% 
  mutate(Edition = 4)%>%
  mutate(Parcela = paste0(Codigo, Tipo_Parc)) %>%
  mutate(Sps_name = case_when(Sps_name == "Quercus ilex ssp. Ilex" ~ "Quercus ilex",
                              TRUE ~ Sps_name )) #*mirar més sinònims o agrupacions

#Global
abund2 <- bind_rows(ab_ifn2, ab_ifn3, ab_ifn4) |> 
  mutate(ID = paste0(Codigo, "_", Edition)) %>% #agregar ID
  filter(!is.na(CD)) %>%
  filter(Tipo_Parc=="A1")%>%#!!* filtrar per tipus de parcela?
  group_by(Codigo) %>% #Filtrar para eliminar las que tienen menos de 2 ediciones del IFN
  filter(n_distinct(Edition) > 2) %>% 
  ungroup() %>%
  #Només BCN i And
  filter(Prov_Name %in% c("Barcelona", "Cadiz", "Cordoba", "Jaen", "Malaga")) %>%
  mutate(Region = case_when(
      Prov_Name == "Barcelona" ~ "Barcelona",
      Prov_Name %in% c("Cordoba", "Jaen") ~ "AndaluciaN",
      Prov_Name %in% c("Cadiz", "Malaga") ~ "AndaluciaS"))%>%
  #Edicio especies
  mutate(
    Sps_name2 = case_when(
      str_detect(Especie, "46$") ~ "Quercus suber",
      Especie == "045"           ~ "Quercus ilex ssp. ballota",
      Especie == "245"           ~ "Quercus ilex",
      TRUE                       ~ Sps_name)) %>% 
  mutate(Sps_name2 = if_else(Sps_name %in% c("Quercus canariensis"),
                             "Quercus canariensis",
                             if_else(Sps_name %in% c("Quercus faginea","Quercus humilis","Quercus pubescens"),#?pyrenaica
                                     "Quercus faginea", Sps_name2)))

#Test species
df_mainsp <- abund2 %>%
  group_by(Codigo, Edition, Sps_name2) %>% # BA per espècie
  summarise(BA_tot = sum(BA, na.rm = TRUE), .groups = "drop") %>%
  group_by(Codigo, Edition) %>% # BA total de la parcel·la
  mutate(BA_parcela = sum(BA_tot, na.rm = TRUE),
         prop_BA = BA_tot / BA_parcela) %>%
  slice_max(order_by = BA_tot, n = 1, with_ties = FALSE) %>% # espècie dominant
  #filter(prop_BA >= 0.5) %>%# filtre del 50 %
  ungroup() %>%
  select(Codigo, Edition, MainSp = Sps_name2) %>%
  pivot_wider(
    names_from = Edition,
    values_from = MainSp,
    names_prefix = "MainSpIFN")


table(df_mainsp$MainSpIFN4[df_mainsp$MainSpIFN4=="Quercus ilex ssp. ballota"])

    
##Sample 200 per region
sample <- abund2 %>% group_by(Codigo) %>% 
  filter(all(c(2,3,4) %in% Edition)) %>% 
  ungroup() %>% distinct(Codigo, Region) %>% 
  group_by(Region) %>%  slice_sample(n = 200) %>% # 200 parcel·les per CCAA 
  ungroup()
abundSample <- abund2 %>% filter(Codigo %in% sample$Codigo) #600 over 1499

## Per region
abundBCN <- abund2 %>% filter(Prov_Name == "Barcelona")
abundANDno <- abund2 %>% filter(Prov_Name %in% c("Cordoba", "Jaen"))
abundANDsu <- abund2 %>% filter(Prov_Name %in% c("Malaga", "Cadiz"))

##Per sp
abundPHalep = abund2 %>% filter(Codigo %in% df_mainsp$Codigo[df_mainsp$MainSpIFN4=="Pinus halepensis"])
  abundPHalep = abundPHalep %>% filter(!Codigo %in% c("081652","083359","081361","081685","081676","290941"))
abundPNigra = abund2 %>% filter(Codigo %in% df_mainsp$Codigo[df_mainsp$MainSpIFN4=="Pinus nigra"])
  abundPNigra = abundPNigra %>% filter(!Codigo %in% c("081697","081141","231364"))
abundPPinaster = abund2 %>% filter(Codigo %in% df_mainsp$Codigo[df_mainsp$MainSpIFN4=="Pinus pinaster"])
  abundPPinaster = abundPPinaster %>% filter(!Codigo %in% c("290886"))
abundPSylv = abund2 %>% filter(Codigo %in% df_mainsp$Codigo[df_mainsp$MainSpIFN4=="Pinus sylvestris"])
  abundPSylv = abundPSylv %>% filter(!Codigo %in% c("080453","082481"))
abundPPinea = abund2 %>% filter(Codigo %in% df_mainsp$Codigo[df_mainsp$MainSpIFN4=="Pinus pinea"])
  abundPPinea = abundPPinea %>% filter(!Codigo %in% c("230580","230347"))

abundQSuber = abund2 %>% filter(Codigo %in% df_mainsp$Codigo[df_mainsp$MainSpIFN4=="Quercus suber"])
abundQSuber = abundQSuber %>% filter(!Codigo %in% c("290651","140356","111011","140978","110661"))

abundQFag = abund2 %>% filter(Codigo %in% df_mainsp$Codigo[df_mainsp$MainSpIFN4=="Quercus faginea"])
  abundQFag = abundQFag %>% filter(!Codigo %in% c("080210","080211","080772","080834","081403","082425","110196","140916","290370","290400","290916"))
abundQFagBar = abundQFag %>% filter(Region=="Barcelona")
abundQFagAnd = abundQFag %>% filter(Region %in% c("AndaluciaS", "AndaluciaN"))

abundQCan = abund2 %>% filter(Codigo %in% df_mainsp$Codigo[df_mainsp$MainSpIFN4=="Quercus canariensis"])
abundQCan$Sps_name2 = ifelse(abundQCan$Sps_name2=="Quercus faginea" & abundQCan$Edition==2, "Quercus canariensis", abundQCan$Sps_name2)

abundQIlex = abund2 %>% filter(Codigo %in% df_mainsp$Codigo[df_mainsp$MainSpIFN4=="Quercus ilex ssp. ballota"])%>%
  filter(!Codigo %in% id_deveses) %>% 
  filter(Codigo %in% 
           (df_parcelas%>%filter(top_sp_BA==45 & BA_mainSp>=0.8)%>%pull(Codigo)))

abundQIlexBar = abundQIlex %>% filter(Region=="Barcelona")

problemQIlex = c("140595","140639","141167","141398","230073","230094","230132","230246","230247","230488","230489","230623",
                 "230704","230921","230945","231415","231539","231574","231643","231916","232018",
                 "290388","230014","141263","230117","140822","290783","141301")
abundQIlexAnd = abundQIlex %>% filter(Region %in% c("AndaluciaS", "AndaluciaN")) %>% 
  filter(!Codigo %in% problemQIlex)



#### 2.2 CAP (cummulative abundance profiles) ####
# Define stratum thresholds (classes of diameter)
cds <- seq(10,70,5)

# Stratify tree data using cds as structural variable and basal area as abundance
ifn <- stratifyvegdata(abund2, sizes1=cds, size1Column="CD", plotColumn="ID", speciesColumn="Sps_name", abundanceColumn="BA")
ifnSample <- stratifyvegdata(abundSample, sizes1=cds, size1Column="CD", plotColumn="ID", speciesColumn="Sps_name", abundanceColumn="BA")

ifnBCN <- stratifyvegdata(abundBCN, sizes1=cds, size1Column="CD",plotColumn="ID", speciesColumn="Sps_name", abundanceColumn="BA")
ifnANDno <- stratifyvegdata(abundANDno, sizes1=cds, size1Column="CD",plotColumn="ID", speciesColumn="Sps_name", abundanceColumn="BA")
ifnANDsu <- stratifyvegdata(abundANDsu, sizes1=cds, size1Column="CD",plotColumn="ID", speciesColumn="Sps_name", abundanceColumn="BA")

ifnPHalep <- stratifyvegdata(abundPHalep, sizes1=cds, size1Column="CD",plotColumn="ID", speciesColumn="Sps_name", abundanceColumn="BA")
ifnPNigra <- stratifyvegdata(abundPNigra, sizes1=cds, size1Column="CD",plotColumn="ID", speciesColumn="Sps_name", abundanceColumn="BA")
ifnPPinaster <- stratifyvegdata(abundPPinaster, sizes1=cds, size1Column="CD",plotColumn="ID", speciesColumn="Sps_name", abundanceColumn="BA")
ifnPSylv <- stratifyvegdata(abundPSylv, sizes1=cds, size1Column="CD",plotColumn="ID", speciesColumn="Sps_name", abundanceColumn="BA")
ifnPPinea <- stratifyvegdata(abundPPinea, sizes1=cds, size1Column="CD",plotColumn="ID", speciesColumn="Sps_name", abundanceColumn="BA")
ifnQSuber <- stratifyvegdata(abundQSuber, sizes1=cds, size1Column="CD",plotColumn="ID", speciesColumn="Sps_name2", abundanceColumn="BA")
ifnQFag <- stratifyvegdata(abundQFag, sizes1=cds, size1Column="CD",plotColumn="ID", speciesColumn="Sps_name2", abundanceColumn="BA") #! Sps_name2 on els roures estan junts
ifnQFagBar <- stratifyvegdata(abundQFagBar, sizes1=cds, size1Column="CD",plotColumn="ID", speciesColumn="Sps_name2", abundanceColumn="BA") #! Sps_name2 on els roures estan junts
ifnQFagAnd <- stratifyvegdata(abundQFagAnd, sizes1=cds, size1Column="CD",plotColumn="ID", speciesColumn="Sps_name2", abundanceColumn="BA") #! Sps_name2 on els roures estan junts
ifnQCan <- stratifyvegdata(abundQCan, sizes1=cds, size1Column="CD",plotColumn="ID", speciesColumn="Sps_name2", abundanceColumn="BA") #! Sps_name2 on els roures estan junts
ifnQIlex <- stratifyvegdata(abundQIlex, sizes1=cds, size1Column="CD",plotColumn="ID", speciesColumn="Sps_name2", abundanceColumn="BA")
ifnQIlexBar <- stratifyvegdata(abundQIlexBar, sizes1=cds, size1Column="CD",plotColumn="ID", speciesColumn="Sps_name2", abundanceColumn="BA")
ifnQIlexAnd <- stratifyvegdata(abundQIlexAnd, sizes1=cds, size1Column="CD",plotColumn="ID", speciesColumn="Sps_name2", abundanceColumn="BA")


# Create cumulative abundance profile (CAP) for each plot
ifn.CAP <- CAP(ifn)
ifn.CAP.Sample <- CAP(ifnSample)

ifn.CAP.BCN <- CAP(ifnBCN)
ifn.CAP.ANDno <- CAP(ifnANDno)
ifn.CAP.ANDsu <- CAP(ifnANDsu)

ifn.CAP.PHalep <- CAP(ifnPHalep)
ifn.CAP.PNigra <- CAP(ifnPNigra)
ifn.CAP.PPinaster <- CAP(ifnPPinaster)
ifn.CAP.PSylv <- CAP(ifnPSylv)
ifn.CAP.PPinea <- CAP(ifnPPinea)
ifn.CAP.QSuber <- CAP(ifnQSuber)
ifn.CAP.QFag <- CAP(ifnQFag)
ifn.CAP.QFagBar <- CAP(ifnQFagBar)
ifn.CAP.QFagAnd <- CAP(ifnQFagAnd)
ifn.CAP.QCan <- CAP(ifnQCan)
ifn.CAP.QIlex <- CAP(ifnQIlex)
ifn.CAP.QIlexBar <- CAP(ifnQIlexBar)
ifn.CAP.QIlexAnd <- CAP(ifnQIlexAnd)



### 3. Ecological Dynamic Regimes ####

#### 3.1. Distancia d'estat i trajectories ####
# Distància entre estats (cada estat = parcel·la+edition)
dStates <- vegdiststruct(ifn.CAP.PHalep, type = "cumulative", method = "bray") #ifn.CAP, ifn.CAP.BCN, ifn.CAP.ANDno, ifn.CAP.ANDsu
as.matrix(dStates)[1:6, 1:6]

# saveRDS(dStates, "Outputs/EDR/dStates.RDS") #ifn.CAP (abund2) que triga molt i així ja el tinc guardat
# dStates = readRDS("Outputs/EDR/dStates.RDS") #With ifn.CAP in abund2 (all Cat and And)

parcelas <- str_sub(labels(dStates), 1,6)
table(table(parcelas))
estados <- str_sub(labels(dStates), 8)


#Traj
traj <- defineTrajectories(d = dStates, sites = parcelas, surveys = as.integer(estados))
# Espacio de segmentos
dSegm <- segmentDistances(traj,distance.type = "directed-segment")
# Espacio de trayectorias
dTraj <- trajectoryDistances(traj,distance.type = "DSPD") #esta es la buena!!!! disimilaridad de trayectorias.


#### 3.2. Plots ####
## Plot edr
mds <- smacof::mds(dStates, ndim =3)
#kk=as.data.frame(mds$conf)

plot_edr(
  #as.matrix(dStates), #plotear per sp. leftjoin parcela, estado, spp principal, dStates, color
  mds$conf,
  trajectories = parcelas,
  states = as.integer(estados),
  initial = TRUE,               # marca el primer estat
  variable = as.integer(estados), 
  type = 'gradient',
  point.cex = 1.5,seg.lwd = 2,
  state.colors = c('orange','green','blue')) #IFN2 orange; IFN3 green; IFN4 blue


## Plot segons condicions
# Afegir df_parcelas info
df_states <- tibble(  id = labels(dStates),Codigo = str_sub(id, 1, 6),
                      Estado = as.integer(str_sub(id, 8)))%>%
  left_join(unique(df_parcelas%>%select(c(Codigo,For_NoFor56,top_sp_BA,Region ))), by = "Codigo")

sp_levels <- levels(factor(df_states$Region))
sp_colors <- setNames(rainbow(length(sp_levels)), sp_levels)
col_vector <- sp_colors[as.character(df_states$Region)]

sp_levels <- levels(factor(df_states$top_sp_BA))
sp_colors <- setNames(rainbow(length(sp_levels)), sp_levels)
col_vector <- sp_colors[as.character(df_states$top_sp_BA)]

sp_colors <- setNames(c("forestgreen","darkorange"), levels(factor(df_states$For_NoFor56)))
col_vector <- sp_colors[as.character(df_states$For_NoFor56)]

plot_edr(
  mds$conf,
  trajectories = str_sub(rownames(mds$conf),1,-3),
  #states = as.integer(factor(rownames(mds$conf),-1,-1)), # Apanyu Martina
  #states = as.integer(factor(df_states$Region)), # #Region
  #states = as.integer(factor(df_states$top_sp_BA)), # top sp BA
  states = as.integer(factor(df_states$For_NoFor56)), # For NoFor
  initial = TRUE,
  type = 'states', 
  #axes = c(2, 3),
  point.cex = 1.5,
  seg.lwd = 2,
  state.colors = col_vector
)
legend("topright", legend = sp_levels,col = sp_colors,pch = 16,pt.cex = 1.5, bty = "n")



#### 3.3. RETRA-EDR ####
# extracció de trajectòries representatives per tot el conjunt (o per cluster)
traj_names <- traj$metadata$sites      # vector de trajectòries (p.ex. "123456")
states_all <- traj$metadata$surveys    # vector amb l'estat IFN corresponent
d_traj <- traj$d                       # distància entre trajectòries (classe 'dist')

#Only forest
forest_plots <- df_parcelas$Codigo[df_parcelas$For_NoFor56=="Forest" & df_parcelas$Codigo %in% unique(parcelas)]
idx <- traj_names %in% forest_plots
traj_sub <- traj_names[idx]
states_sub <- states_all[idx]
dmat <- as.matrix(d_traj)
d_sub <- as.dist(dmat[idx, idx])

## Retra EDR. Important: minSegs = ?
ReTra <- retra_edr(d = dStates, trajectories = traj$metadata$sites, states = as.integer(traj$metadata$surveys), minSegs=6)
ReTraFor <- retra_edr(d = d_sub, trajectories = traj_sub, states = states_sub, minSegs=6) #only forest
summary(ReTra)  
View(as.data.frame(summary(ReTra)))
plot(x = ReTra, d = dStates, trajectories = traj$metadata$sites, states =  as.integer(traj$metadata$surveys), 
     select_RT = "T3",
     traj.colors = "lightblue", RT.colors = "orange", sel.color = "darkgreen",
     link.lty = 1, asp = 1, main = "Representative trajectories - EDR")

#Seleccionar la millor
ReTraSel = ReTra$T3 
ReTraForSel = ReTraFor$T1 




df_rel_all  <- compute_relative_positions(ReTraSel, traj)
colnames(df_rel_all) = c("Codigo", "RelPosAll_mean", "RelPosAll_min" , "RelPosAll_max")
df_rel_forest <- compute_relative_positions(ReTraForSel, traj) 
colnames(df_rel_all) = c("Codigo", "RelPosFor_mean", "RelPosFor_min" , "RelPosFor_max")

df_rel = df_rel_all %>% left_join(df_rel_forest)



#### 3.3 EDR_metrics ####
## dDis
parcelas_unique <- unique(parcelas)
forest_plots <- df_parcelas$Codigo[df_parcelas$For_NoFor56=="Forest" & df_parcelas$Codigo %in% parcelas_unique]
Noforest_plots <- df_parcelas$Codigo[df_parcelas$For_NoFor56=="NoForest" & df_parcelas$Codigo %in% parcelas_unique]
traj_names <- unique(parcelas) 
dmat <- as.matrix(dTraj)

# dataframe resultat
df_dis <- data.frame(Codigo = parcelas_unique,dDis_all = NA_real_, dDis_forest = NA_real_,dDis_Noforest = NA_real_)

#Loop
for (p in parcelas_unique) { #p="083545"
  # 1. dDis respecte TOTES forest
  # referències forest excloent p
  refs_for <- setdiff(forest_plots, p) #Forest
  refs_Nofor <- setdiff(Noforest_plots, p) #NoForest
  refs_all <- setdiff(parcelas_unique, p) #all
  
  if (length(refs_Nofor) > 0) {
    # trajectòries forest
    traj_forest <- intersect(traj_names, forest_plots)
    traj_Noforest <- intersect(traj_names, Noforest_plots)
    traj_all <- intersect(traj_names, parcelas_unique)
    
    # assegurem que p hi sigui (si és NoForest)
    if (!(p %in% traj_forest)) {  traj_forest <- c(traj_forest, p) }
    if (!(p %in% traj_Noforest)) {  traj_Noforest <- c(traj_Noforest, p) }
    if (!(p %in% traj_all)) {  traj_all <- c(traj_all, p) }
    
    # subsetting de la matriu de distàncies
    dTraj_forest <- dmat[traj_forest, traj_forest, drop = FALSE]
    dTraj_Noforest <- dmat[traj_Noforest, traj_Noforest, drop = FALSE]
    dTraj_all <- dmat[traj_all, traj_all, drop = FALSE]
    
    # dDis
    df_dis$dDis_forest[df_dis$Codigo == p] <- dDis(d = dTraj_forest, d.type = "dTraj",
                                                trajectories = traj_forest,reference = p,w.type = "none")
    df_dis$dDis_Noforest[df_dis$Codigo == p] <- dDis(d = dTraj_Noforest, d.type = "dTraj",
                                                   trajectories = traj_Noforest,reference = p,w.type = "none")
    df_dis$dDis_all[df_dis$Codigo == p] <- dDis(d = dTraj_all, d.type = "dTraj",
                                                trajectories = traj_all,reference = p,w.type = "none")
  }
}

df_dis$dDis_own  = ifelse(df_dis$Codigo%in%forest_plots, df_dis$dDis_forest, df_dis$dDis_Noforest)




##TrajectoryLengths
df_length = trajectoryLengths(traj)
df_length$Codigo = rownames(df_length)
colnames(df_length) = c("LengthS1", "LengthS2", "LengthTraj", "Codigo")




# Join all
df_all<- df_parcelas %>%
  left_join(df_mainsp, by="Codigo") %>%
  right_join(df_dis, by = "Codigo") %>%
  left_join(df_length, by="Codigo") %>%
  left_join(df_rel, by="Codigo")
  
#plots
boxplot(dDis_all ~ For_NoFor56, data = df_all, main="Dispersion")
boxplot(LengthTraj ~ For_NoFor56, data = df_all, main="Trajectory length")
boxplot(RelPos_mean ~ For_NoFor56, data = df_all, main="Relative position to Rep.Traj")



### 4. EDR data frame ####

#Set params
EDRparams_df <- data.frame(
  sp = c("24", "25", "26", "21","23","45bar","45and","46","44bar","44and","47"),
  ifnCAP = c("ifn.CAP.PHalep","ifn.CAP.PNigra","ifn.CAP.PPinaster","ifn.CAP.PSylv","ifn.CAP.PPinea",
             "ifn.CAP.QIlexBar","ifn.CAP.QIlexAnd","ifn.CAP.QSuber","ifn.CAP.QFagBar","ifn.CAP.QFagAnd","ifn.CAP.QCan"),
  RetraT = c("T14", "T1", "T4", "T3","T2","T1","T1","T5", "T1","T1", "T3"),
  ForRetraT = c("T6", "T1", "T1", "T1","T1","T1","T3", "T6", "T1","T1", "T2"),
  stringsAsFactors = FALSE)

#Run function
edr_fn
  compute_relative_positions

#Un cas
# kk=edr_fn(ifnCAP = ifn.CAP.PPinaster, RetraT = "T3", ForRetraT = "T1")

#All species
EDR_all <- lapply(EDRparams_df$sp, function(sp) {
  edr_fn(sp = sp, EDRparams_df = EDRparams_df)
})
names(EDR_all) <- EDRparams_df$sp

#Dataframe final
df_EDR <- do.call(rbind,
                  lapply(names(EDR_all), function(sp) {
                    df <- EDR_all[[sp]]$df_all
                    df$sp <- sp
                    df}))

df_EDR$LengthDif = df_EDR$LengthS2-df_EDR$LengthS1

write.csv(df_EDR, "Outputs/ModelData/ModelDataEDR.csv", row.names = FALSE)



## Estract mds for pot
edr_df <- data.frame(D1 = numeric(),D2 = numeric(),D3 = numeric(),
                     ID = character(),Codigo = character(),Edition = character(),sp = character(),
                     stringsAsFactors = FALSE)

retra_df <- data.frame(Traj = character(),Codigo = character(),Edition = character(), 
                       D1 = numeric(), D2 = numeric(), D3 = numeric(), Order = numeric(),
                       sp = character(),stringsAsFactors = FALSE)


mds_fn <- function(sp, EDRparams_df) {
  #@ sp=24; ifnCAP = ifn.CAP.PHalep; RetraT = "T3"; ForRetraT = "T2"
  
  ## Params
  pars <- EDRparams_df[EDRparams_df$sp == sp, ]
  if (nrow(pars) != 1)
    stop("sp no única o no trobada a EDRparams_df")
  ifnCAP  <- get(pars$ifnCAP)
  RetraT  <- pars$RetraT
  
  ## EDR
  dStates <- vegdiststruct(ifnCAP,type = "cumulative",method = "bray")
  parcelas <- str_sub(labels(dStates), 1,6)
  estados <- str_sub(labels(dStates), 8)
  traj <- defineTrajectories(d = dStates,sites = parcelas,surveys = as.integer(estados))
  
  ## MDS
  mds <- smacof::mds(dStates, ndim = 3)
  kk <- as.data.frame(mds$conf)
  kk$ID <- rownames(kk)
  
  kk=as.data.frame(mds$conf) %>% 
    mutate(ID=rownames(kk),
           Codigo = str_sub(ID, 1, 6),
           Edition = str_sub(ID,8),
           sp = sp)
  
  ## ReTra
  ReTra <- retra_edr(d = dStates,trajectories = traj$metadata$sites,states = as.integer(traj$metadata$surveys),minSegs = 6)
  
  parse_segment <- function(x) {
    tibble(Codigo  = stringr::str_extract(x, "^\\d+"),
      Edition_from = as.integer(stringr::str_extract(x, "(?<=\\[)\\d")),
      Edition_to   = as.integer(stringr::str_extract(x, "(?<=-)\\d")))
    }
  
  build_rr_from_ReTra <- function(ReTra, RetraT, kk, sp) {
    segs <- ReTra[[RetraT]]$Segments
    seg_df <- purrr::map_dfr(segs, parse_segment)
    rr <- purrr::map_dfr(1:nrow(seg_df), function(i) {
      
      s <- seg_df[i, ]
      kk %>%
        filter(Codigo == s$Codigo,
          Edition %in% c(s$Edition_from, s$Edition_to)) %>%
        mutate(
          Traj = RetraT,
          sp = sp,
          Ordre = (i - 1) * 2 + row_number())})
    
    rr %>%select(Traj, Codigo, Edition, D1, D2, D3, Ordre, sp)
  }
  
  
  #Run
  rr <- build_rr_from_ReTra(ReTra = ReTra, RetraT = RetraT, kk = kk, sp= sp)
  
  ## --- Retornem TOT
  return(list(edr = kk,retra = rr))
}


#Run
for (sp in EDRparams_df$sp) {
  res <- mds_fn(sp, EDRparams_df)
  edr_df   <- rbind(edr_df,   res$edr)
  retra_df <- rbind(retra_df, res$retra)
  cat(paste(sp, "\n"))
}

write.csv(edr_df, "Outputs/EDR/EDRCoords.csv", row.names = FALSE)
write.csv(retra_df, "Outputs/EDR/ReTraCoords.csv", row.names = FALSE)

