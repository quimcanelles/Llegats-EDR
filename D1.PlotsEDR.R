
#### LLEGATS WP1 EDR ####-
#### D1.Plots_EDR

library(dplyr); library(ggplot2); library(patchwork); library(purrr); library(stringr)


### EDR trajectories plot ####

#Load
ModData = read.csv("Outputs/ModelData/ModelData_test.csv")
edr_df = read.csv("Outputs/EDR/EDRCoords.csv")
retra_df = read.csv("Outputs/EDR/ReTraCoords.csv")

edr_df = edr_df %>% 
  left_join(ModData %>% filter(buffer==500) %>% select(Codigo,For_NoFor56))%>%
  arrange(Codigo, Edition)

kk=filter(edr_df, sp=="24")

# Function
plot_edr_sp <- function(sp_id, edr_df, retra_df) {
  #@sp_id=24
  
  edr_sp <- edr_df %>% filter(sp == sp_id)
  retra_sp <- retra_df %>% filter(sp == sp_id)
 
  ggplot() +
    # EDR trajectories (NF / OF)
    geom_path(data = edr_sp,
              aes(D1, D2, group = Codigo),
              color = "grey40",linewidth = 0.4, alpha = 1) +
    
    # Initial state (Edition == 2)
    geom_point(data = edr_sp %>% filter(Edition == 2),
      aes(D1, D2, color = For_NoFor56),
      size = 1.5) +
    
    # Arrows for transitions (Edition > 2)
    geom_segment(data = edr_sp %>%
                   group_by(Codigo) %>%
                   mutate(D1_prev = lag(D1),D2_prev = lag(D2)) %>%
                   filter(!is.na(D1_prev)),
      aes(x = D1_prev, y = D2_prev,
          xend = D1, yend = D2,
        color = For_NoFor56),
      arrow = arrow(length = unit(0.25, "cm"),type="closed"),
      linewidth = 0.0000001) +
    
    
    # ReTra line
    geom_path(data = retra_sp,
      aes(D1, D2, group = Traj),
      colour = "darkred",linewidth = 2) +
    
    # ReTra arrows
    geom_segment(data = retra_sp %>%
                   group_by(Traj) %>%
                   mutate(D1_prev = lag(D1),D2_prev = lag(D2)) %>%
                   filter(!is.na(D1_prev)),
      aes(x = D1_prev, y = D2_prev,
        xend = D1, yend = D2),
      arrow = arrow(length = unit(0.4, "cm"), type="closed"),
      colour = "darkred",linewidth = 1.2) +
    
    # Scales & theme
    scale_color_manual(values = c("NoForest" = "orange", "Forest" = "aquamarine4")) +
    
    #coord_equal() +
    theme_minimal() +
    theme(legend.position = "none",
      panel.grid.minor = element_blank()) +
    
    labs(title = paste("Species", sp_id),x = "Axis 1",y = "Axis 2")
}

#Run
plot_edr_sp(sp_id = 24, edr_df = edr_df,retra_df = retra_df)

#Run composition
sp_list <- sort(unique(edr_df$sp))
plots <- lapply(sp_list, 
                plot_edr_sp, edr_df = edr_df, retra_df = retra_df)

wrap_plots(plots, ncol = 4)


#Opció 3D
library(plotly)

kk <- edr_df %>% filter(sp == "24")
tt = retra_df %>% filter(sp == "24")

plot_ly() %>%
  add_trace(data = kk,
            x = ~D1, y = ~D2, z = ~D3,
            type = "scatter3d",
            mode = "lines",
            color = ~For_NoFor56,
            opacity = 0.5) %>%
  add_trace(data = tt,
            x = ~D1, y = ~D2, z = ~D3,
            type = "scatter3d",
            mode = "lines+markers",
            line = list(color = "darkred", width = 6),
            name = "ReTra")





### Violin plots ####
data = read.csv("Outputs/ModelData/ModelDataEDR.csv")
names(data)
data <- data[!is.na(data$For_NoFor56), ]

data = data %>% 
  mutate(sp = recode(sp,"44and" = "44","44bar" = "44",
                     "45and" = "45","45bar" = "45"))
#
plot_violin_edr <- function(data, metric, sp_id, ylab = metric, ylim = NULL) {
  #@data=data; metric="LengthTraj"; sp_id = 24; ylab = "Traj length"
  
  df <- data %>%
    filter(sp == sp_id) %>% #remove if ALL SPECIES
    mutate(For_NoFor56 = factor(For_NoFor56,
                                levels = c("Forest", "NoForest"),
                                labels = c("Pre-existing", "New forests")))
  
  # calcular n per categoria
  n_df <- df %>%
    group_by(For_NoFor56) %>%
    summarise(n = n(), .groups = "drop")
  
  # construir labels de l'eix X amb n
  x_labels <- setNames(
    paste0(levels(df$For_NoFor56), "\n(n = ", n_df$n, ")"),
    levels(df$For_NoFor56))
  
  #Plot
  p <- ggplot(df, aes(x = For_NoFor56, y = .data[[metric]])) +
    geom_violin(fill = NA, colour = "grey30", linewidth = 0.8, trim = FALSE) +
    geom_boxplot(width = 0.30, outlier.shape = NA, linewidth = 1.2, colour = "grey50") +
    geom_jitter(aes(color = For_NoFor56), width = 0.10, size = 2.5, alpha = 0.4) +
    scale_color_manual(values = c("Pre-existing" = "aquamarine4","New forests" = "orange")) +
    stat_summary(fun = mean, geom = "point", size = 5, colour = "darkred") +
    scale_x_discrete(labels = x_labels) +
    theme_minimal() +
    theme(
      legend.position = "none",
      panel.grid.minor = element_blank(),
      panel.grid.major.x = element_blank(),
      axis.text.x = element_text(size = 0),
      axis.text.y = element_text(size = 12),
      axis.title.y = element_text(size = 12),
      plot.title = element_text(size = 16, face = "bold")
    ) +
    labs( y = ylab, x = NULL) #title = paste("Species", sp_id),
  
  # aplicar límits si existeixen
  if (!is.null(ylim)) {
    p <- p + coord_cartesian(ylim = ylim)
  }
  
  return(p)
}


#Run
plot_violin_edr(data = data,metric = "dDis_all",sp_id = 24,ylab = "Dynamic dispersion")

#Wrap
wrap_species <- function(data, sp_id) {
  
  p1 <- plot_violin_edr(data = data, metric = "LengthTraj",
                        sp_id = sp_id,ylab = "Trajectory length",ylim = c(-0.5, 2)) #Trajectory length
  p2 <- plot_violin_edr(data = data,metric = "dDis_all",
                        sp_id = sp_id,ylab = "Dynamic dispersion",ylim = c(0, 1.5)) #Dynamic dispersion
  p3 <- plot_violin_edr(data = data,metric = "RelPosAll_mean",
                        sp_id = sp_id,ylab = "Relative position",ylim = c(-0.5, 1.5)) #Relative position
  
  (p1 | p2 | p3) + plot_layout(ncol = 3, widths = c(1, 1, 1))
}

wrap_species(data, sp_id = "23")


sp_list <- sort(unique(data$sp))

wrap_list <- lapply(sp_list, function(sp) {
  wrap_species(data, sp)})

final_plot <- wrap_plots(wrap_list, ncol = 2)
final_plot





### BA/nsp dynamics ####
#### Data ####
ForData = read.csv("Outputs/ModelData/ModelData_test.csv") #creat a WP1Landscape
load("C:/Users/quimc/OneDrive - udl.cat/Dades/IFN/IFN4_Exs_Spain.Rdata")
load("C:/Users/quimc/OneDrive - udl.cat/Dades/IFN/IFN3_Exs_Spain.Rdata")
load("C:/Users/quimc/OneDrive - udl.cat/Dades/IFN/IFN2_Spain.Rdata")
rm(PCDatosMap_IFN2, PCMatorral_IFN2, PCRegenera_IFN2, PCTiposP_IFN2, PCTiposX_IFN2)


##IFN2
ProdIFN2 <- PCMayores_IFN2 %>%
  mutate(Tipo_Parc = "A1",
         Region = case_when(
           Provincia == "08" ~ "Barcelona",
           Provincia %in% c("14","23") ~ "AndaluciaN",
           Provincia %in% c("11","29") ~ "AndaluciaS",
           TRUE ~ NA_character_
         ),
         G = pi * (Dn/100)^2 / 4) %>%
  filter(Region %in% c("Barcelona","AndaluciaN","AndaluciaS")) %>% 
  group_by(Codigo, Tipo_Parc, Region, Provincia) %>%
  summarise(
    BA_total = sum(G * N, na.rm = TRUE),
    Dn_mean = weighted.mean(Dn, w = N, na.rm = TRUE),
    Dn_sd = sqrt(weighted.mean((Dn - weighted.mean(Dn, w = N, na.rm = TRUE))^2,w = N,na.rm = TRUE)),
    n_sp = n_distinct(Especie, na.rm = TRUE),
    n_trees = round(sum(N, na.rm = TRUE)),
    top_sp_trees = {
      N_sp <- tapply(N, Especie, sum, na.rm = TRUE)
      names(N_sp)[which.max(N_sp)]
    },
    top_sp_BA = {
      BA_sp <- tapply(G * N, Especie, sum, na.rm = TRUE)
      names(BA_sp)[which.max(BA_sp)]
    },
    BA_mainSp = {
      BA_sp <- tapply(G * N, Especie, sum, na.rm = TRUE)
      max(BA_sp, na.rm = TRUE)
    },
    Dn_gini = {
      x <- rep(Dn, round(N))
      if(length(x) > 1){
        x <- sort(x)
        n <- length(x)
        Gini <- (2 * sum((1:n) * x) / (n * sum(x))) - (n + 1) / n
        Gini
      } else {
        NA_real_
      }},
    .groups = "drop") %>%
  mutate(
    Parcela = paste0(Codigo, Tipo_Parc),
    IFN = 2
  )

##IFN3
ProdIFN3 = Mayores_exs_IFN3 %>%
  mutate(IdPlot = paste0(Codigo, Tipo_Parc))%>%
  filter(Prov_Name %in% c("Barcelona","Cadiz","Málaga","Córdoba","Jaén")) %>% 
  mutate(Region = case_when(
    Prov_Name == "Barcelona" ~ "Barcelona",
    Prov_Name %in% c("Cordoba", "Jaen") ~ "AndaluciaN",
    Prov_Name %in% c("Cadiz", "Malaga") ~ "AndaluciaS"))%>%
  group_by(Codigo, Tipo_Parc, Region, Provincia)%>%
  summarise(
    BA_total = sum(G * N, na.rm = TRUE),              
    Dn_mean = weighted.mean(Dn, w = N, na.rm = TRUE),          
    Dn_sd = sqrt(weighted.mean((Dn - weighted.mean(Dn, w = N, na.rm = TRUE))^2, w = N, na.rm = TRUE)),   
    n_sp = n_distinct(Especie, na.rm = TRUE),
    n_trees = round(sum(N, na.rm = TRUE)),    
    top_sp_trees = names(sort(table(Especie), decreasing = TRUE))[1],
    top_sp_BA = { # BA per espècie: top_sp
      BA_sp <- tapply(G * N, Especie, sum, na.rm = TRUE)
      names(BA_sp)[which.max(BA_sp)]},
    BA_mainSp = {
      BA_sp <- tapply(G * N, Especie, sum, na.rm = TRUE)
      max(BA_sp, na.rm = TRUE)
    },
    Dn_gini = { # Coeficient de Gini dels diàmetres: 0=uniforme; 1=contrastat
      x <- rep(Dn, N)  # expandeix pels peus
      if(length(x) > 1) {
        x <- sort(x)
        n <- length(x)
        G <- (2 * sum((1:n) * x) / (n * sum(x))) - (n + 1) / n
        G}
      else 
      {NA_real_}},
    .groups = "drop")%>%
  mutate(Parcela = paste0(Codigo, Tipo_Parc),#agregar ID
         IFN = 3) 

##IFN4
ProdIFN4 = Mayores_exs_IFN4 %>%
  mutate(IdPlot = paste0(Codigo, Tipo_Parc))%>%
  filter(Prov_Name %in% c("Barcelona","Cadiz","Málaga","Córdoba","Jaén")) %>% 
  mutate(Region = case_when(
    Prov_Name == "Barcelona" ~ "Barcelona",
    Prov_Name %in% c("Cordoba", "Jaen") ~ "AndaluciaN",
    Prov_Name %in% c("Cadiz", "Malaga") ~ "AndaluciaS"))%>%
  group_by(Codigo, Tipo_Parc, Region, Provincia)%>%
  summarise(
    BA_total = sum(G * N, na.rm = TRUE),              
    Dn_mean = weighted.mean(Dn, w = N, na.rm = TRUE),          
    Dn_sd = sqrt(weighted.mean((Dn - weighted.mean(Dn, w = N, na.rm = TRUE))^2, w = N, na.rm = TRUE)),  
    n_sp = n_distinct(Especie, na.rm = TRUE),
    n_trees = round(sum(N, na.rm = TRUE)),    
    top_sp_trees = names(sort(table(Especie), decreasing = TRUE))[1],
    top_sp_BA = { # BA per espècie: top_sp
      BA_sp <- tapply(G * N, Especie, sum, na.rm = TRUE)
      names(BA_sp)[which.max(BA_sp)]},
    BA_mainSp = {
      BA_sp <- tapply(G * N, Especie, sum, na.rm = TRUE)
      max(BA_sp, na.rm = TRUE)
    },
    Dn_gini = { # Coeficient de Gini dels diàmetres: 0=uniforme; 1=contrastat
      x <- rep(Dn, N)  # expandeix pels peus
      if(length(x) > 1) {
        x <- sort(x)
        n <- length(x)
        G <- (2 * sum((1:n) * x) / (n * sum(x))) - (n + 1) / n
        G}
      else 
      {NA_real_}},
    .groups = "drop")%>%
  mutate(Parcela = paste0(Codigo, Tipo_Parc),#agregar ID
         IFN = 4) 


#Tot junt
abund <- bind_rows(ProdIFN2, ProdIFN3, ProdIFN4) %>% 
  mutate(ID = paste0(Codigo, "_", IFN)) %>%
  filter(Tipo_Parc == "A1") %>%
  group_by(Codigo) %>%
  filter(n_distinct(IFN) > 2) %>% 
  ungroup() %>%
  left_join(ForData %>% filter(buffer==1000) %>% select(c(Parcela,For_NoFor56)),by="Parcela") %>% 
  mutate(
    top_sp_BA2 = case_when(
      str_detect(top_sp_BA, "46$") ~ "046",
      TRUE ~ top_sp_BA),
    top_sp_BA2 = if_else(top_sp_BA2=="243","044", top_sp_BA2),
    top_sp_BA2 = str_pad(top_sp_BA2, width = 3, side = "left", pad = "0"))

abund$For_NoFor56 = ifelse(is.na(abund$For_NoFor56) & abund$top_sp_BA2=="026", "NoForest", abund$For_NoFor56)

#### Plot ####
#Function
plot_metric_df <- function(abund, response, sp){
  #@ abund=abund; sp="024"
  abund2 = abund %>% filter(top_sp_BA2==sp)
  
  if(response == "BA"){
    df_summary <- abund2 %>%
      group_by(IFN, For_NoFor56) %>% 
      summarise(value = mean(BA_total),
                sd = sd(BA_total, na.rm = TRUE),
                .groups = "drop")
    
  } else if(response == "BA_sp"){
    df_summary <- abund2 %>%
      group_by(IFN, For_NoFor56) %>% 
      summarise(value = mean(BA_mainSp),
                sd = sd(BA_mainSp, na.rm = TRUE),
                .groups = "drop")
    
  } else if(response == "n_trees"){
    df_summary <- abund2 %>%
      group_by(IFN, For_NoFor56) %>% 
      summarise(value = mean(n_trees),
                sd = sd(n_trees, na.rm = TRUE),
                .groups = "drop")
    
  } else if(response == "n_sp"){
    df_summary <- abund2 %>%
      group_by(IFN, For_NoFor56) %>% 
      summarise(value = mean(n_sp),
                sd = sd(n_sp, na.rm = TRUE),
                .groups = "drop")
    
  } else if(response == "Dn"){
    df_summary <- abund2 %>%
      group_by(IFN, For_NoFor56) %>% 
      summarise(value = mean(Dn_mean),
                sd = sd(Dn_mean, na.rm = TRUE),
                .groups = "drop")
    
  }else if(response == "DnGini"){
    df_summary <- abund2 %>%
      group_by(IFN, For_NoFor56) %>% 
      summarise(value = mean(Dn_gini),
                sd = sd(Dn_gini, na.rm = TRUE),
                .groups = "drop")
  }
  
  df_summary$Species <- sp
  df_summary <- df_summary[!is.na(df_summary$For_NoFor56), ]
  return(df_summary)
}

#Run
species_vec <- c("021", "023", "024", "025", "026","044", "045", "046", "047")
df_all_species <- map_dfr(species_vec,~ plot_metric_df(abund, response = "BA", sp = .x))

#ggplot
pos <- position_dodge(width = 0.3)
ggplot(df_all_species,
       aes(x = as.factor(IFN), y = value,
           group = For_NoFor56, color = For_NoFor56)) +
  geom_point(size = 2, position = pos) +
  geom_line(linewidth = 0.8, position = pos) +
  geom_errorbar(aes(ymin = value - sd, ymax = value + sd),
                width = 0.1, position = pos) +
  facet_wrap(~Species) +
  scale_color_manual(values = c("Forest" = "aquamarine4",
                                "NoForest" = "orange")) +
  theme_classic()

##Final plot
species_vec <- c("021", "023", "024", "025", "026","044", "045", "046", "047")

df_BA <- map_dfr(species_vec,~ plot_metric_df(abund, response = "BA", sp = .x)) %>%mutate(metric = "BA")
df_N <- map_dfr(species_vec,~ plot_metric_df(abund, response = "n_trees", sp = .x)) %>%mutate(metric = "n_trees")
df_Nsp <- map_dfr(species_vec,~ plot_metric_df(abund, response = "n_sp", sp = .x)) %>%mutate(metric = "n_sp")
df_all <- bind_rows(df_BA, df_Nsp)

#Scale
max_BA <- max(df_all$value[df_all$metric == "BA"], na.rm = TRUE)
max_Nsp  <- max(df_all$value[df_all$metric == "n_sp"], na.rm = TRUE)
scale_factor <- max_BA / max_Nsp
df_all <- df_all %>%
  mutate(value_scaled = ifelse(metric == "n_sp",
                               value * scale_factor,
                               value))
#plot
ggplot(df_all,
       aes(x = as.factor(IFN),y = value_scaled,
           group = interaction(For_NoFor56, metric),
           color = For_NoFor56,linetype = metric)) +
  geom_point(size = 2) +
  geom_line(linewidth = 0.8) +
  facet_wrap(~Species) +
  scale_color_manual(values = c("Forest" = "aquamarine4","NoForest" = "orange")) +
  scale_linetype_manual(values = c("BA" = "solid","n_sp" = "dashed")) +
  scale_y_continuous(
    name = "Mean BA",
    sec.axis = sec_axis(~ . / scale_factor,
                        name = "Tree density")) +
  theme_classic() +
  labs(x = "Edition",color = "Land-use history",linetype = "Metric")




#### Nsp ####
NspIFN2 = PCMayores_IFN2 %>%
  mutate(Tipo_Parc = "A1",
         Region = case_when(
           Provincia == "08" ~ "Barcelona",
           Provincia %in% c("14","23") ~ "AndaluciaN",
           Provincia %in% c("11","29") ~ "AndaluciaS",
           TRUE ~ NA_character_)) %>% 
  filter(Region %in% c("Barcelona","Cadiz","Málaga","Córdoba","Jaén")) %>% 
  filter(Tipo_Parc == "A1") %>%
  mutate(Region = case_when(
    Region == "Barcelona" ~ "Barcelona",
    Region %in% c("Cordoba", "Jaen") ~ "AndaluciaN",
    Region %in% c("Cadiz", "Malaga") ~ "AndaluciaS")) %>% 
  mutate(Parcela = paste0(Codigo, Tipo_Parc),#agregar ID
         Especie = str_pad(as.character(Especie), width = 3, pad = "0"),
         IFN = 2) %>% 
  select(Parcela, Codigo, nArbol, Especie)


NspIFN3 = Mayores_exs_IFN3 %>%
  filter(Prov_Name %in% c("Barcelona","Cadiz","Málaga","Córdoba","Jaén")) %>% 
  filter(Tipo_Parc == "A1") %>%
  mutate(Region = case_when(
    Prov_Name == "Barcelona" ~ "Barcelona",
    Prov_Name %in% c("Cordoba", "Jaen") ~ "AndaluciaN",
    Prov_Name %in% c("Cadiz", "Malaga") ~ "AndaluciaS")) %>% 
  mutate(Parcela = paste0(Codigo, Tipo_Parc),#agregar ID
         IFN = 3) %>% 
  select(Parcela, Codigo, nArbol, Especie,IFN)

NspIFN4 = Mayores_exs_IFN4 %>%
  filter(Prov_Name %in% c("Barcelona","Cadiz","Málaga","Córdoba","Jaén")) %>% 
  filter(Tipo_Parc == "A1") %>%
  mutate(Region = case_when(
    Prov_Name == "Barcelona" ~ "Barcelona",
    Prov_Name %in% c("Cordoba", "Jaen") ~ "AndaluciaN",
    Prov_Name %in% c("Cadiz", "Malaga") ~ "AndaluciaS")) %>% 
  mutate(Parcela = paste0(Codigo, Tipo_Parc),#agregar ID
         IFN = 4) %>% 
  select(Parcela, Codigo, nArbol, Especie,IFN)

#Tot junt
Nsp_all <- bind_rows(NspIFN2, NspIFN3, NspIFN4) %>% 
  group_by(Codigo) %>%
  filter(n_distinct(IFN) > 2) %>% 
  ungroup() %>%
  left_join(abund %>% select(c(Parcela, IFN, For_NoFor56, top_sp_BA2)) %>% unique(),by=c("Parcela", "IFN")) %>% 
  filter(top_sp_BA2 %in% c("021", "023", "024", "025", "026", "044", "045", "046", "047"))

df_richness <- Nsp_all %>%
  group_by(IFN, For_NoFor56, top_sp_BA2) %>%
  summarise(
    n_sp = n_distinct(Especie, na.rm = TRUE),
    .groups = "drop")

#Plot
ggplot(df_richness,
       aes(x = as.factor(IFN), y = n_sp,
           group = For_NoFor56, color = For_NoFor56)) +
  geom_point(size = 2) +
  geom_line(linewidth = 0.8) +
  facet_wrap(~top_sp_BA2) +
  scale_color_manual(values = c("Forest" = "aquamarine4",
                                "NoForest" = "orange")) +
  theme_classic() +
  labs(x = "Edition", y = "Species richness",
       color = "Land-use history")
