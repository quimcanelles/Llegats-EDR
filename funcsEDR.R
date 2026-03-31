#### EDR ####

#Relative Position to Retra-EDR
#@ Per cada estat de cada plot miro a quin és el punt més proper que tinc de ReTra
#@ Llavors miro que si aquest punt està a la part capdavantera=final (1) o trasera=inici (0) de ReTra
#@ Per cada plot miro el punt màxim, mínim i mig. És a dir, l'estat més capdavanter, el més trasero i el mig dels 3 estats per plot
compute_relative_positions <- function(ReTraSel, traj) {
  #Extreure índexs de segments
  segment_indices <- unlist(lapply(ReTraSel$Segments , function(s) {
    traj_id <- gsub("\\[.*", "", s)
    rng     <- gsub(".*\\[|\\]", "", s)
    st      <- as.numeric(strsplit(rng, "-")[[1]])
    paste0(traj_id, "_", st[1]:st[2])}))
  #Codi de tots els estats del dataset original
  all_states <- paste0(traj$metadata$sites, "_", traj$metadata$surveys)
  #Índexs dins d'all_states
  RT_idx <- match(segment_indices, all_states)
  #Distàncies de tota la matriu d’estats als punts de ReTra
  dmat <- as.matrix(traj$d)
  # Posicions relatives
  relative_pos <- apply(dmat[, RT_idx, drop = FALSE], 1, 
                        function(v) {nearest <- which.min(v)
                        (nearest - 1) / (length(RT_idx) - 1)})
  # Output agrupat per trajectòria
  df_rel <- data.frame(Codigo = traj$metadata$sites,
                       State  = traj$metadata$surveys,RelPos = relative_pos) %>%
    dplyr::group_by(Codigo) %>%
    dplyr::summarise(RelPos_mean = mean(RelPos),
                     RelPos_min  = min(RelPos),
                     RelPos_max  = max(RelPos))
  return(df_rel)
}



##Run EDR
edr_fn <- function(sp = NULL,ifnCAP = NULL,RetraT = NULL,ForRetraT = NULL,EDRparams_df) {
  #@sp="24"
  #@ sp=NULL; ifnCAP = ifn.CAP.PPinaster; RetraT = "T3"; ForRetraT = "T2"
  
  ## Params o EDRparams
  if (!is.null(sp)) {
    pars <- EDRparams_df[EDRparams_df$sp == sp, ]
    if (nrow(pars) != 1) stop("sp no única o no trobada a EDRparams_df")
    
    if (is.null(ifnCAP))    ifnCAP    <- pars$ifnCAP
    if (is.null(RetraT))    RetraT    <- pars$RetraT
    if (is.null(ForRetraT)) ForRetraT <- pars$ForRetraT
  }
  
  
  ## 1. Distancia d'estat i trajectories
  if (is.character(ifnCAP)) {
    ifnCAPspp <- get(ifnCAP, envir = .GlobalEnv)
  } else {ifnCAPspp <- ifnCAP}
  
  dStates <- vegdiststruct(ifnCAPspp, type = "cumulative", method = "bray")
  parcelas <- stringr::str_sub(labels(dStates), 1, 6)
  estados  <- stringr::str_sub(labels(dStates), 8)
  
  traj <- defineTrajectories(d = dStates,sites = parcelas,surveys = as.integer(estados))
  dSegm <- segmentDistances(traj, distance.type = "directed-segment")
  dTraj <- trajectoryDistances(traj, distance.type = "DSPD")
  cat(" - End of dStates")
  
  ## 2. RETRA-EDR 
  traj_names <- traj$metadata$sites
  states_all <- traj$metadata$surveys
  d_traj <- traj$d
  
  forest_plots <- df_parcelas$Codigo[df_parcelas$For_NoFor56 == "Forest" & df_parcelas$Codigo %in% unique(parcelas)]
  idx <- traj_names %in% forest_plots
  d_sub <- as.dist(as.matrix(d_traj)[idx, idx])
  
  ReTra <- retra_edr(d = dStates,trajectories = traj$metadata$sites,states = as.integer(traj$metadata$surveys),minSegs = 6)
  ReTraFor <- retra_edr(d = d_sub,trajectories = traj_names[idx],states = states_all[idx],minSegs = 6)
  
  # Selecció T
  ReTraSel <- ReTra[[RetraT]]
  ReTraForSel <- ReTraFor[[ForRetraT]]
  
  # Relative position
  df_rel_all <- compute_relative_positions(ReTraSel, traj)
  colnames(df_rel_all) <- c("Codigo", "RelPosAll_mean","RelPosAll_min", "RelPosAll_max")
  
  df_rel_for <- compute_relative_positions(ReTraForSel, traj)
  colnames(df_rel_for) <- c("Codigo", "RelPosFor_mean","RelPosFor_min", "RelPosFor_max")
  
  df_rel <- df_rel_all %>%
    left_join(df_rel_for, by = "Codigo")
  cat(" - End of ReTra")
  
  ## 3. dDis
  parcelas_unique <- unique(parcelas)
  forest_plots <- df_parcelas$Codigo[df_parcelas$For_NoFor56=="Forest" & df_parcelas$Codigo %in% parcelas_unique]
  Noforest_plots <- df_parcelas$Codigo[df_parcelas$For_NoFor56=="NoForest" & df_parcelas$Codigo %in% parcelas_unique]
  traj_names <- unique(parcelas) 
  dmat <- as.matrix(dTraj)
  
  df_dis <- data.frame(Codigo = parcelas_unique,dDis_all = NA_real_, dDis_forest = NA_real_,dDis_Noforest = NA_real_)
  
  #Loop
  for (p in parcelas_unique) { #p="083545"
    # 1. dDis respecte TOTES forest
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
  cat(" - End of dDis")
  
  ## 4. Trajectory lengths
  df_length <- trajectoryLengths(traj)
  df_length$Codigo <- rownames(df_length)
  colnames(df_length) <- c("LengthS1", "LengthS2", "LengthTraj", "Codigo")
  
  ## 5. Join final 
  df_spp <- df_parcelas %>%
    left_join(df_mainsp, by = "Codigo") %>%
    right_join(df_dis, by = "Codigo") %>%
    left_join(df_length, by = "Codigo") %>%
    left_join(df_rel, by = "Codigo")
  
  ## 6. Output 
  if (!is.null(sp)) { 
    cat(paste("\n End of EDR sp:",sp,"\n"))
  }else{cat("\n End of EDR \n")}
  
  list(
    dStates = dStates,
    dSegm = dSegm,
    dTraj = dTraj,
    ReTra = ReTra,
    ReTraFor = ReTraFor,
    df_all = df_spp
  )
}


#### Exploring data ####
## create_density_qqplot 
create_density_qqplot <- function(data, variable) {
  if (!is.numeric(data[[variable]])) {
    print("La variable no és numèrica.")
    return(NULL)
  }
  # Crear gràfic de densitat
  density_plot <- ggplot(data, aes_string(x = variable)) +
    geom_density(fill = "skyblue", color = "black") +
    labs(x = variable, y = "Densitat") +
    ggtitle("Gràfic de densitat")
  # Crear Q-Q plot
  qq_plot <- ggplot(data, aes(sample = .data[[variable]])) +
    geom_qq() +
    labs(x = "Quantils teòrics", y = "Quantils observats") +
    ggtitle("Q-Q plot")
  # Mostrar els dos gràfics de costat
  grid.arrange(density_plot, qq_plot, ncol = 2)
}



#### Plots ####
## Boxplot
PlotBoxplot_fn <- function(dades, x_var, y_var, sub_sp=NULL) {
  
  if (!is.null(sub_sp)) {
    dades <- dades %>% dplyr::filter(sp == sub_sp)} #top_sp_BA
  
  p <- ggplot(dades, aes(x = factor(.data[[x_var]]), y = .data[[y_var]], fill = factor(.data[[x_var]]))) +
    geom_boxplot() +
    labs(x = x_var, y = y_var, title = paste("Boxplot of", y_var, "by", x_var)) +
    theme_minimal()
  
  return(p)
}


## Scatterplot
PlotScatter_fn <- function(dades, x_var, y_var) {
  p <- ggplot(dades, aes(x = .data[[x_var]], y = .data[[y_var]])) +
    geom_point(alpha = 0.6) +
    geom_smooth(method = "lm", se = TRUE, color = "darkred") +
    labs(x = x_var,y = y_var,title = paste("lm between", y_var, "and", x_var)) +
    theme_minimal()
  
  return(p)
}




#### Models ####
## Model EDR
ModTestEDR_fn = function(data, var, sub_sp = NULL) {
  #@ data=datast; var="dDis_all"; sub_sp="24"
  
  #Data
  if (!is.null(sub_sp)) {data = data %>% filter(sp == sub_sp)}
  
  df_var = data %>%
    filter(!Codigo %in% #treure outliers
        (data %>%identify_outliers(!!sym(var)) %>%filter(is.outlier) %>%pull(Codigo))) %>%
    drop_na(!!sym(var), For_NoFor56, tmean_wc, prep_wc_log, SoilQuality, Conti) %>%
     mutate(Region = as.factor(Region)) 

  #LM
  form_lm = as.formula(paste(var, "~ For_NoFor56 + tmean_wc + prep_wc_log + SoilQuality "))
  mod_lm  = lm(form_lm, data = df_var)
  
  #GAMM 
  n_xy <- nrow(unique(df_var[, c("CoordX", "CoordY")])) #punts espacials única
  k_xy <- min(50, max(10, floor(n_xy / 2)))# k adaptatiu
  
  form_gam_full <- as.formula(paste(var,
    "~ For_NoFor56 + tmean_wc + prep_wc_log + SoilQuality + ", #sp +
    sprintf("s(CoordX, CoordY, bs='tp', k=%d) + s(Region, bs='re')", k_xy)))
  
  form_gam_noreg <- as.formula(paste(var,
    "~ For_NoFor56 + tmean_wc + prep_wc_log + SoilQuality + ", #sp +
    sprintf("s(CoordX, CoordY, bs='tp', k=%d)", k_xy)))
  
  mod_gam <- tryCatch(gam(form_gam_full, data = df_var, method = "REML"), #prova amb reg
    error = function(e) {gam(form_gam_noreg, data = df_var, method = "REML")}) #si no hi ha prou regions, sense reg
  
  
  #Moran
  # res <- residuals(mod_lm)
  resLm <- residuals(mod_lm)
  resGamm <- residuals(mod_gam)
  
  coords <- cbind(df_var$CoordX, df_var$CoordY)
  knn <- knearneigh(coords, k = 5) # Per cada punt, els 5 més propers en l'espai
  nb <- knn2nb(knn)
  lw <- nb2listw(nb, style = "W")
  
  #Output
  entry = list(df_var=df_var, lm = mod_lm, lmSum = summary(mod_lm),MoranLm = try(moran.test(resLm, lw), silent = TRUE),
               gamm = mod_gam, gammSum = summary(mod_gam), MoranGamm = try(moran.test(resGamm, lw), silent = TRUE))
  return(entry)
}



##
extract_gamm_terms <- function(mod, sp, var_resp) {
  sm <- mod$gammSum
  
  # paramètrics (For_NoFor56, Conti, etc.)
  if (!is.null(sm$p.table)) {
    param <- as.data.frame(sm$p.table)
    param$var_expl <- rownames(param)
    param$type <- "param"
  } else {
    param <- NULL
  }
  
  out=param
  out$sp <- sp
  out$var_resp <- var_resp
  
  # estandarditzar noms
  names(out)[names(out) == "Estimate"] <- "estimate"
  names(out)[grepl("Pr", names(out))] <- "p_val"
  
  out[, c("sp", "var_resp", "var_expl", "estimate", "p_val", "type")]
}


