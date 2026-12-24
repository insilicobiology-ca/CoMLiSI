library(reticulate)

Sys.setenv(RETICULATE_PYTHON = "<PATH_TO_ENVIRONMENT>/comlisi_env/python.exe")
use_condaenv("<PATH_TO_ENVIRONMENT>/comlisi_env/python.exe")

source_python("src/CoMLiSI.py")


# NGL VieweR functions ####
saveNGLViewSnapshot <- function(newName) {
  NGLVieweR_proxy("lipid_structure") %>%
    
    snapShot(paste(newName, "_Snapshot"),
             param = list(
               antialias = TRUE,
               trim = FALSE,
               transparent = TRUE,
               scale = 5
             )
    )
}


#event for if the CIS BONDS checkbox is checked. If checked, colour the cis bonds (from cisList)
cisCheck2 <- function(dv, isChecked) {
  req(dv)
  
  if(isTRUE(isChecked)) {
    NGLVieweR_proxy("lipid_structure") %>%
      removeSelection("sel_cis") %>%
      addSelection(type = "ball+stick",
                   param = list(
                     name = "sel_cis",
                     sele = dv$lipid_cisList,
                     color = "#CCBB44",
                     aspectRatio = 3.5)
      )
    
  } else {
    NGLVieweR_proxy("lipid_structure") %>%
      removeSelection("sel_cis")
  }
}


#event for if the TRANS BONDS checkbox is checked. Colour trans bonds if checked
transCheck2 <- function(dv, isChecked) {
  req(dv)
  
  if(isTRUE(isChecked)) {
    NGLVieweR_proxy("lipid_structure") %>%
      addSelection(type = "ball+stick",
                   param = list(
                     name = "sel_trans",
                     sele = dv$lipid_transList,
                     color = "#228833",
                     aspectRatio = 3.5)
      )
  } else {
    NGLVieweR_proxy("lipid_structure") %>%
      removeSelection("sel_trans")
  }
}


#event for the resonance checkbox. Colour resonance bonds
resCheck2 <- function(dv, isChecked) {
  req(dv)
  
  if(isTRUE(isChecked)) {
    NGLVieweR_proxy("lipid_structure") %>%
      addSelection(type = "ball+stick",
                   param = list(
                     name = "sel_resonance",
                     sele = dv$lipid_resList,
                     color = "purple",
                     aspectRatio = 3.5)
      )
  } else {
    NGLVieweR_proxy("lipid_structure") %>%
      removeSelection("sel_resonance")
  }
}


# event for the error checkbox. Called when the box is checked or unchecked. Colour errors.
errCheck2 <- function(dv, isChecked) {
  req(dv)

  if(isTRUE(isChecked)) {
    NGLVieweR_proxy("lipid_structure") %>%
      addSelection(type = "ball+stick",
                   param = list(
                     name = "sel_errors",
                     sele = dv$lipid_errorList, #"@53,56",
                     color = "#EE6677",
                     aspectRatio = 3.5)
      )
  } else {
    NGLVieweR_proxy("lipid_structure") %>%
      removeSelection("sel_errors")
  }
}


# Histogram functions ####
#### load the reference histogram
load_ref_hist_v3 <- function() {
  file_path <- "src/histogram_reference_memb.csv"
  
  # If file doesn't exist, stop and exit.
  if (!file.exists(file_path)) {
    stop("histogram bond file doesn't exist please check filepath")
  } else { 
    data.ref_hist.file <- read.csv(file_path, header=TRUE, sep=",")
    
    #trim the file to just newType, Dist, and bondAtoms columns
    data.ref_hist.trim <- data.ref_hist.file[c("newType", "Dist", "bondAtoms2")] 
    
    #rename elements to standardize to be Single, Double, Resonance, or Error
    data.ref_hist.trim$newType[data.ref_hist.trim$newType == 'new single'] <- 'single'
    data.ref_hist.trim$newType[data.ref_hist.trim$newType == 'newSingle'] <- 'single'
    data.ref_hist.trim$newType[data.ref_hist.trim$newType == 'new double'] <- 'double'
    data.ref_hist.trim$newType[data.ref_hist.trim$newType == 'newResonance'] <- 'resonance'
    data.ref_hist.trim$newType[data.ref_hist.trim$newType == 'resonance'] <- 'resonance'
    data.ref_hist.trim$newType[data.ref_hist.trim$newType == 'error'] <- 'error'
    
    #add column, source, and fill it with Ref
    data.ref_hist.trim$source="Ref"
  }
  
  return(data.ref_hist.trim)
}


PDBIn_hist_data <- function(lipDict) {
  PDBInMemb.hist.data <- lipDict$pdbBondListsShiny()
  PDBInMemb.hist.df <- read.csv(text=PDBInMemb.hist.data, sep=",", header=T)
  
  #add column, source with "PDB In"
  PDBInMemb.hist.df$source="Membrane In"
  
  return(PDBInMemb.hist.df)
}


lipid_hist_data <- function(lipDict, selected_lipid) {
  req(lipDict)
  
  lip.hist.data <- lipDict$seqDict[[selected_lipid]]$lipBondListsStringShiny()
  lip.hist.df <- read.csv(text=lip.hist.data, sep=",", header=T)
  
  #add column, source with the lipid title
  lip.hist.df$source = selected_lipid
  
  return(lip.hist.df)
}


#combine_histogram_data2(database_hist, membrane_hist, lipid_hist, dv)
combine_histogram_data2 <- function(database_check, pdbin_check, lipid_check, dv) {
  df.mixed_data <- data.frame() #start with blank dataframe
  #if ref hist is selected
  if(isTRUE(database_check)) {
    df.mixed_data <- rbind(df.mixed_data, load_ref_hist_v3())
  }
  # if the input membrane bonds histogram is selected
  if(isTRUE(pdbin_check)) {
    df.mixed_data <- rbind(df.mixed_data, PDBIn_hist_data(dv$dv_lipDict))
  }
  # if lipid bonds histogram is selected
  if(isTRUE(lipid_check)) {
    df.mixed_data <- rbind(df.mixed_data, lipid_hist_data(dv$dv_lipDict, dv$dv_lipidSelected))
  }
  
  colnames(df.mixed_data)[which(names(df.mixed_data) == "newType")] <- "Bond_Type"
  
  return(df.mixed_data)
}


#perhaps this can be split into further functions
plot_histograms2 <- function(dv, database_hist, membrane_hist, lipid_hist) {
  group.colors <- c(single = "skyblue",
                    double = "green",
                    resonance = "purple",
                    error = "#EE6677")
  
  order.membranes <- c("Ref", "Membrane In", dv$dv_lipidSelected) # Keep the order stable
  
  hist_data <- combine_histogram_data2(database_hist, membrane_hist, lipid_hist, dv)
  
  if(nrow(hist_data) == 0) {
    plt.blk <- ggplot() +
      theme_void() +
      geom_text(aes(0,0, label = "Please select a checkbox below"))
    
    plt.blk
  } else {
    #make a plot with all of the data for the legend.
    plt.legend <- ggplot(hist_data, aes(x=Dist, color=Bond_Type, fill=Bond_Type)) +
      geom_histogram(alpha = 0.5, bins=40) +
      scale_fill_manual(values = group.colors) +
      scale_color_manual(values=group.colors) + 
      theme(legend.direction = "horizontal")
    
    plt.CC <- ggplot(subset(hist_data, bondAtoms2 %in% "CC"), aes(x=Dist, color=Bond_Type, fill=Bond_Type)) +
      geom_histogram(position="identity", bins=40, alpha=0.5) +
      labs(title="C-C bonds") +
      scale_fill_manual(values=group.colors) + 
      scale_color_manual(values=group.colors) +
      facet_grid(factor(source, levels=order.membranes) ~ ., scales="free", drop = FALSE) +
      theme(legend.position = "none")
    
    plt.CO <- ggplot(subset(hist_data, bondAtoms2 %in% "CO"), aes(x=Dist, color=Bond_Type, fill=Bond_Type)) +
      geom_histogram(position="identity", bins=40, alpha=0.5)+
      labs(title="C-O bonds") +
      scale_fill_manual(values=group.colors) +
      scale_color_manual(values=group.colors) +
      facet_grid(factor(source, levels=order.membranes) ~ ., scales="free", drop = FALSE) +
      theme(legend.position = "none",
            axis.title.y = element_blank())
    
    plt.CN <- ggplot(subset(hist_data, bondAtoms2 %in% "CN"), aes(x=Dist, color=Bond_Type, fill=Bond_Type)) +
      geom_histogram(position="identity", bins=40, alpha=0.5)+
      labs(title="C-N bonds") +
      scale_fill_manual(values=group.colors) +
      scale_color_manual(values=group.colors) +
      facet_grid(factor(source, levels=order.membranes) ~ ., scales="free", drop = FALSE) + #facet_grid(factor(source, levels=c('Ref','Small', 'DLIP306')) ~ ., scales="free") +
      theme(legend.position = "none",
            axis.title.y = element_blank())
    
    plt.OP <- ggplot(subset(hist_data, bondAtoms2 %in% "OP"), aes(x=Dist, color=Bond_Type, fill=Bond_Type)) +
      geom_histogram(position="identity", bins=40, alpha=0.5)+
      labs(title="O-P bonds") +
      scale_fill_manual(values=group.colors) +
      scale_color_manual(values=group.colors) +
      facet_grid(factor(source, levels=order.membranes) ~ ., scales="free", drop = FALSE) +
      theme(legend.position = "none",
            axis.title.y = element_blank())
    
    legend <- get_legend(plt.legend)
    
    p <- grid.arrange(plt.CC, plt.CN, plt.CO, plt.OP, legend, ncol = 4, nrow = 2,
                      layout_matrix = rbind(c(1,2,3,4), c(5)),
                      heights = c(10, 1))
    p
  }
}


# Extract the legend 
get_legend <- function(myplot) {
  tmp <- ggplot_gtable(ggplot_build(myplot))
  leg <- which(sapply(tmp$grobs, function(x) x$name) == "guide-box")
  legend <- tmp$grobs[[leg]]
  
  return(legend)
}


# Adj Matrix functions ####

bondLengthsData <- reactive ({
  req(dataValues)
  req(dataValues$runClick)
  
  lip.bondLengths.df <- getBondLengthsData(dataValues)
  
  return(lip.bondLengths.df)
})

getBondLengthsData <- function(dv) {
  req(dv)
  
  lipid_selected <- dv$dv_lipDict$seqDict[[dv$dv_lipidSelected]]
  
  lip.BL.data <- lipid_selected$bondLengthsForDownload()
  lip.BL.df <- read.csv(text=lip.BL.data, sep=",", header=T)
  
  return(lip.BL.df)
}

getBOMatrixData2 <- function(dv, BORadio) {
  req(dv)
  
  lipid_selected <- dv$dv_lipDict$seqDict[[dv$dv_lipidSelected]]
  
  lip.adjBO.data <- lipid_selected$bondOrderAdjMatrixShiny(lipid_selected$elementSaveAdjMatrixShiny(BORadio))
  lip.adjBO.df <- read.csv(text=lip.adjBO.data, sep=",", header=T)
  
  return(lip.adjBO.df)
}

getBinMatrixData2 <- function(dv, BinRadio) {
  req(dv)
  
  lipid_selected <- dv$dv_lipDict$seqDict[[dv$dv_lipidSelected]]
  
  #binary matrix takes in the adj matrix
  lip.adjBin.data <- lipid_selected$binAdjMatrixShiny(lipid_selected$elementSaveAdjMatrixShiny(BinRadio))
  lip.adjBin.df <- read.csv(text=lip.adjBin.data, sep=",", header=T)
  
  return(lip.adjBin.df)
}

getCTAdjMatrixData2 <- function(dv, CTRadio) {
  req(dv)
  
  lipid_selected <- dv$dv_lipDict$seqDict[[dv$dv_lipidSelected]]
  
  #cis trans matrix, takes adj matrix
  lip.ctMat.data <- lipid_selected$cisTransMatrixShiny(lipid_selected$elementSaveAdjMatrixShiny(CTRadio))
  
  if (is.null(lip.ctMat.data)) {
    return(NULL)
  }
  
  lip.ctMat.df <- read.csv(text=lip.ctMat.data, sep=",", header=T)
  
  return(lip.ctMat.df)
}

getDistMatrixData2 <- function(dv, DistRadio) {
  req(dv)
  
  lipid_selected <- dv$dv_lipDict$seqDict[[dv$dv_lipidSelected]]
  
  lip.distMat.data <- lipid_selected$distMatrixShiny(lipid_selected$elementSaveBondMatrixShiny(DistRadio))
  lip.distMat.df <- read.csv(text=lip.distMat.data, sep=",", header=T)
  
  return(lip.distMat.df)
}

makeMatrixDataTable <- function(dat) {
  if (is.null(dat)) {
    return(NULL)
  }
  
  DT::datatable(dat,
                extensions = 'FixedColumns', 
                options = list(ordering = F, scrollX = T, scrollY = "550px",
                               fixedColumns = list(leftColumns = 2),
                               dom="ft", pageLength = -1,
                               language = list(zeroRecords = "Element not found in lipid")),
                class = "cell-border stripe")
}

makeCTTitleOut <- function(dat) {
  if (is.null(dat)) {
    return("No cis or trans carbon-carbon double bonds detected")
    
  } else {
    return(NULL)
  }
}


# Other functions ####
make_lipList <- function(lipDict) {
  req(lipDict)
  names <- lipDict$getLipidNames()
  return(names)
}

make_lipList2 <- function(dv) {
  req(dv$dv_lipDict)
  names <- dv$dv_lipDict$getLipidNames()
  return(names)
}


# Called to update/change the reactive value dv's values for the Lipid specific components.
populateDictionary2 <- function(dv) {
  req(dv$dv_lipDict)
  
  if(!dv$dv_lipidSelected %in% names(dv$dv_lipDict$seqDict)) {
    dv$dv_lipidSelected <- dv$dv_lipDict$seqDict[[1]]$lipidID
  }
  
  lipid_selected <- dv$dv_lipDict$seqDict[[dv$dv_lipidSelected]]
  
  #Note: Using the dv reactive value
  dv$lipid_PDB       <- lipid_selected$makePDB()
  dv$lipid_cisList   <- lipid_selected$getCisBondsSeleForNGLShiny()
  dv$lipid_transList <- lipid_selected$getTransBondsSeleForNGLShiny()
  dv$lipid_errorList <- lipid_selected$getErrorsSeleForNGLShiny()
  dv$lipid_resList   <- lipid_selected$getResonanceBondsSeleForNGLShiny()
  dv$lipid_summary   <- lipid_selected$lipidSummaryShiny()
}
