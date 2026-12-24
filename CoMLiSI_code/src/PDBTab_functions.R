# PDB NGL functions ####

make_NGL_list <- function(bondList) {
  if (length(bondList) <= 0) {
    return('" "')
  } else if (length(bondList) == 1) {
    textList <- paste0('" ', bondList, '"')
  } else {
    textList <- '" '
    for (i in 1:(length(bondList)-1)) {
      textList <- paste0(textList, bondList[i], ', ')
    }
    textList <- paste0(textList, bondList[length(bondList)])
    textList <- paste0(textList, '"')
  }
  return(textList)
}

savePDBNGLViewSnapshot <- function(newName) {
  NGLVieweR_proxy("PDB_structure") %>%
    snapShot(paste("Snapshot_", newName),
             param = list(
               antialias = TRUE,
               trim = FALSE,
               transparent = TRUE,
               scale = 5
             )
    )
}

pdb_View_std <- function(PDBData) {
  req(PDBData)
  NGLVieweR(PDBData, format="pdb", height="6px") %>%
    stageParameters(backgroundColor = "#1e282c") %>%
    addRepresentation("ball+stick")
}

PDB_NGL_cis <- function(lipDict) {
  req(lipDict)
  
  cisBondList <- make_NGL_list(lipDict$getTotalNGLCis())
  
  NGLVieweR_proxy("PDB_structure") %>%
    addSelection(type = "ball+stick",
                 param = list(
                   name = "sel_PDBcis",
                   sele = cisBondList,
                   color = "#CCBB44",
                   aspectRatio = 3.5)
    ) %>%
    removeSelection("sel_PDBtrans") %>%
    removeSelection("sel_PDBres") %>%
    removeSelection("sel_PDBerr")
}

PDB_NGL_trans <- function(lipDict) {
  req(lipDict)
  
  transBondList <- make_NGL_list(lipDict$getTotalNGLTrans())
  
  NGLVieweR_proxy("PDB_structure") %>%
    addSelection(type = "ball+stick",
                 param = list(
                   name = "sel_PDBtrans",
                   sele = transBondList,
                   color = "#228833",
                   aspectRatio = 3.5)
    ) %>%
    removeSelection("sel_PDBcis") %>%
    removeSelection("sel_PDBres") %>%
    removeSelection("sel_PDBerr")
}

PDB_NGL_res <- function(lipDict) {
  req(lipDict)
  
  resBondList <- make_NGL_list(lipDict$getTotalNGLResonance()) #need to make this function
  NGLVieweR_proxy("PDB_structure") %>%
    addSelection(type = "ball+stick",
                 param = list(
                   name = "sel_PDBres",
                   sele = resBondList,
                   color = "purple",
                   aspectRatio = 3.5)
    ) %>%
    removeSelection("sel_PDBcis") %>%
    removeSelection("sel_PDBtrans") %>%
    removeSelection("sel_PDBerr")
}

PDB_NGL_err <- function(lipDict) {
  req(lipDict)
  
  errorList <- make_NGL_list(lipDict$getTotalNGLError())
  
  NGLVieweR_proxy("PDB_structure") %>%
    addSelection(type = "ball+stick",
                 param = list(
                   name = "sel_PDBerr",
                   sele = errorList,
                   color = "#EE6677",
                   aspectRatio = 3.5)
    ) %>%
    removeSelection("sel_PDBcis") %>%
    removeSelection("sel_PDBtrans") %>%
    removeSelection("sel_PDBres")
}

PDB_NGL_blk <- function(lipDict) {
  req(lipDict)
  
  NGLVieweR_proxy("PDB_structure") %>%
    removeSelection("") %>%
    removeSelection("sel_PDBcis") %>%
    removeSelection("sel_PDBtrans") %>%
    removeSelection("sel_PDBres") %>%
    removeSelection("sel_PDBerr")
}


# Other functions ####

uploadOutput <- function() {
  return("Uploaded. Please press the Analyze PDB button")
}


generateLipDict3 <- function(dv) {
  req(dv$dv_file_in)
  
  py <- reticulate::import_from_path("CoMLiSI", "src")
  lipDict <- py$PDB(dv$dv_file_in$datapath, dv$dv_tempFolder, v = FALSE)
  
  return(lipDict)
}


# Histograms ####

makeUpperPlot3 <- function(data.xyzUp, dv, radio_input) {
  if (dim(data.xyzUp)[1] == 0) {
    
    df <- data.frame() #blank dataframe, for a blank plot
    plt <- ggplot(df) + geom_point() + 
      xlim(dv$dv_xMin, dv$dv_xMax) + 
      ylim(dv$dv_yMin, dv$dv_yMax) +
      labs(title = "Upper Leaflet",
           x = "Structure File X coordinate",
           y = "Structure File Y coordinate") +
      theme(legend.position = "bottom", plot.title = element_text(hjust=0.5))
    
  } else {
    data.xyzUp$cis         <- NA
    data.xyzUp$trans       <- NA
    data.xyzUp$resonance   <- NA
    data.xyzUp$error       <- NA
    data.xyzUp$noHighlight <- NA
    
    data.xyzUp$cis       <- ifelse(data.xyzUp$Lipid %in% dv$dv_totalCisList, "Present", "None")
    data.xyzUp$trans     <- ifelse(data.xyzUp$Lipid %in% dv$dv_totalTransList, "Present", "None")
    data.xyzUp$resonance <- ifelse(data.xyzUp$Lipid %in% dv$dv_totalResList, "Present", "None")
    data.xyzUp$error     <- ifelse(data.xyzUp$Lipid %in% dv$dv_totalErrList, "Present", "None")
    data.xyzUp$noHighlight <- "Present"
    
    
    plt <- ggplot(data.xyzUp, aes(x=xCoord, y=yCoord, label=Lipid,
                                  text = paste("<b>Lipid:</b> ", Lipid,
                                               "<br><b>Cis:</b>", cis,
                                               "<br><b>Trans:</b>", trans,
                                               "<br><b>Resonance:</b>", resonance,
                                               "<br><b>Error:</b>", error,
                                               "<br><b>X:</b>", format(xCoord, digits=4),
                                               "<br><b>Y:</b>", format(yCoord, digits=4)))) +
      xlim(dv$dv_xMin, dv$dv_xMax) +
      ylim(dv$dv_yMin, dv$dv_yMax) +
      labs(title = "Upper Leaflet",
           x = "Structure File X coordinate",
           y = "Structure File Y coordinate") +
      theme(legend.position="bottom", plot.title = element_text(hjust=0.5))
    
    
    if(radio_input == "cis") {
      text.cis.upper <- data.xyzUp[data.xyzUp$Lipid %in% dv$dv_totalCisList, ]
	  
      upper.colours <- c("None" = "grey45", "Present" = "#CCBB44")
      plt <- plt + geom_point(size=2, aes(color=cis)) +
        scale_color_manual("Cis Bond:", values=upper.colours)
    } else if (radio_input == "trans") {
      text.trans.upper <- data.xyzUp[data.xyzUp$Lipid %in% dv$dv_totalTransList, ]
	  
      upper.colours <- c("None" = "grey45", "Present" = "#228833")
      plt <- plt + geom_point(size=2, aes(color=trans)) +
        scale_color_manual("Trans Bond:", values=upper.colours)
    } else if (radio_input == "res") {
      text.res.upper <- data.xyzUp[data.xyzUp$Lipid %in% dv$dv_totalResList, ]
      upper.colours <- c("None" = "grey45", "Present" = "purple")
      plt <- plt + geom_point(size=2, aes(color=resonance)) +
        scale_color_manual("Resonance Bond:", values=upper.colours)
    } else if (radio_input == "err") {
      text.err.upper <- data.xyzUp[data.xyzUp$Lipid %in% dv$dv_totalErrList, ]
      
      upper.colours <- c("None" = "grey45", "Present" = "#EE6677")
      plt <- plt + geom_point(size=2, aes(color=error)) +
        scale_color_manual("Structural Error:", values=upper.colours)
    } else if (radio_input == "") {
      text.nh.upper <- data.xyzUp[data.xyzUp$noHighlight, ]
      upper.colours <- c("Present" = "grey45")
      
      plt <- plt + geom_point(size=2, aes(color=noHighlight)) + 
        scale_color_manual("All points", values=upper.colours)
    }
  }
  return(plt)
}


makeLowerPlot3 <- function(data.xyzDown, dv, radio_input) {
  if(dim(data.xyzDown)[1] == 0) {
    
    df <- data.frame() #blank dataframe, for a blank plot
    plt <- ggplot(df) + geom_point() +
      xlim(dv$dv_xMin, dv$dv_xMax) +
      ylim(dv$dv_yMin, dv$dv_yMax) +
      labs(title = "Lower Leaflet",
           x = "Structure File X coordinate",
           y = "Structure File Y coordinate") +
      theme(legend.position="bottom", plot.title = element_text(hjust=0.5))
    
  } else {
    # to make sure the legend has all points
    data.xyzDown$cis       <- NA
    data.xyzDown$trans     <- NA
    data.xyzDown$resonance <- NA
    data.xyzDown$error     <- NA
    data.xyzDown$noHighlight <- NA 
    
    data.xyzDown$cis       <- ifelse(data.xyzDown$Lipid %in% dv$dv_totalCisList, "Present", "None") 
    data.xyzDown$trans     <- ifelse(data.xyzDown$Lipid %in% dv$dv_totalTransList, "Present", "None") 
    data.xyzDown$resonance <- ifelse(data.xyzDown$Lipid %in% dv$dv_totalResList, "Present", "None") 
    data.xyzDown$error     <- ifelse(data.xyzDown$Lipid %in% dv$dv_totalErrList, "Present", "None") 
    data.xyzDown$noHighlight <- "Present" #add column that if there's an entry in it, it's set to present
    
    plt <- ggplot(data.xyzDown, aes(x=xCoord, y=yCoord, label=Lipid,
                                    text = paste("<b>Lipid:</b>", Lipid,
                                                 "<br><b>Cis bond:</b>", cis,
                                                 "<br><b>Trans:</b>", trans,
                                                 "<br><b>Resonance:</b>", resonance,
                                                 "<br><b>Structure Error:</b>", error,
                                                 "<br><b>X:</b>", format(xCoord, digits=4),
                                                 "<br><b>Y:</b>", format(yCoord, digits=4)))) +
      xlim(dv$dv_xMin, dv$dv_xMax) + 
      ylim(dv$dv_yMin, dv$dv_yMax) +
      labs(title = "Lower Leaflet",
           x = "Structure File X coordinate",
           y = "Structure File Y coordinate") +
      theme(legend.position="bottom", plot.title = element_text(hjust=0.5))
    
    
    if (radio_input == "cis") {
      text.cis.lower <- data.xyzDown[data.xyzDown$Lipid %in% dv$dv_totalCisList, ]
      lower.colours <- c("None" = "grey45", "Present" = "#CCBB44")
      
      plt <- plt + geom_point(size=2, aes(color=cis)) +
        scale_color_manual("Cis bond:", values=lower.colours)
    } else if (radio_input == "trans") {
      text.trans.lower <- data.xyzDown[data.xyzDown$Lipid %in% dv$dv_totalTransList, ]
      lower.colours <- c("None" = "grey45", "Present" = "#228833")
      
      plt <- plt + geom_point(size=2, aes(color=trans)) +
        scale_color_manual("Trans bond:", values=lower.colours)
    } else if (radio_input == "res") {
      text.res.lower <- data.xyzDown[data.xyzDown$Lipid %in% dv$dv_totalResList, ]
      lower.colours <- c("None" = "grey45", "Present" = "purple")
      
      plt <- plt + geom_point(size=2, aes(color=resonance)) +
        scale_color_manual("Resonance Bond:", values=lower.colours)
    } else if (radio_input == "err") {
      text.err.lower <- data.xyzDown[data.xyzDown$Lipid %in% dv$dv_totalErrList, ]
      lower.colours <- c("None" = "grey45", "Present" = "#EE6677")
      
      plt <- plt + geom_point(size=2, aes(color=error)) +
        scale_color_manual("Structural Error:", values=lower.colours)
    } else if (radio_input == "") {
      text.nh.lower <- data.xyzDown[data.xyzDown$noHighlight, ]
      lower.colours <- c("Present" = "grey45")
      plt <- plt + geom_point(size=2, aes(color=noHighlight)) +
        scale_color_manual("All points", values=lower.colours)
    }
  }
  return(plt)
}


makeSummaryPlot2 <- function(dv) {
  group.colors <- c("Total Lipids" = "grey45",
                    "Errors" = "#EE6677",
                    "Cis bonds" = "#CCBB44",
                    "Trans bonds" = "#228833",
                    "Resonance bonds" = "purple")
  
  
  order.groups <- c("Total Lipids", "Cis bonds", "Trans bonds", "Errors", "Resonance bonds")
  req(dv$dv_lipDict)
  summ_data <- data.frame(
    type = c("Total Lipids", "Errors", "Cis bonds", "Trans bonds", "Resonance bonds"),
    value = c(dv$dv_lipDict$getNumLipids(),
              length(dv$dv_lipDict$getTotalErrorsShiny()),
              length(dv$dv_lipDict$getTotalCisBondsShiny()),
              length(dv$dv_lipDict$getTotalTransBondsShiny()),
              length(dv$dv_lipDict$getTotalResBondsShiny()))
  )
  
  plt <- ggplot(data=summ_data, aes(x = type, y = value, fill=type)) +
    geom_bar(stat="identity") +
    geom_text(aes(label=value), vjust = -0.5) + 
    ggtitle("Summary of Structure File") +
    ylab("Number of lipids containing:") +
    scale_fill_manual(values = group.colors) +
    scale_x_discrete(limits = order.groups) +
    theme(plot.title = element_text(size=12, hjust = 0.5),
          axis.title.y = element_text(size=10),
          axis.title.x = element_blank())
  
  return(plt)
}
