# CompLiMet App Template by Emily Hashimoto-Roth
# Shiny app

#Updates:
#Version 3: 
#   Put everything together, and sent to Anu for upload.
#Version 4: 
    # found a bug - loading multiple files in a row seemed to overlap with each other - 
    # errors appeared on structures they weren't supposed to have, and it seems to be due to something along the lines of previous uploads were
    # not being overwritten completely. Also, clicking the error link once caused it to proc twice. Which was not expected behaviour.
    # Anu suggested perhaps this was due to it being an observe event within an observe event. Moving the error out of the run event, this
    # in a single test seems to have fixed it. SO, going to move everything I can out of the run event. 
    # Second, going to change important variables reactiveValues
#Version 6:
  #long story short, I was putting together version 5, added something to version 4, so making version 6 to 
  #put everything together and now move forward. As per a conversation with Mira, added some things: download
  #available for a csv for the summary. Changing scatter plots to plotly so we can hover and see the names of the lipids
  #other general updates as well (eg: v5 had updated the website text)
#Version 7:
 # did some updates, sent version 6 to be put online prior to paper testing, so made version 7.
 # goal for version 7, clean up code, fix bugs, ge the proper error handling - empty file sometimes has a bad error message
#version 8:
 # deleting extra code at the end in the "code dumping ground". Have previous versions just in case I need something from there.
# version 9:
 # deleting the final extra code, cleaning up comments, for upload.


library(bsicons)
library(bslib)
library(DT)
library(ggplot2)
library(gridExtra)
library(NGLVieweR)
library(plyr)
library(reticulate)
library(rjson)
library(shiny)
library(shinydashboard)
library(stringr)
library(waiter)
library(zip)
library(plotly) #20251002 added to replace scatter plot


getCurrentFileLocation <- function() {
  this_file <- commandArgs() %>%
    tibble::enframe(name = NULL) %>%
    tidyr::separate(col=value, into=c("key", "value"), sep="=", fill='right') %>%
    dplyr::filter(key == "--file") %>%
    dplyr::pull(value)
  if (length(this_file) == 0) {
    this_file <- rstudioapi::getSourceEditorContext()$path
  }
  return(dirname(this_file))
}


# R and python source files
main.dir <- getCurrentFileLocation()
setwd(main.dir)

source("src/app_authors_page.R")
source("src/app_download_page.R")
source("src/app_errorcode_page.R")
source("src/app_overview_page.R")
source("src/app_troubleshoot_page.R")

source("src/LipidTab_functions.R")
source("src/PDBTab_functions.R")
source_python("src/COMLiSI.py")
Sys.setenv(RETICULATE_PYTHON = "<PATH_TO_ENVIONMENT>/comlisi_env/python.exe")
use_condaenv("PATH_TO_ENVIRONMENT>/comlisi_env/python.exe")


# UI
sidebar <- dashboardSidebar(
  sidebarMenu(
    div(
      align = "center",
      br(),
      tags$figure(
        tags$img(src = "/small_logo_sketch_v2.png", #CoMLiSI Logo (small)
                 width = 100,
                 alt = "")  # concise descriptive text
      ),
      h4("CoMLiSI v1"),  # Abbreviated name and version
      br()
    ),
    menuItem("Getting started", tabName = "start", icon = icon("gauge")),
    menuItem("Download sample data", tabName = "sample", icon = icon("download")),
    menuItem("Analyze", tabName = "analyze", icon = icon("magnifying-glass")),
    menuItem("Troubleshoot", tabName = "troubleshoot", icon = icon("screwdriver-wrench")),
    menuItem("Error/Warning", tabName = "errWarning", icon = icon("bug")),
    menuItem("Authors and citing", tabName = "cite", icon = icon("pencil")),
    menuItem("Return to In Silico Biology", icon = icon("house"), href = "https://www.insilicobiology.ca")
  )
)



elementSaveRadio <- function(id) {
  radioButtons(inputId = id, label = "Element to Save", inline = T,
               choices = list(
                 "All"        = "All",
                 "Carbon"     = "C",
                 "Hydrogen"   = "H",
                 "Oxygen"     = "O",
                 "Phosphorus" = "P",
                 "Nitrogen"   = "N"
               ))
}


waiting_screen <- tagList(
  spin_flower(),
  h3("Analyzing Structure...")
)



#generateGettingStartedPage

body <- dashboardBody(
  tabItems(
    
    # Getting Started page
    tabItem(
      tabName = "start",
      generateOverviewPage()
    ),

    # Author and citation page
    tabItem(
      tabName = "cite",
      generateAuthorPage()
    ),

    # Download
    tabItem(
      tabName = "sample",
      generateDownloadPage()
    ),

    # Troubleshoot tab
    tabItem(
      tabName = "troubleshoot",
      generateTroubleshootPage()
    ),
    
    # error/warning codes explained
    tabItem(
      tabName = "errWarning",
      generateErrorCodePage()
    ),
    
    
    ############################################
    #     ANALYZE PAGE FOR RUNNING CoMLiSI     #
    ############################################
    tabItem(
    
      tabName = "analyze",
      fluidRow(
        tabBox(
        
          id = "tabset",
          width=12,
          
          tabPanel("Membrane",
                   useWaiter(),
                   #box(
                   width = 50,
                   style = "margin-left: 1%; margin-right: 1%",
                   
                   span(style="visibility:hidden", textInput( "counter", "", "0")), #Anu's counter
                   
                   h2("ComLiSI Analyze page: Membrane"),
                   
                   fluidRow(
                     #style = "margin-left: 1%;",
                     
                     div(fileInput("file1", "Select Structure file to load:",
                                   multiple = FALSE,
                                   accept = c(".pdb", ".gro")),
                         
                         style = "width: 70%; display: inline-block; vertical-align: middle;"),
                     br(),
                     textOutput(outputId = "PDB_file"),
                     
                     div(actionButton(inputId = "run",
                                      label = "Analyze Lipid Structures",       #20250512 - changing from Analyze PDB to Analyze Lipid Structures
                                      icon = icon("play"),
                                      class = "btn-warning",
                                      style = "color: #fff;"),
                         style = "display: inline-block; vertical-align: middle; padding: 5%;"),
                   ),
                   hr(),
                   
                   h3(textOutput(outputId = "lipidTitleOut")),
                   fluidRow(
                     #style = "margin-left: 1px;",
                     h3(textOutput(outputId = "NGLTitle")),
                     
                     div(
                       NGLVieweROutput("PDB_structure", height="500px"),# width = "500px"), #width = "500px" set the height and width. Perhaps make a square if possible? Also set margin:auto for centering
                       
                       style = "width: 100%; vertical-align: middle; display: inline-block; margin: auto;"
                     ), #can we do a fullscreen button?
                     
                     div(
                       style = "vertical-align: middle; padding: 5%; display: inline-block;",
                       fluidRow(
                         radioButtons(
                           inputId = "NGLRadio",
                           label = "Highlight lipids displaying:",
                           c("No Highlights" = "",
                             "Cis Bonds" = "cisBond",
                             "Trans Bonds" = "transBond",
                             "Resonance Bonds" = "resBond",
                             "Structural Errors" = "err"),
                           inline=T
                         ),
                       ),
                       
                       fluidRow(
                         column(3, actionButton("snapshot_PDB", label = "Save Snapshot", icon=icon("camera"))),
                         column(3, downloadButton("downloadPDBFile", label = "Download PDB file", icon=icon("download"))),
                       ),
                       
                       fluidRow(
                         span(textOutput(outputId = "NGL_Viewer_Info"), style = "color:red")
                       ),
                       
                     ),
                   ),
                   hr(),
                   
                   
                   fluidRow(
                     h3("Upper and lower leaflet of the membrane"),
                     column(12,
                            column(6,
                                   style = "width:475px; height:475px; vertical-align: middle; display: inline-block;",
                                   plotlyOutput(outputId = "upperPlotly")
                            ),
                            column(6,
                                   style = "vertical-align: middle; display: inline-block; width: 475px; height:475px;",#  padding: 1%",
                                   plotlyOutput(outputId = "lowerPlotly")
                            )
                     )
                   ),
                   br(),
                   
                   fluidRow(
                     div(
                       radioButtons(
                         inputId = "radio",
                         label = "Bond Type to Show",
                         c("No Highlight" = "",
                           "Cis Bonds" = "cis",
                           "Trans Bonds" = "trans",
                           "Resonance Bonds" = "res",
                           "Structure Errors" = "err"),
                         selected = "",
                         inline=T
                       ),
                     )
                   ),
                   hr(),
                   
                   fluidRow(
                     h3("Summary"),
                     htmlOutput("summary_output"),
                     br(),
                   ),
                   fluidRow(
                     plotOutput(outputId = "summary_plot")
                   ),
                   fluidRow(
                     downloadButton("download_summary", label = "Download Summary")
                   ),
                   hr(),
          ), #end tabPanel PDB
          
          tabPanel("Lipid",
                   box(
                     width = 50,
                     style = "margin-left: 1%; margin-right:1%;",
                     
                     fluidRow(
                       h2("CoMLiSI Analyze page: Lipid"),
                       h3("Select Lipid"),
                       selectizeInput("lipidSelection", "choose a lipid:",
                                      choices = c("Please upload a structure file"),
                                      options = list(maxOptions = 3000)),
                       #choices = c("DCPC78", "DLIP306", "DEPS353", "DLPA91", "DMPA394")), #choices are going to be from the PDB file read in.
                     ), #need to have these choices as null or something, and then populate this after.
                     hr(),
                     
                     fluidRow(
                       style = "height: 550px",
                       h3(textOutput(outputId = "lipidTitleOut_Lipid")),
                       column(10, div(
                         textOutput(outputId = "Lipid_NGLText"),
                         NGLVieweROutput("lipid_structure", height="550px"),
                         style = "width: 100%; vertical-align: middle; display: inline-block;"
                       )), #end NGL Viewer Div/column
                       
                       column(2, div(
                         style = "vertical-align: middle; margin: auto; display: inline-block;", #padding: 5%;
                         checkboxInput("cisBond_lipid", "Cis Bonds", FALSE),
                         checkboxInput("transBond_lipid", "Trans Bonds", FALSE),
                         checkboxInput("resonanceBond_lipid", "Resonance Bonds", FALSE),
                         checkboxInput("errors_lipid", "Structural Errors", FALSE),
                         actionButton("snapshot_lipid", label = "Save Snapshot", icon=icon("camera")),
                         downloadButton("download_lipid_PDB", label = "Download PDB")
                       )), #end checkbox div
                     ),
                     br(),
                     
                     fluidRow(
                       htmlOutput("lipid_summary_2"),
                     ),
                     br(),
                     
                     fluidRow(
                       span(htmlOutput("lipid_error_summary"), style = "color:red"),
                     ),
                     hr(), 
                   
                     fluidRow(
                       # histograms
                       h3("Bond-length Histograms"),
                       div(
                         plotOutput(outputId = "histoplot"),
                         column(
                           width = 4,
                           checkboxInput("lipid_hist", "Lipid bonds", TRUE),
                         ), #column1
                         column(
                           width = 4,
                           checkboxInput("membrane_hist", "Input Membrane bonds", TRUE),
                         ),
                         column(
                           width = 4,
                           checkboxInput("database_hist", "Reference Membrane bonds", TRUE),
                         ),
                         downloadButton("download_histogram", label = "Download Histogram"),
                         downloadButton("download_bond_lengths", label = "Download Bond Lengths")
                       ), #histogram div
                     ),
                     br(),
                     hr(),
                     
                     fluidRow(
                       h3("Adjacency Matrices"),
                       
                       #adjacency matrices panels ###
                       div(
                         tabsetPanel(
                           tabPanel("Adjacency Matrix",
                                    h2("Bond Order Adjacency Matrix"),
                                    hr(),
                                    elementSaveRadio("BORadio"),
                                    hr(),
                                    
                                    DT::dataTableOutput("BOAdjMatrix"),#), #overflow-x: scroll; overflow-y:scroll; 
                                    br(),
                                    downloadButton("download_AdjMatrix", label = "Download Adj Matrix"),
                           ),
                           tabPanel("Binary Adjacency Matrix",
                                    h2("Binary Adjacency Matrix"),
                                    hr(),
                                    elementSaveRadio("BinRadio"),
                                    
                                    hr(),
                                    DT::dataTableOutput("BinAdjMatrix"), #), # overflow-x: scroll; overflow-y: scroll;
                                    br(),
                                    downloadButton("download_BinMatrix", label = "Download Binary Matrix"),
                           ),
                           tabPanel("Distance Matrix",
                                    h2("Distance Matrix"),
                                    hr(),
                                    elementSaveRadio("DistRadio"),
                                    
                                    hr(),
                                    DT::dataTableOutput("DistAdjMatrix"),
                                    br(),
                                    downloadButton("download_DistMatrix", label = "Download Distance Matrix"),
                           ),
                           tabPanel("Cis/Trans Matrix",
                                    h2("Cis/Trans Matrix"),
                                    hr(),
                                    elementSaveRadio("CTRadio"),
                                    
                                    hr(),
                                    textOutput(outputId = "ctTitleOut"),
                                    DT::dataTableOutput("CisTransAdjMatrix"),#overflow-x: scroll; overflow-y: scroll;
                                    br(),
                                    downloadButton("download_ctMatrix", label = "Download Cis/Trans Matrix"),
                           ),
                         ),
                       ), #matrix tab div ###
                     ), #end fluid row
                   ), #end box
          ) #end Lipid tabpanel
        ), #end tab box
      ) #end fluidRow
    ) #end tabitem
  ), #end tabitems
  
  ################
  # HEADER TITLE #
  ################
  tags$head(tags$script(HTML(
    '$(document).ready(function() {
        $("header").find("nav").append(\'<span class="myClass">CoMLiSI</span>\');
      })'
  )))
) #end dashboard body


ui <- dashboardPage(
  dashboardHeader(title = tags$a(id="logomainlink", href='https://www.insilicobiology.ca/',"In Silico Biology")),
  sidebar,
  body,
  skin = "black",
  tags$head(tags$title("CoMLiSI"),
            includeCSS("www/complimetGUI.css")
  )
)

#source("src/app_troubleshootPage_update.R")

# Server
server <- function(input, output, session) {
  options(shiny.maxRequestSize=30*1024^2) #set the max file size to ~30MB, up from the 5 it was before.
  
  #if (!interactive()) sink(stderr(), type = "output") #standard rShiny log for the server. Standard error, and everything else. Print statements, etc.
  
  
  main.dir <- getCurrentFileLocation()
  ts <- format(Sys.time(), format = "%Y%m%d%H%M%S")
  
  ifelse(!dir.exists(file.path(paste(main.dir, "/www/tmp/", sep=""))),
         dir.create(file.path(paste(main.dir,"/www/tmp/", sep=""))), FALSE)
  
  dir.create(file.path("./www/tmp/", ts))
  temp_folder <- paste("./www/tmp/", ts, sep="")

  
  w <- Waiter$new(html = waiting_screen, color = "#1e282c")

  # initialize the dataValues
  dataValues <- reactiveValues(
    runCount             = 0,
    dv_file_in           = NULL,
    dv_lipDict           = NULL,
    dv_newPDB            = NULL,
    dv_totalCisList      = NULL,
    dv_totalTransList    = NULL,
    dv_totalErrList      = NULL,
    dv_totalResList      = NULL,
    dv_xMax              = NULL,
    dv_xMin              = NULL,
    dv_yMax              = NULL,
    dv_yMin              = NULL,
    dv_lipidSelected     = NULL,
    lipid_PDB            = NULL,
    lipid_cisList        = NULL,
    lipid_transList      = NULL,
    lipid_errorList      = NULL,
    lipid_resList        = NULL,
    lipid_summary        = NULL,
    runClick             = F,
    PDB_scatterplot_data = NULL,
    processing_complete  = NULL,
    dv_tempFolder        = NULL
  )
  
  # reset the dataValues to null
  resetData <- function() {
    # print("resetting data")
    dataValues$dv_file_in           = NULL
    dataValues$dv_lipDict           = NULL
    dataValues$dv_newPDB            = NULL
    dataValues$dv_totalCisList      = NULL
    dataValues$dv_totalTransList    = NULL
    dataValues$dv_totalErrList      = NULL
    dataValues$dv_totalResList      = NULL
    dataValues$dv_xMax              = NULL
    dataValues$dv_xMin              = NULL
    dataValues$dv_yMax              = NULL
    dataValues$dv_yMin              = NULL
    dataValues$dv_lipidSelected     = NULL
    dataValues$lipid_PDB            = NULL
    dataValues$lipid_cisList        = NULL
    dataValues$lipid_transList      = NULL
    dataValues$lipid_errorList      = NULL
    dataValues$lipid_resList        = NULL
    dataValues$lipid_summary        = NULL
    dataValues$runClick             = FALSE
    dataValues$PDB_scatterplot_data = NULL
    dataValues$processing_complete  = FALSE
  }
  

  # PDB TAB Server #########
  
  # Text for after file is uploaded
  observeEvent(input$file1, {
    output$PDB_file <- renderText({
      uploadOutput()
    })
  })
  

  
  # NGL PDB tab snapshot ###
  observeEvent(input$snapshot_PDB, {
    
    newName = tools::file_path_sans_ext(dataValues$dv_file_in$name)
    
    savePDBNGLViewSnapshot(newName)
  })
  
  
  # NGL PDB tab run button ###
  observeEvent(input$run, {
    startTime <- Sys.time()
    
    if (dataValues$runCount > 0) {
      resetData()
    }
    
    dataValues$dv_tempFolder <- temp_folder
    
    file_in <- input$file1
    if (is.null(file_in)) {
      output$PDB_file <- renderText({
        return("File uploaded detected to be empty. Please upload a structure file containing Lipid structures")
      })
    }
    
    # file cannot be empty, so requiring the file to pass this line
    req(file_in)

    # only accept .pdb or .gro files. So, regex to check the file extensions
    if (!grepl("\\.pdb$|\\.PDB$|\\.gro$|\\.GRO$", file_in$datapath)){
      print("File Extension mismatch.")
      output$PDB_file <- renderText({
        return("Please upload a .pdb or .gro structure file")
      })
      file_in <- NULL
    }
    
    req(file_in, cancelOutput = TRUE)
    if (is.null(file_in)) {
      print("file is null")
    }
    
    dataValues$dv_file_in <- file_in
    
    
    # Show the screenwaiter waiting screen.
    #waiter_show(html = waiting_screen, color = "#1e282c")
    w$show()
    
    
    ##### collect the data we need, initialize and set variables #####
    countVal = as.numeric(input$counter)
    
    countVal = countVal +1
    
    updateTextInput(session, "counter",
                    label = "", 
                    value = countVal)
    
    lipDict <- generateLipDict3(dataValues)
    dataValues$dv_lipDict <- lipDict
    
    if (length(dataValues$dv_lipDict$seqDict) == 0) {
      output$PDB_file <- renderText({
        return("No Lipid residues detected in the uploaded structure file. \n
               Please upload a structure file containing Lipid Structures")
      })
      w$hide()#waiter_hide()
      resetData()
    }
    
    req(length(dataValues$dv_lipDict$seqDict) > 0)

    w$update(html = "dictionary initialized")
    #waiter_update(html = "dictionary initialized")
    
    #initialize the variables in dataValues to replace the ones used in the PDB tab.
    dataValues$dv_newPDBstr      <- dataValues$dv_lipDict$makeAllPDBStr()   # PDB String from python
    dataValues$dv_totalCisList   <- dataValues$dv_lipDict$getTotalCisBondsShiny()   # total cis bond list for upper and lower scatter plots
    dataValues$dv_totalTransList <- dataValues$dv_lipDict$getTotalTransBondsShiny() # total trans bond list for upper and lower scatter plots
    dataValues$dv_totalErrList   <- dataValues$dv_lipDict$getTotalErrorsShiny() # total list of errors for upper and lower scatter plots
    dataValues$dv_totalResList   <- dataValues$dv_lipDict$getTotalResBondsShiny() # total resonance bond list for upper and lower scatter plots.
    
    #get the 2D list of the xyz coordinates of the center points for all the lipids in the PDB file. For scatter plots
    list.network <- dataValues$dv_lipDict$showNetwork()
    
    #cast these to a matrix (character matrix), and turn that into a dataframe with the column names of the first row in the 2D list
    data.network <- data.frame(matrix(unlist(list.network[-1]), nrow=length(list.network[-1]), byrow=TRUE),stringsAsFactors=FALSE)
    colnames(data.network) <- unlist(list.network[1])
    
    #cast the XYZ coordinate columns to numerics
    data.network$xCoord <- as.numeric(as.character(data.network$xCoord))
    data.network$yCoord <- as.numeric(as.character(data.network$yCoord))
    data.network$zCoord <- as.numeric(as.character(data.network$zCoord))
    
    # save the data.network data to the reactive dataValues
    dataValues$PDB_scatterplot_data = data.network
    
    #find the max and min values for x and y coordinates. To determine the range for the figure
    dataValues$dv_xMax <- max(unlist(data.network$xCoord), na.rm = T)
    dataValues$dv_xMin <- min(unlist(data.network$xCoord), na.rm = T)
    dataValues$dv_yMax <- max(unlist(data.network$yCoord), na.rm = T)
    dataValues$dv_yMin <- min(unlist(data.network$yCoord), na.rm = T)
    
    
    dataValues$processing_complete = T
    
    if (is.null(dataValues$runCount)) {
      dataValues$runCount = 0
    }
    dataValues$runCount = dataValues$runCount + 1
    #w$hide()#waiter_hide()
    
    dataValues$runClick = T
    
    
    # # end of run button ####    
    #sink()
    totalTime <- Sys.time() - startTime
    print(totalTime)
  }) #end run button
  
  
  # Once processing the run button is finished, update the options and figures.
  observeEvent(dataValues$processing_complete, {
    req(dataValues$processing_complete)
    
    # PDB tab PDB file info ####
    output$PDB_file <- renderText({
      text <- paste("Number of lipids: ", dataValues$dv_lipDict$getNumLipids())
      return(text)
    })
    
    
    # PDB Tab summary ####
    output$summary_plot <- renderPlot({
      .summary_plot()
    })
    
    lipNGL_PDB2() #Update the lipid selection chosen for and from the dropdown menu on the Lipid tab
    
    # Lipid tab update Selection ####
    
    # Update the lipidSelection dropdown menu. Makes the list you can choose be from the lipids in the PDB file.
    updateSelectizeInput(session,
                      "lipidSelection",
                      label = "choose a lipid:",
                      choices = make_lipList2(dataValues)
    )
    
    
    # Lipid Tab histograms ####
    
    # Update the histoplots. Moving this function prevented it working
    output$histoplot <- renderPlot({
      .histPlot2()
    })
    
    # NGL Viewer text information. Lipid with more than 500 atoms detected? Only 1 lipid in PDB file? make mention of it.
    output$NGL_Viewer_Info <- renderText({
      
      largeLip <- FALSE
      for (element in dataValues$dv_lipDict$seqDict) {
        if (length(element$atoms) > 500) {
          largeLip <- TRUE
        }
      }
      
      text <- ""
      req(dataValues$dv_lipDict)
      if (dataValues$dv_lipDict$getNumLipids() == 1) {
        text <- paste("Note: only one lipid detected. This is the membrane summary tab. For more detailed information, including location of
                      structural features, please see the Lipid tab.")
      }
      if (largeLip) {
        text <- paste(text, "CoMLiSI has detected a lipid with more than 500 atoms. There may be inconsistencies displaying this lipid.")
      }
      return(text)
    })
    
    w$hide()#waiter_hide()
  })
  
  
  ##############################
  ## PDB Tab server functions ##
  ##############################
  
  #######################
  ## PDB Tab NGLVieweR ##
  #######################
  
  # Text title above the NGLVieweR widget.
  output$NGLTitle <- renderText({
    textOut <- ""
    if (!dataValues$runClick) {
      textOut <- paste("Please select structure file for upload")
    } else {
      textOut <- paste("NGLVieweR of lipids in the file: ", dataValues$dv_file_in$name) #PDB_name)
    }
    return(textOut)
  })
  
  
  # NGLVieweR Download Handler
  output$downloadPDBFile <- downloadHandler(
    filename = function() {
      newName = tools::file_path_sans_ext(dataValues$dv_file_in$name)
      newName = paste(newName, "_trimmed.pdb")
      paste(newName)
    },
    content = function(file) {
      write(dataValues$dv_newPDBstr, file)
    }
  )
  
  # NGL VieweR widget for the PDB tab. If not run, be blank. IF run, render the PDB file.
  output$PDB_structure <- renderNGLVieweR({
    if (!dataValues$runClick) {
      NGLVieweR("") %>%
        stageParameters(backgroundColor = "#1e282c")
    } else {
      pdb_View_std(dataValues$dv_newPDBstr)
    }
  })
  
  # observe event: NGL Viewer widget, highlighting which lipids have cis/trans/res bonds, errors. Also if none are highlighted.
  observeEvent(input$NGLRadio,{
    req(dataValues$runClick)

    if (input$NGLRadio == 'cisBond') {
      PDB_NGL_cis(dataValues$dv_lipDict)
      
    } else if (input$NGLRadio == "transBond") {
      PDB_NGL_trans(dataValues$dv_lipDict)
      
    } else if (input$NGLRadio == "resBond") {
      PDB_NGL_res(dataValues$dv_lipDict)
      
    } else if (input$NGLRadio == "err") {
      PDB_NGL_err(dataValues$dv_lipDict)
      
    } else if (input$NGLRadio == "") {
      PDB_NGL_blk(dataValues$dv_lipDict)
    } #end else if
  })
  
  
  output$NGL_Viewer_Info <- renderText({
    text <- ""
    
    return(text)
  })
  
  
  ##########################
  ## PDB Tab Scatter Plot ##
  ##########################
  
  # Upper scatter plot
  # Plotly for scatter plot rendering for better visualization, automatic snapshotting, zooming, etc.
  output$upperPlotly <- renderPlotly({
    if (is.null(dataValues$PDB_scatterplot_data)) {
      pUp <- ggplot() +
        theme_void() +
        geom_text(aes(0,0, label = "Please upload a structure file, and run the analysis"))
    } else {
      # Split the data into upper and lower leaflets based on the PDC center, then make the upper plot
      split.point <- dataValues$dv_lipDict$setPDBCenter()
      data.xyzUp <- dataValues$PDB_scatterplot_data[dataValues$PDB_scatterplot_data$zCoord > split.point, ]
      pUp <- makeUpperPlot3(data.xyzUp, dataValues, input$radio)
    }
    
    # Render the plot generated above. Remove the plotly logo, make the format a png, with the title "upper_leaf" for downloads.
    ggplotly(pUp, tooltip = "text") %>%
      config(
        toImageButtonOptions = list(
          format = "png",
          filename = "upper_leaf",
          height = NULL,
          width = NULL,
          scale = 1
        ),
        displaylogo = FALSE
      ) %>%
      layout(legend = list(x = 0.5, y = -0.2, orientation = 'h',
                           xanchor = "center")) #place the legend below the graph
  })
  
  
  # #Lower Scatter plot
  # Plotly for the scatter plots for better visualization, automatic snapshotting, etc.
  output$lowerPlotly <- renderPlotly({
    if (is.null(dataValues$PDB_scatterplot_data)) {
      pDown <- ggplot() +
        theme_void() +
        geom_text(aes(0,0, label = "Please upload a structure file, and run the analysis"))
    } else {
      # find the split point between upper and lower data. Populate the lower lipid list. Generate the plot from these data
      split.point <- dataValues$dv_lipDict$setPDBCenter()
      data.xyzDown <- dataValues$PDB_scatterplot_data[dataValues$PDB_scatterplot_data$zCoord <= split.point, ]
      pDown <- makeLowerPlot3(data.xyzDown, dataValues, input$radio) #
    }
    
    # Render the plot generated above. Remove the plotly logo, and make the format a png, with the image title "lower_leaf" for downloads
    ggplotly(pDown, tooltip = "text") %>%
      config(
        toImageButtonOptions = list(
          format = "png",
          filename = "lower_leaf",
          height = NULL,
          width = NULL,
          scale = 1
        ),
        displaylogo = FALSE
      ) %>%
      layout(legend = list(x = 0.5, y = -0.2, orientation = 'h',
                           xanchor = "center"))
  })
  
  
  #####################
  ## PDB Tab Summary ##
  #####################
  
  # Get the Summary for display from python
  output$summary_output <- renderText({
    if (!dataValues$runClick) {
      return("Please upload structure file and run it")
    } else {
      return(dataValues$dv_lipDict$makeLipidSummaryShinyForDisplay())
    }
  })
  
  # Make the bar plot of the summaries
  .summary_plot <- reactive({
    makeSummaryPlot2(dataValues)
  })
  
  # Download handler for the summary - text, csv, and plot
  output$download_summary <- downloadHandler(
    filename = function() {
      newName = tools::file_path_sans_ext(dataValues$dv_file_in$name)
      
      paste("PDBSummary_", newName, "_", Sys.Date(), ".zip", sep = "")
    },
    
    content = function(file) {
      temp_directory <- file.path(tempdir(), as.integer(Sys.time()))
      dir.create(temp_directory)
      
      # write the summary text file, the summary CSV, and the bar chart to a temporary folder
      writeLines(dataValues$dv_lipDict$makeLipidSummaryShinyForDownload(), file.path(temp_directory, "summary_text.txt"))
      write.csv(getSummary(), file.path(temp_directory, "summary_text_test.csv"))
      ggsave("summaryPlot.png", plot=.summary_plot(), device = "png", path = temp_directory)
      
      # zip the temporary folder and save.
      zip::zip(
        zipfile = file,
        files=dir(temp_directory),
        root=temp_directory
      )
    },
    contentType="application/zip"
  )

  # Get the CSV formatted summary from Python
  getSummary <- function() {
    testDf <- read.csv(text=dataValues$dv_lipDict$makeLipidSummaryCSVShiny(), sep=",", header=T)
    
    return(testDf)
  }
  
  ################################
  ## Lipid Tab server functions ##
  ################################
  
  #reactive called that runs populateDictionary, which updates the dataValues reactive value based on which lipid is selected in the drop down menu lipidSelection
  lipNGL_PDB2 <- reactive ({  
    req(dataValues$dv_lipDict)
    
    dataValues$dv_lipidSelected <- input$lipidSelection
    populateDictionary2(dataValues) #Update the dataValues reactive
  })
  
  
  ##########################
  ## Lipid Tab NGL Viewer ##
  ##########################
  
  ### NGL viewer structure window
  output$lipid_structure <- renderNGLVieweR({
    if (!dataValues$runClick) {
      NGLVieweR("") %>%
        stageParameters(backgroundColor = "#1e282c")
    } else {
      # runClick is true, so send the lipid_PDB value to the lipid tab NGLViewer, with ball and stick representation
      NGLVieweR(dataValues$lipid_PDB, format="pdb") %>%
        stageParameters(backgroundColor = "#1e282c") %>%
        addRepresentation("ball+stick")
    }
  })
  
  #Default title text for the Lipid Tab NGLViewer. Once a file is loaded, this disappears
  output$Lipid_NGLText <- renderText({
    if (is.null(dataValues$lipid_PDB)) {
      return("Please load structure file")
    } else {
      return(NULL)
    }
  })
  
  # if the lipid selection changes, update the reactive value(s), and remove the check boxes.
  observeEvent(input$lipidSelection, {
    lipNGL_PDB2()
    if (input$cisBond_lipid) { updateCheckboxInput(session, "cisBond_lipid", value = F) }
    if (input$transBond_lipid) { updateCheckboxInput(session, "transBond_lipid", value = F) }
    if (input$resonanceBond_lipid) { updateCheckboxInput(session, "resonanceBond_lipid", value = F) }
    if (input$errors_lipid) { updateCheckboxInput(session, "errors_lipid", value = F) }
  })

  #### Event for cis checkbox. If it's checked, highlight the atoms involved in cis bonds
  observeEvent(input$cisBond_lipid, {
    req(dataValues$runClick)
    cisCheck2(dataValues, input$cisBond_lipid)
  })
  
  
  #### Event for trans checkbox. If its checked, highlight the atoms involved in trans bonds
  observeEvent(input$transBond_lipid, {
    req(dataValues$runClick)
    transCheck2(dataValues, input$transBond_lipid)
  })
  
  
  ###### event for resonance bond checkbox. If it's checked, highlight the atoms involved in resonance bonds
  observeEvent(input$resonanceBond_lipid, {
    req(dataValues$runClick)
    resCheck2(dataValues, input$resonanceBond_lipid)
  })
  
  ##### event for error checkbox. If it's checked, highlight the atoms with errors.
  observeEvent(input$errors_lipid, {
    req(dataValues$runClick)
    errCheck2(dataValues, input$errors_lipid)
  })
  
  # save a snapshot of the lipid NGL view
  observeEvent(input$snapshot_lipid, {
    saveNGLViewSnapshot(dataValues$dv_lipidSelected)
  })
  
  # Download handler for the lipid PDB file
  output$download_lipid_PDB <- downloadHandler(
    filename = function() {
      newName = dataValues$dv_lipidSelected
      newName = paste(newName, "_trimmed.pdb")
      paste(newName)
    },
    content = function(file) {
      write(dataValues$lipid_PDB, file)
    }
  )

  ##########################
  ## Lipid Tab histograms ##
  ##########################
  
  # Generate the histogram plots, with the dataValues, and which of the histograms to render. Can be used for saving/etc
  .histPlot2 <- reactive({
    req(dataValues$runClick)
    plot_histograms2(dataValues,
                     input$database_hist,
                     input$membrane_hist,
                     input$lipid_hist)
  })

  # Download handler for the bond histogram plots
  output$download_histogram <- downloadHandler(
    filename = function() {
      paste("bond_histograms.svg")
    },
    content = function(file) {
      ggsave(file, plot=.histPlot2(), device="svg")
    }
  )
  
  # download handler for the bond lengths as a csv
  output$download_bond_lengths <- downloadHandler(
    filename = function() {
      newName = paste(dataValues$dv_lipidSelected, "_bondLengths.csv")
      paste(newName)
    },
    content = function(file) {
      write.csv(bondLengthsData(), file)
    }
  )
  
  # generate the lipid bond length data table (bond, bond type, bond order, bond length, the two atoms, and if there's an error)
  bondLengthsData <- reactive ({
    req(dataValues)
    req(dataValues$runClick)
    
    lip.bondLengths.df <- getBondLengthsData(dataValues)
    return(lip.bondLengths.df)
  })
  
  ##################################
  ## Lipid Tab Adjacency Matrices ##
  ##################################
  
  # Data for Bond Order Matrix
  BOMatrixData2 <- reactive ({
    req(dataValues)
    req(dataValues$runClick)
    
    lip.adjBO.df <- getBOMatrixData2(dataValues, input$BORadio)
    return(lip.adjBO.df)
  })
  
  # Data for binary adjacency matrix
  BinMatrixData2 <- reactive ({
    req(dataValues)
    req(dataValues$runClick)
    
    lip.adjBin.df <- getBinMatrixData2(dataValues, input$BinRadio)
    return(lip.adjBin.df)
  })
  
  # Data for cis-trans matrix
  CisTransAdjMatrixData2 <- reactive ({
    req(dataValues)
    req(dataValues$runClick)
    
    lip.ctMat.df <- getCTAdjMatrixData2(dataValues, input$CTRadio)
    return(lip.ctMat.df)
  })
  
  # Data for distance matrix 
  DistMatrixData2 <- reactive ({
    req(dataValues)
    req(dataValues$runClick)
    
    lip.distMat.df <- getDistMatrixData2(dataValues, input$DistRadio)
    return(lip.distMat.df)
  })
  
  # Bond order Matrix table render
  output$BOAdjMatrix <- DT::renderDataTable({
    req(dataValues$runClick)

    dat <- BOMatrixData2()
    makeMatrixDataTable(dat)
  })
  
  # Binary adjacency matrix table render
  output$BinAdjMatrix <- DT::renderDataTable({
    req(dataValues$runClick)

    dat <- BinMatrixData2()
    makeMatrixDataTable(dat)
  })
  
  # Distance matrix table render
  output$DistAdjMatrix <- DT::renderDataTable({
    req(dataValues$runClick)

    dat <- DistMatrixData2()
    makeMatrixDataTable(dat)
  })
  
  # Cis/Trans matrix table render
  output$CisTransAdjMatrix <- DT::renderDataTable({
    req(dataValues$runClick)

    dat <- CisTransAdjMatrixData2()
    makeMatrixDataTable(dat)
  })
  
  # Render for CT title. If no cis/trans bonds, it renders text "no cis or trans bonds"
  output$ctTitleOut <- renderText({
    req(dataValues$runClick)
    
    dat <- CisTransAdjMatrixData2()
    makeCTTitleOut(dat)
  })
  
  
  ############################################
  ## Lipid Tab Adj Matrix Download Handlers ##
  ############################################
  
  # Bond Order adjacency matrix download handler
  output$download_AdjMatrix <- downloadHandler(
    filename = function() {
      
      paste(dataValues$dv_lipidSelected, "_Bond_Order_Adj_Matrix.csv")
    },
    content = function(file) {
      write.csv(BOMatrixData2(), file)
    }
  )
  
  # Binary matrix download handler
  output$download_BinMatrix <- downloadHandler(
    filename = function() {
      paste(dataValues$dv_lipidSelected, "_binary_matrix.csv")
    },
    content = function(file) {
      write.csv(BinMatrixData2(), file)
    }
  )
  
  # Distance matrix download handler
  output$download_DistMatrix <- downloadHandler(
    filename = function() {
      paste(dataValues$dv_lipidSelected,"_Distance_Matrix.csv")
    },
    content = function(file) {
      write.csv(DistMatrixData2(), file)
    }
  )
  
  # cis trans matrix download handler
  output$download_ctMatrix <- downloadHandler(
    filename = function() {
      paste(dataValues$dv_lipidSelected, "_Cis_Trans_Adj_Matrix.csv")
    },
    content = function(file) {
      write.csv(CisTransAdjMatrixData2(), file)
    }
  )
  
  
  ###################
  ## Lipid Summary ##
  ###################
  
  output$lipid_summary_2 <- renderText({
    req(dataValues$runClick)
    
    return(dataValues$lipid_summary)
  })
  
  
  output$lipid_error_summary <- renderText({
    text.errors <- ""
    
    return(errorSumm2())
  })
  
  
  errorSumm2 <- reactive({
    req(dataValues$runClick)
    req(dataValues$dv_lipDict)
    
    esum <- dataValues$dv_lipDict$seqDict[[dataValues$dv_lipidSelected]]$getBondErrors()
    
    errors <- ""
    for (x in esum) {
      errors <- paste(errors, "Error found at:", x[1], x[2])
      errors <- paste(errors, "Error code:", x[5], "<br>")
    }
    
    return(errors)
  })
  
  
  # DEFAULTS ####
  
  #Histoplot on Lipid tab. Default before anything is run, Remove and replace with null values
  output$histoplot <- renderPlot({
    plt.blk <- ggplot() +
      theme_void() + 
      geom_text(aes(0,0, label = "Please upload a structure file, and run the analysis"))
    plt.blk
  })
  
  
  #Save click selections
  sele <- reactiveValues()
  
  
  observe({
    sele$aa <-
      str_extract(input$structure_selection, "(?<=[\\[])(.*?)(?=\\])")
    sele$aa_bond <-
      str_extract(input$structure_selection, "(?<=[\\]])(.*?)(?=[:space:])")
    sele$resiChain <-
      str_extract(input$structure_selection, "(?<=[]])(.*?)(?=[.])")
    sele$resi <-
      str_extract(input$structure_selection, "(?<=[]])(.*?)(?=[:])")
    sele$fileName <-
      str_extract(input$structure_selection, "(?<=[(])(.*?)(?=[.])")
  })
  
  
  output$selection = renderPrint({
    #Full selection
    print(paste("Full selection: ",input$structure_selection,sep=""))
    #Amino Acid
    print(paste("Amino Acid: ",sele$aa,sep=""))
    #Bond
    print(paste("Bond: ",sele$aa_bond,sep=""))
    #Residue number + ChainNAme
    print(paste("Residue number + ChainNAme: ",sele$resiChain,sep=""))
    #Residue number
    print(paste("Residue number: ",sele$resi,sep=""))
    #PDB name
    print(paste("PDB name: ",sele$fileName,sep=""))
    #SelAround
    print(paste("SelAround: ",input$structure_selAround,sep=""))
  })
  
  
  # reactive value for selected dataset
  datasetInput <- reactive({
    switch(input$dataset,
           "DEPS353" = a(href="www/DEPS353.pdb"),
           "DLPA91" = DLPA91.pdb,
           "DMPA394" = DMPA394.pdb)
  })
  
  
  output$table <- renderTable({
    datasetInput()
  })
}

# Run
shinyApp(ui, server)
