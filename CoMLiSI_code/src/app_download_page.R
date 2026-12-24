#    menuItem("Download sample data", tabName = "sample", icon = icon("download")),

# 07/08/2025 update: updating this page to match the file 20250508_downloadPage.html



generateDownloadPage <- function() {
  
  box(
    p(
      h1("Example Datasets"),
    ),
    p(
      h4("Preparing your data for CoMLiSI"),
      "Currently, CoMLiSI accepts either .PDB or .GRO files containing at least one atomic resolution 
      (i.e., non-coarse grained) lipid structure. The uploaded file can contain protein structures, 
      hydration shells, ions, etc. Non-lipid residues will be ignored during the analysis. 
      Please upload one file for analysis at a time. The maximum filesize for CoMLiSI is 30 MB, which 
      is approximately 2800 lipid residues with a pure lipid membrane, containing no protein or water
      residues.",
      
      br(),
    ),
    p(
      "All lipid residues need to have a unique identifier within the structure files. If there are 
      multiple lipid residues with the same residue name and residue number, CoMLiSI will treat those 
      residues as part of the same structure, and some features may be erroneously labelled as errors. 
      Similarly, if a lipid structure is split into multiple residue IDs, some bonds will be missing from
      each structure, and thus errors will be identified where there should be none.",
    ),
    p(
      h4("Sample Data"),
      "Provided are three sample data sets: a single lipid, a lipid membrane, and a large protein-lipid membrane system.",
      tags$ul(
        tags$li(
          "A PDB file of a single lipid, PS(22:1/22:1), DEPS. (13kB)",
          tags$a("Download", href = "./sample_datasets/DEPS353.pdb"),
        ),
        tags$li(
          "A PDB file of a lipid membrane containing: (1.72MB)",
          tags$a("Download", href = "./sample_datasets/membrane_PMm.pdb"),
          tags$ul(
            tags$li("Cholesterol, CHL1. 66 residues"),
            tags$li("GalCer(d18:1/16:0), BGAL-Cer1. 4 residues"),
            tags$li("PA(16:0/18:1), POPA. 1 residue"),
            tags$li("PC(16:0/18:1), POPC. 23 residues"),
            tags$li("PC(16:0/18:2), PLPC. 33 residues"),
            tags$li("PE(16:0/18:1), POPE. 17 residues"),
            tags$li("PE(16:0/20:4), PAPE. 15 residues"),
            tags$li("PI(16:0/18:1), POPI. 5 residues"),
            tags$li("PS(16:0/20:4), PAPS. 11 residues"),
            tags$li("SM(d18:1/18:0), SSM. 16 residues"),
            tags$li("SM(d18:1/24:1), NSM. 16 residues"),
          )
        ),
        tags$li(
          "A PDB file containing a mixed membrane system containing: (23MB)",
          tags$a("Download", href = "./sample_datasets/membrane_lipid_water.pdb"),
          tags$ul(
            tags$li("Protein residue, ANO6, 2 chains, 833 amino acids each"),
            tags$li("PC(16:0/18:1), POPC, 512 residues"),
            tags$li("Water solvation shell, TIP3. 70041 residues"),
            tags$li("Potassium ions. 191 residues"),
            tags$li("Calcium ions. 206 residues"),
          )
        )
      ),
    ),
    
    br(),
    hr(),
    
    width = 12
  )
}
