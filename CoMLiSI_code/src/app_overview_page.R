#generate Getting Started page
# 20250807 update: update page to the 20250604 overview page text
# 20261217 update: fixing for submission

generateOverviewPage <- function() {
  box(
    column(
      12,
      h1("Overview of CoMLiSI"),
      h4(tags$u("Co", .noWS="after"),"mputational ", tags$u("M", .noWS="after"), "embrane ", tags$u("Li", .noWS="after"), "pid ", tags$u("S", .noWS="after"), "tructure ", tags$u("I", .noWS="after"), "nspector (CoMLiSI); an application to validate lipid structures for use in ", tags$em("in silico"), "membrane simulations."),
      p(
        "CoMLiSI accepts and reads files containing all atom lipid structures, calculates various structural features of these lipids, informs the user of the locations of", tags$em("cis"), "and ", tags$em("trans"), "bonds, the locations of potential errors in the structure, and more. CoMLiSI is designed to assist in the curation of the lipid component of membrane simulations, by identifying structural features automatically, allowing users to manually curate their structures more efficiently."
        ),
      
      p(
        "Building the system to be simulated is a critical early step in performing simulations, and accurate structures are required to ensure accurate results from these experiments. Depending upon the system in question, there could be hundreds of lipid residues to be simulated, the result of this is that any manual curation becomes prohibitively challenging and time consuming. CoMLiSI aims to assist researchers in speeding up the curation process of all-atom lipid structures."
      ),
      
      p(
        "CoMLiSI is implemented in Python and R Shiny as a web-based application. The two tabs allow users to explore either all lipids within the uploaded structure file (via the Membrane tab), or view each lipid individually (via the Lipid tab)."
      ),
      br(),
      h4("CoMLiSI Features"),
      p(
        "Users upload a 3D structure file (currently, CoMLiSI supports both .PDB or .GRO files) containing atomic coordinates of the system to CoMLiSI, which filters out non-lipid residues, and proceeds then to analyze each individual lipid residue within the the file, and calculate various structural features of these lipids. The application then displays these features to the user under two tabs:", 
        ),
      p(
        "Membrane: Tab which displays information on all the lipids within the file, including:",
        tags$ul(
          tags$li("A panel to visualize the lipid components of the system uploaded. Can indicate which lipids contain", tags$em("cis"), "bonds, ", tags$em("trans"), "bonds, resonance bonds, or structural errors. Option to save a screenshot, or download a .PDB file is present."),
          tags$li("Scatter plots indicating the location of each lipid residue within the file. Can highlightwhich lipids contain", tags$em("cis"), "bonds,", tags$em("trans"), "bonds, resonance bonds, or structural errors. Options to save a screenshot of either scatter plots is present."),
          tags$li("A text summary of the lipids within the file, detailing the number of lipids present in the file and their residue names, as well as the number and names of lipids with errors,", tags$em("cis"), "bonds, and ", tags$em("trans"), "bonds."),
          tags$li("A graphical summary of the lipids within the file. The option to download a zip file containing the text and graphical summary is present."),
        ),
        
        "Lipid: Tab which displays information on individual lipids within the membrane, including: ",
        tags$ul(
          tags$li("A drop-down menu to select a lipid from the structure file."),
          tags$li("A panel to visualize the selected lipid. Options to display where on the lipid structure", tags$em("cis"), "bonds, ", tags$em("trans"), "bonds, resonance bonds, and errors were identified. The option to save a screenshot of the current pane, as well as download a pdb file of the selected lipd is present."),
          tags$li("A summary of the selected lipid. Displays lipid residue name, location of", tags$em("cis"),"and", tags$em("trans"), "bonds if present, and location of structure errors, if present."),
          tags$li("Histograms describing the Carbon-Carbon, Carbon-Nitrogen, Carbon-Oxygen, and Carbon-Phosphorus bond lengths in the selected lipid, in the uploaded file, and in a reference membrane. The option to download an image of the histograms, as well as downloading a .csv of the calculated bond lengths in the individual lipid, is present."),
          tags$li("Table populated by one of four adjacency matrices for the selected lipid. The option to filter the matrix to contain only a specific element, as well as the option to download the adjacency matrix, is present. There are four adjacency matrices available, which are:"),
            tags$ul(
              tags$li(tags$u("Bond Order Adjacency Matrix:"), "matrix depicting the bond-order between the atoms.0 for no bonds, 1.0 for a single bond, 1.5 for a resonance bond, and 2.0 for a double bond."),
              tags$li(tags$u("Binary Adjacency Matrix:"), "matrix depicting bonding between atoms. 1 indicates a bond of any kind, 0 indicates no bond."),
              tags$li(tags$u("Distance Matrix:"), "matrix depicting the distances between pairs of atoms in Angstroms. Atom pairs determined to not be bonded are indicated with 'NB' and either 'SH' for a bond that is too short, 'LO' for a bond that is too long, or 'SE' indicating the atom should not bond to another atom of the same type (i.e., hydrogen bonding to another hydrogen within the lipid structure)."),
              tags$li(tags$u("Cis/Trans Matrix:"), "matrix depicting if there is a", tags$em("cis"), " bond or ", tags$em("trans"), "bond between pairs of atoms.")
            ) 
        )
      ),
      tags$img(src="./flowchart_v3_webpage.svg"),
    ),
    width = 12
  )#/box
}
