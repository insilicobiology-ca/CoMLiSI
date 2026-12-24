#20250807 update: update page with 20250529 troubleshooting page

#    menuItem("Troubleshoot", tabName = "troubleshoot", icon = icon("screwdriver-wrench")),

generateTroubleshootPage <- function() {
  box(
    column(
      12,
      h1("Troubleshooting CoMLiSI"),
      p(
        "When troubleshooting, please review this list of common reasons for CoMLiSI failing to run.
        If you are still experiencing difficulties running our tool,  please contact ",
        tags$a("insilicobiology.ca@gmail.com", href = "mailto: insilicobiology.ca@gmail.com"),
        " for further assistance. Please include your input dataset and a description of the problem that
        you experienced. We will reproduce the problem and provide you with a solution."
      ),
      br(),
      h4("1. After uploading my file, the UI does not show my lipid structures."),
      p(
        "After uploading a file, it is necessary to press the orange button labelled 'Analyze Lipid 
        Structures'. The analysis will only begin once this button is pressed. Similarly, if you upload
        a second file, you must press the button again to start the analysis."
      ),
      br(),
      
      h4("2. I uploaded my file, but the progress bar says 'Maximum upload size exceeded'. What do I do?"),
      p(
        "The maximum upload file size is 30 MB. If you upload a file larger than that, the program will
        not run, as the file upload failed. If your file is larger than 30 MB, please split the file
        into multiple parts until each part is fewer than 30 MB, and try again.",
        br(),
        "If your file is smaller than 30 MB, please ",
        tags$a("contact us.", href = "mailto: insilicobiology.ca@gmail.com")
      ),
      br(),
      
      h4("3. My structure has Errors detected. What does this mean?"),
      p(
        "Structural errors refer to many things witn CoMLiSI (see the 'Error Code' tab for more 
        details), however, they are calculated from the positions of the atoms as defined in the 
        uploaded structure file. Structure errors occur when the distances between atoms fall outside 
        the bond-length limits (e.g., two carbon atoms are singly bonded due to the known lipid
        structure, but in the PDB file the distance between these atoms is too long for a single bond,
        an error is detected, logged, and displayed to the user). This could result in a situation 
        where these atom positions could lead to a fundamental disruption of the lipid structure, eg,
        atoms out of positition causing broken bonds, or a conformational change about a carbon-carbon
        double bond, turning a cis bond into a trans bond. Once an error is detected, the user can
        use the NGLVieweR window in the Lipid tab to visualize the lipid in question, determine the 
        severity of the error, and then decide if they wish to correct the structure error, using 
        other tools."
      ),
      
      
      br(),
      h4("4. What do the error codes mean? Where can I find more information about these?"),
      p(
        "The error codes in the 'Lipid' tab describe the errors/warnings found within the structure. 
        For example, the error code:", tags$br(),
        tags$span(style="color:red", "Error found at: Carbon C29 Error code: too few bonds."), tags$br(),
        "Describes the atom's element (Carbon), the atom in question (C29), and what the issue that was
        found (too few bonds). A list of the error codes and a brief description of their meanings can
        be found in the Error Code tab."
      ),
      
      
      br(),
      h4("5. What happens if I have multiple lipids with the same residue name and residue sequence number?"),
      p(
        "It will depend on what other features there are in these lipids. If multiple complete lipid 
        structures have the same residue name and sequence number, it is possible that no errors will
        be found and apart from some visualization errors and a gap in the adjacency matrices, the 
        program will work as normal. However, if these grouping result in lipid residues being split 
        over two or more residue IDs, for example, a glucose residue on a glucosylceramide saved 
        separately from the ceramide, this would cause the structure to split, and thus errors, such as
        a not bonded or not enough bonds error, to occur. If such an error occurs, the user is 
        encouraged to examine the lipid(s) in question using the visualization features, and see if 
        this is an area for concern."
      ),
      
      br(),
      h4("6. My lipid loaded, however there were no bonds in the visualization, but also no errors. What is happening?"),
      p(
        "It appears as though a lipid with more than 500 atoms may cause some issues in the 
        visualization."
      ),
      

      br(),
      h4("7. My membrane loaded, however when I looked at the Lipid tab, the program crashed."),
      p(
        "Please ", tags$a("contact us", href = "mailto: insilicobiology.ca@gmail.com"), "for 
        assistance with this issue."
      ),
      
      br(),
      h4("8. I have a non-hydrogen atom around my cis bond, why does this bond not show up as cis?"),
      p(
        "As of version 1.0, CoMLiSI only uses the carbon chain, and the hydrogens bonded to the 
        carbon-carbon double bond to determine cis/trans isomeration. Therefore, if your structure 
        includes elements that are not hydrogen, CoMLiSI will not recognize it as a bond capable of 
        being in cis or trans."
        
        
        
        # FAQ – I have a non-hydrogen around my cis bond, why does this bond not show up as cis?
        #-	For a cis/trans bond assignment, the bond needs substituents of equal ‘weight’/value/whatever the term is (ref).
        #   If you have one hydrogen and one other non-hydrogen/non-carbon atom, cis/trans is not the correct assignment, and 
        #   should instead be E/Z. CoMLiSI does not currently calculate/identify E/Z notation.
        
        
#        If a carbon-carbon double bond is detected (Figure 6A), CoMLiSI determines the cis or trans configuration of this bond, by performing three checks. 
#        First, as of version 1.0, CoMLiSI only identifies cis or trans configuration of hydrogens on a carbon-carbon double bond, and since the two constituents 
#        on each carbon have to be different [38], CoMLiSI examines the atoms bonded to each carbon, counting the number of hydrogens. CoMLiSI will only move to 
#        the next step if there is a single hydrogen on each carbon. If there are more than one hydrogens, or no hydrogens, CoMLiSI will check the next carbon-carbon
#        double bond. Second, CoMLiSI calculates the distance between these two hydrogens. Due to the structure of the bond, trans bonds have a longer distance 
#        between the hydrogens, and thus CoMLiSI assigns cis or trans configuration first based on this distance (Figure 6B – calculating double bonds). Finally, 
#        CoMLiSI calculates the dihedral (torsion) angle between the carbon chains (CCCC) and the hydrogen-carbon-carbon-hydrogen (HCCH) chain (Figure 6C – torsion angles).
#        The dihedral (torsion) angle (φ) between the four atoms A, B, C, and D, with the double bond between atoms B and C, was defined by: 
        
        
        #). If multiple lipid residues have the same residue name and sequence number, CoMLiSI will group these as a single lipid; 
        #   conversely, if one lipid is split into multiple residue names and sequence numbers, CoMLiSI will process these as multiple 
        #   lipids. In both instances, errors can be artificially induced in the structural feature calculations, so it is essential that
        #   all lipid residues have a unique residue name and sequence number. Once the lipid residues are parsed, CoMLiSI moves to the
        #   next step. – troubleshooting section on website
        
      ),
      
      br(),
      h4("9. On the Lipid tab, when I change lipids from the drop down menu, the visualization is blank."),
      p(
        "Sometimes the visualization component of the software does not update automatically. Try 
        resizing the window, or hiding (or re-showing) the side bar. This should reset the visual.
        If it does not, please ", tags$a("contact us.", href = "mailto: insilicobiology.ca@gmail.com")
      )
      
    ),
    width = 12
  )
}
