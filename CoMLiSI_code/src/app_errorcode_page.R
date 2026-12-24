# 2025-08-07 - update with the newest stuff from the HTML page and paper.
# 2026-12-18 - update: matching the error codes with what's in the paper/program

generateErrorCodePage <- function() {
  box(
    column(
      12,
      h1("Error codes"),
      p(
        "One of the features of CoMLiSI is structural error checking. This feature automatically scans the
        lipid structure, and identifies if there are any discrepancies from the expected geometry. These
        discrepancies are defined as bond lengths or dihedral angles outside of the expected range, 
        atoms with a bond order that is too high or too low, or an element that CoMLiSI does not recognize
        within the structural file."
      ),
      p(
        "In the 'Membrane' tab, CoMLiSI will display which lipid residues have detected errors in the 
        NGLVieweR window, in the scatter plot view, and the number and names of lipid with errors detected
        will be identified in the summary section. The 'Lipid' tab displays the location of the error(s) 
        within the individual lipid structure in the NGLVieweR window, as well as give a brief code 
        description of the error. The error codes are formatted like this: ", 
        tags$br(),
        tags$span(style="color:red", "Error found at: Carbon C29 Error code: too few bonds."), tags$br(),
        "This code first indicates the atom where the error was detected (Carbon C29 in the structure), 
        and a brief description of what the issue that was detected was (too few bonds).",
      ),
      p(
        "Below is a list of the error codes with a brief explanation as to what they indicate:",
        tags$ul(
          tags$li("Common Errors"),
            tags$ul(
              tags$li("'Too many bonds detected' - Atom detected to have more bonds than expected:
                      Hydrogen > 1 bond. Nitrogen > 4 bonds. Oxygen > 2 bonds. Phosphorus > 5 bonds.
                      Carbon > 4 bonds without a positive charge."),
              tags$li("'Not bonded' - Atom was detected as having no bonds."),
              tags$li("'Too few bonds detected' - Atom detected to have fewer bonds than expected:
                      Nitrogen < 2. Oxygen < 2 with no double or resonance bonds. Phosphorus ≤ 3, bond
                      order < 5. Carbon < 3 bonds"),
            ),
          
          tags$li("Hydrogen specific errors"),
            tags$ul(
              tags$li("'Double or resonance bond which should not occur' - Hydrogen detected to have
                      a double bond or a resonance bond."),
            ),
          
          tags$li("Oxygen specific errors"),
            tags$ul(
              tags$li("'Bond order discrepancy - missing double bond' - Oxygen missing a double bond."),
              tags$li("'Bond order discrepancy - bond order too high' - Oxygen detected to have a bond 
                     order greater than 2, check structure"),
            ),
          
          tags$li("Carbon specific errors"),
            tags$ul(
              tags$li("'Double bond with too many hydrogens detected' - Carbon detected to have a double 
                     bond and more than 1 hydrgen."),
              tags$li("'Dihedral angle discrepancy: CCCC (XX) != HCCH (YY)' - Dihedral angles for the carbon
                     chain and the hydrogens do not match."),
              tags$li("'Dihedral angle discrepancy: trans bond detected but CCCC != ap' - Carbon-carbon 
                     double bond predicted to be a trans bond, but dihedral angle does not match."),
              tags$li("'Dihedral angle discrepancy: cis bond detected but CCCC != sp' - Carbon-carbon double
                     bond predicted to be a cis bond, but the dihedral angle does not match"),
              tags$li("'Dihedral angle calculation failed. Carbon (XXXX) had 2 double bonds with bond 
                     order (YYYY) - Carbon in double bond has another double bond. Cannot calculate 
                     dihedral angle."),
            ),
          
          tags$li("Unknown Element errors"),
            tags$ul(
              tags$li("'Unrecognized element: no element or name detected. Please check file, element set
                      to XX.' - Element was missing, or undefined, in the structure file."),
              tags$li("'Unrecognized element: {ZZ}. Please check file. Element set to Placeholder.' 
              - Element that was defined in the structure file is not recognized by CoMLiSI.")
            ),
          
        )
      ),
    ),
    width = 12
  )
}