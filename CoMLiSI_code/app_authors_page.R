generateAuthorPage <- function() {
  box(
    column(
      12,
      h3("Contact us"),
      p(a("insilicobiology.ca@gmail.com", href = "mailto: insilicobiology.ca@gmail.com")),
      br(),
      h3("Cite the use of CoMLiSI in a publication"),
      p("McDowell GSV, Surendra A, Alkassir Q, Salem D, Cuperlovic-Culf M. (20XX) Computational Membrane Lipid Structure Inspector (CoMLiSI): a tool to verify lipid structures in membrane simulations: XXXX"),
      
      br(),
      h3("Public Server"),
      p("ComLiSI: ", a("https://www.insilicobiology.ca/shiny/CoMLiSI/", href = "https://www.insilicobiology.ca/shiny/CoMLiSI/")),
      br(),
      h3("Software License"),
      p(
        "CoMLiSI is free software. You can redistribute it and/or modify it under the terms of the ",
        a("GNU General Public License", href = "https://www.gnu.org/licenses/", target = "_blank"),
        " v3 (or later versions) as published by the Free Software Foundation. 
      As per the GNU General Public License, CoMLiSI is distributed as a bioinformatic tool to assist 
      users WITHOUT ANY WARRANTY and without any implied warranty of MERCHANTABILITY or FITNESS FOR A 
      PARTICULAR PURPOSE. All limitations of warranty are indicated in the GNU General Public License."),
      br()
    ),
    width = 12
  )
}
