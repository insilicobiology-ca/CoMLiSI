<!-- GitHub Data Readme.md -->

<!-- modified the Best Readme Template, found at: https://github.com/othneildrew/Best-README-Template -->
<a id="readme-top"></a>

<!-- shields -->
<!-- 
	any shields go here. I don't think the data readme needs any, but that can be adjusted in the future.
-->

<!-- PROJECT LOGO -->

<br />
<div align="center">
  <a href="https://github.com/github_username/repo_name">
    <img src="images/logo.png" alt="Logo" width="80" height="80">
  </a>

<h3 align="center">CoMLiSI: Computational Membrane Lipid Structure Inspector</h3>

  <p align="center">
    A tool to verify lipid structures in membrane simulations
    <br />
    <a href="https://github.com/insilicobiology-ca/CoMLiSI"><strong>Explore the docs »</strong></a>
    <br />
    <br />
    <a href="https://www.insilicobiology.ca/shiny/CoMLiSI/">Access Web App</a>
    &middot;
    <a href="https://github.com/insilicobiology-ca/CoMLiSI/issues/new?labels=bug&template=bug-report---.md">Report a Bug</a>
    &middot;
    <a href="https://github.com/insilicobiology-ca/CoMLiSI/issues/new?labels=enhancement&template=feature-request---.md">Request a Feature</a>
  </p>
</div>

<!-- TABLE OF CONTENTS -->
<details>
  <summary>Table of Contents</summary>
  <ol>
    <li>
      <a href="#about-comlisi">About CoMLiSI</a>
      <ul>
        <li><a href="#built-with">Built With</a></li>
      </ul>
    </li>
    <li><a href="#key-features">Key Features</a></li>
    
    <li>
      <a href="#getting-started">Getting Started</a>
      <ul>
        <li><a href="#prerequisites">Prerequisites</a></li>
        <li><a href="#installation">Installation</a></li>
      </ul>
    </li>
    <li><a href="#usage">Usage</a></li>
    <li><a href="#example-data">Example Data</a></li>
    <li><a href="#roadmap">Roadmap</a></li>
    <li><a href="#contributing">Contributing</a></li>
    <li><a href="#license">License</a></li>
    <li><a href="#contact">Contact</a></li>
    <li><a href="#acknowledgments">Acknowledgments</a></li>
  </ol>
</details>

<!-- DATA DESCRIPTION -->

# Experimental Data

Welcome to the experimental data repository. Herein lies a collection of datasets and code used to:
1. Demonstrate the use of CoMLiSI
2. Provide the raw data that generated the figures (or tables).
3. ????
4. profit

The PDB files that were not generated for this program (i.e., were gathered from other databases) will have links to them specified here. PDB files that were generated for this project, either through use of programs like CHARMM-GUI, or drawn in Avogadro, will be made available here.

## Data for use
Test datasets to demonstrate the use of CoMLiSI.



## Data for Figures
Each of the figures generated from data using PDB files has a folder containing the materials required to generate the figure.

- Figure 3
- Figure 5
- Figure 6
- Figure 7
- Figure 8
- Figure S2
- Figure S3
- Figure S4


"P:\CoMLiSI\For Submission\Data\PDBSummary_membrane_PMm_2026-12-21"




## Data for Tables
Each of the tables with XXXX has a folder containing the materials required for the table.


S2_Table.docx
S3_Table.docx
S4_Table.docx
S5_Table.docx

## Other Data
Any other datasets go here


Maximum Lipid Size

Variety of Lipids - big lipids membrane





Data files Readme


Sample datasets given with CoMLiSI:



How were the LMSD structures drawn - similar/modified from S5 methods
In short: LMSD, found the structures to test, downloaded the SDF files from LMSD. this automatically generated a 3rd dimension.

Ran with UFF for structural optimize.

Imported into Avogadro, UFF force field.


## Variety of Lipids
 - data for the "varieyt of lipid" test. 
 Contains the 


markdown
# Dataset Title

Short 1–2 sentence summary of what this dataset covers and why it exists.

- **Version / DOI:** v1.0 (YYYY-MM-DD)
- **Contacts:** Name (role, affiliation, email/ORCID)
- **License:** CC-BY-4.0 (or internal/restricted terms)
- **Source / Citation:** Primary paper, repo, or external dataset reference

## Files
- `raw/observations.csv` — Unedited exports from source (YYYY-MM-DD).
- `processed/features.parquet` — Cleaned, deduplicated table used for modeling.

## Collection & Processing
- **Collection window & scope:** Dates, sites/systems, sample count.
- **Transformations:** Filtering rules, normalization, train/val/test split logic.
- **Environment:** Key tools/versions (e.g., Python, Conda/R env).

## Data Dictionary (`processed/features.parquet`)

| Column | Type | Units / Values | Description | Missing Code |
| :--- | :--- | :--- | :--- | :--- |
| `sample_id` | string | — | Unique record identifier | None |
| `score` | float | unitless | Normalized output score | `NaN` |

---


<!-- ABOUT CoMLiSI -->
## About CoMLiSI
## Key Features
## CoMLiSI Recent Updates

Any updates to CoMLiSI will be listed here. Stay tuned!




<!-- GETTING STARTED -->
## Getting Started

CoMLiSI can be freely accessed on our [live app][CoMLiSI-url], or can be downloaded and installed locally.

To get CoMLiSI setup locally, follow these steps:


### Prerequisites

CoMLiSI requires prior installation of:
- a Conda distribution with access to the conda-forge channel
- R
- Python 3.12

### Installation

1. Clone the repo
  ```sh
  git clone https://github.com/insilicobiology-ca/CoMLiSI.git
  ```
  or via the web URL.
  
2. Install the Conda environment
  ```bash
  conda create --file comlisi_environment.yml --name comlisi_env
  ```
3. Enter your Conda environment path in the R Shiny app

In the files app.R and LipitTab_functions.R, find the lines (should be approximately lines 71, 72 in app.R, and lines 3,4 in LipidTab_functions.R):
   
   ```R
   Sys.setenv(RETICULATE_PYTHON...
   use_condaenv(...
   ```
and add the path to your conda environment.
For windows, it might be in your AppData, similar to:

   ```R
   Sys.setenv(RETICULATE_PYTHON = "C:/Users/<USERNAME>/AppData/Local/anaconda3/envs/comlisi_env/python.exe")
   use_condaenv("C:/Users/<USERNAME>/AppData/Local/anaconda3/envs/comlisi_env/python.exe")
   ```

4. Install required R libraries

in R, run the following code:

  ```R
  packages <- c("bsicons", "bslib", "DT", "ggplot2", "gridExtra", "NGLVieweR", "plotly", "plyr", "reticulate", "rjson", "shiny", "shinydashboard", "stringr", "waiter", "zip")
  missing_packages <- packages[!(packages %in% installed.packages()[, "Package"])]

  if (length(missing_packages) > 0) {
    install.packages(missing_packages)
  }
  ```

<p align="right">(<a href="#readme-top">back to top</a>)</p>


### Built With

CoMLiSI was built as a web application with an RShiny front end, and a Python back end. 

The following packages were used in the construction and running of the program:

**Frontend & Interactive Visualization (R)**
* [R](https://r-project.org)
* [Shiny](https://posit.co)
* [shinydashboard](https://rstudio.github.io/shinydashboard/)
* [bslib](https://rstudio.github.io/bslib/)
* [NGLVieweR](https://github.com/nvelden/NGLVieweR)
* [Plotly](https://plotly.com)
* [plyr](https://cran.rstudio.com)
* [ggplot2](https://tidyverse.org)
* [gridExtra](https://cran.rstudio.com)
* [DT](https://rstudio.github.io/DT/)
* [reticulate](https://rstudio.github.io/reticulate/)

**Backend & Structural Analysis (Python)**
* [Python](https://python.org)
* [Biopython](https://biopython.org)
* [MDAnalysis](https://mdanalysis.org)


<p align="right">(<a href="#readme-top">back to top</a>)</p>

<!-- USAGE EXAMPLES -->
## Usage

Coming Soon.

<!-- 
Use this space to show useful examples of how a project can be used. Additional screenshots, code examples and demos work well in this space. You may also link to more resources.

_For more examples, please refer to the [Documentation](https://example.com)_
-->
<p align="right">(<a href="#readme-top">back to top</a>)</p>




<!-- EXAMPLE DATA -->
## Example Data

Example datasets, ranging from an individual lipid, to a membrane system containing a protein, balancing ions and water molecules, are available at [`example_data/`](example_data).

Please see the [Data Readme](example_data_readme.md) for details.





<!-- CONTRIBUTING -->
## Contributing

If you have a suggestion to improve CoMLiSI, please fork the repo and create a pull request. You can also open an issue with the tag "enhancement".

Thank you very much for any and all input!

1. Fork the Project
2. Create your Feature Branch (`git checkout -b feature/AmazingFeature`)
3. Commit your Changes (`git commit -m 'Add some AmazingFeature'`)
4. Push to the Branch (`git push origin feature/AmazingFeature`)
5. Open a Pull Request

<p align="right">(<a href="#readme-top">back to top</a>)</p>

### Top contributors:

<a href="https://github.com/insilicobiology-ca/CoMLiSI/graphs/contributors">
  <img src="https://contrib.rocks/image?repo=insilicobiology-ca/CoMLiSI" alt="contrib.rocks image" />
</a>




<!-- ROADMAP -->
## Roadmap

Future updates will be posted here.

<!-- - [ ] Upload example data
- [ ] Feature 2
- [ ] Feature 3
    - [ ] Nested Feature -->

See the [open issues](https://github.com/insilicobiology-ca/CoMLiSI/issues) for a full list of proposed features (and known issues).

<p align="right">(<a href="#readme-top">back to top</a>)</p>



<!-- CONTACT -->
## Contact

If you found a bug, please submit a bug report using <a href="https://github.com/insilicobiology-ca/CoMLiSI/issues/new?labels=bug&template=bug-report---.md">the bug report</a>.

For other inquiries, please <a href="insilicobiology.ca@gmail.com">email us</a>.


<p align="right">(<a href="#readme-top">back to top</a>)</p>



<!-- ACKNOWLEDGMENTS -->
<!-- ## Acknowledgments

* []()
* []()
* []()

<p align="right">(<a href="#readme-top">back to top</a>)</p> -->



<!-- CITE US -->
## Cite Us

If you use CoMLiSI in your work, please cite us:

McDowell GSV, Surenra A, Alkassir Q, Salem D, Cuperlovic-Culf M. XXXX


**Citation Coming Soon**



<!-- LICENSE -->
## License

CoMLiSI is distributed under the ***GNU General Public License v3***. See [`LICENSE.txt`](LICENSE.md) for more information.

<p align="right">(<a href="#readme-top">back to top</a>)</p>






---


<!-- ABOUT CoMLiSI -->
## About CoMLiSI

[![Product Name Screen Shot][product-screenshot]]

Computational Membrane Lipid Structure Inspector (CoMLiSI) is a tool capable of reading RCSB Protein Data Bank (PDB) and Gromacs (GRO) formatted files containing all-atom representations of lipid structures for molecular dynamics (MD) simulations, identifying structural features of these lipid structures, and highlighting any structural discrepancies within. The software is part of the In Silico Biology suite, and can be found at [InSilicoBiology/CoMLiSI](https://www.insilicobiology.ca/shiny/CoMLiSI/).

<p align="right">(<a href="#readme-top">back to top</a>)</p>


<!-- Key Features -->
## Key Features
- Feature one
- Feature two
- Feature three


<!-- COMLISI UPDATES -->
## CoMLiSI Recent Updates

Any updates to CoMLiSI will be listed here. Stay tuned!




<!-- GETTING STARTED -->
## Getting Started

CoMLiSI can be freely accessed on our [live app][CoMLiSI-url], or can be downloaded and installed locally.

To get CoMLiSI setup locally, follow these steps:


### Prerequisites

CoMLiSI requires prior installation of:
- a Conda distribution with access to the conda-forge channel
- R
- Python 3.12

### Installation

1. Clone the repo
  ```sh
  git clone https://github.com/insilicobiology-ca/CoMLiSI.git
  ```
  or via the web URL.
  
2. Install the Conda environment
  ```bash
  conda create --file comlisi_environment.yml --name comlisi_env
  ```
3. Enter your Conda environment path in the R Shiny app

In the files app.R and LipitTab_functions.R, find the lines (should be approximately lines 71, 72 in app.R, and lines 3,4 in LipidTab_functions.R):
   
   ```R
   Sys.setenv(RETICULATE_PYTHON...
   use_condaenv(...
   ```
and add the path to your conda environment.
For windows, it might be in your AppData, similar to:

   ```R
   Sys.setenv(RETICULATE_PYTHON = "C:/Users/<USERNAME>/AppData/Local/anaconda3/envs/comlisi_env/python.exe")
   use_condaenv("C:/Users/<USERNAME>/AppData/Local/anaconda3/envs/comlisi_env/python.exe")
   ```

4. Install required R libraries

in R, run the following code:

  ```R
  packages <- c("bsicons", "bslib", "DT", "ggplot2", "gridExtra", "NGLVieweR", "plotly", "plyr", "reticulate", "rjson", "shiny", "shinydashboard", "stringr", "waiter", "zip")
  missing_packages <- packages[!(packages %in% installed.packages()[, "Package"])]

  if (length(missing_packages) > 0) {
    install.packages(missing_packages)
  }
  ```

<p align="right">(<a href="#readme-top">back to top</a>)</p>


### Built With

CoMLiSI was built as a web application with an RShiny front end, and a Python back end. 

The following packages were used in the construction and running of the program:

**Frontend & Interactive Visualization (R)**
* [R](https://r-project.org)
* [Shiny](https://posit.co)
* [shinydashboard](https://rstudio.github.io/shinydashboard/)
* [bslib](https://rstudio.github.io/bslib/)
* [NGLVieweR](https://github.com/nvelden/NGLVieweR)
* [Plotly](https://plotly.com)
* [plyr](https://cran.rstudio.com)
* [ggplot2](https://tidyverse.org)
* [gridExtra](https://cran.rstudio.com)
* [DT](https://rstudio.github.io/DT/)
* [reticulate](https://rstudio.github.io/reticulate/)

**Backend & Structural Analysis (Python)**
* [Python](https://python.org)
* [Biopython](https://biopython.org)
* [MDAnalysis](https://mdanalysis.org)


<p align="right">(<a href="#readme-top">back to top</a>)</p>

<!-- USAGE EXAMPLES -->
## Usage

Coming Soon.

<!-- 
Use this space to show useful examples of how a project can be used. Additional screenshots, code examples and demos work well in this space. You may also link to more resources.

_For more examples, please refer to the [Documentation](https://example.com)_
-->
<p align="right">(<a href="#readme-top">back to top</a>)</p>




<!-- EXAMPLE DATA -->
## Example Data

Example datasets, ranging from an individual lipid, to a membrane system containing a protein, balancing ions and water molecules, are available at [`example_data/`](example_data).

Please see the [Data Readme](example_data_readme.md) for details.





<!-- CONTRIBUTING -->
## Contributing

If you have a suggestion to improve CoMLiSI, please fork the repo and create a pull request. You can also open an issue with the tag "enhancement".

Thank you very much for any and all input!

1. Fork the Project
2. Create your Feature Branch (`git checkout -b feature/AmazingFeature`)
3. Commit your Changes (`git commit -m 'Add some AmazingFeature'`)
4. Push to the Branch (`git push origin feature/AmazingFeature`)
5. Open a Pull Request

<p align="right">(<a href="#readme-top">back to top</a>)</p>

### Top contributors:

<a href="https://github.com/insilicobiology-ca/CoMLiSI/graphs/contributors">
  <img src="https://contrib.rocks/image?repo=insilicobiology-ca/CoMLiSI" alt="contrib.rocks image" />
</a>




<!-- ROADMAP -->
## Roadmap

Future updates will be posted here.

<!-- - [ ] Upload example data
- [ ] Feature 2
- [ ] Feature 3
    - [ ] Nested Feature -->

See the [open issues](https://github.com/insilicobiology-ca/CoMLiSI/issues) for a full list of proposed features (and known issues).

<p align="right">(<a href="#readme-top">back to top</a>)</p>



<!-- CONTACT -->
## Contact

If you found a bug, please submit a bug report using <a href="https://github.com/insilicobiology-ca/CoMLiSI/issues/new?labels=bug&template=bug-report---.md">the bug report</a>.

For other inquiries, please <a href="insilicobiology.ca@gmail.com">email us</a>.


<p align="right">(<a href="#readme-top">back to top</a>)</p>



<!-- ACKNOWLEDGMENTS -->
<!-- ## Acknowledgments

* []()
* []()
* []()

<p align="right">(<a href="#readme-top">back to top</a>)</p> -->



<!-- CITE US -->
## Cite Us

If you use CoMLiSI in your work, please cite us:

McDowell GSV, Surenra A, Alkassir Q, Salem D, Cuperlovic-Culf M. XXXX


**Citation Coming Soon**



<!-- LICENSE -->
## License

CoMLiSI is distributed under the ***GNU General Public License v3***. See [`LICENSE.txt`](LICENSE.md) for more information.

<p align="right">(<a href="#readme-top">back to top</a>)</p>



# CoMLiSI



sidco_plus
Matlab code used for publication and complimet.ca/sidco+ site Provided files were used for all figures shown in the paper and provide methodology and code used for Monte Carlo simulation, calculation of all different types of correlations, p-values and CI (specifics provided in the associated publication). All code is written in Matlab and provided as is (with substantial comments and information). Names of files correspond to the figures in the manuscript. Code used for SIDCO+ site are also provided in full. Site uses compiled version of this code that is called through RShiny app.R, also provided on the site. To implement this application locally user can either run it directly from Matlab of use compiled version (with R2026 Run Time library for Windows or Linux). Code for all figures in the manuscript are provided in manuscript branch; Code for sidco+ is provided in application branch.




***


## Project status
Currently being developed/refined. In preparation for publication, thus some code fixing is 







[![DOI][DOI-shield]][DOI-URL]
[![Latest_Version][version-shield]]



https://github.com/insilicobiology-ca/CoMLiSI/edit/main/README.md


<!-- MARKDOWN LINKS & IMAGES -->
<!-- https://www.markdownguide.org/basic-syntax/#reference-style-links -->
[contributors-shield]: https://img.shields.io/github/contributors/insilicobiology-ca/CoMLiSI.svg?style=for-the-badge
[contributors-url]: https://github.com/insilicobiology-ca/CoMLiSI/graphs/contributors
[stars-shield]: https://img.shields.io/github/stars/insilicobiology-ca/CoMLiSI.svg?style=for-the-badge
[stars-url]: https://github.com/insilicobiology-ca/CoMLiSI/stargazers
[issues-shield]: https://img.shields.io/github/issues/insilicobiology-ca/CoMLiSI.svg?style=for-the-badge
[issues-url]: https://github.com/insilicobiology-ca/CoMLiSI/issues
[license-shield]: https://img.shields.io/github/license/insilicobiology-ca/CoMLiSI.svg?style=for-the-badge
[license-url]: https://github.com/insilicobiology-ca/CoMLiSI/blob/master/LICENSE.md
[CoMLiSI-shield]: https://img.shields.io/badge/Web_App-online-brightgreen?style=for-the-badge
[CoMLiSI-url]: https://www.insilicobiology.ca/shiny/CoMLiSI/
[status-shield]: https://img.shields.io/badge/Status-in_prep-blue?style=for-the-badge

[version-shield]: https://img.shields.io/badge/Version-1.0-blue?style=for-the-badge
[DOI-shield]: https://img.shields.io/badge/DOI-Coming_Soon-blue?style=for-the-badge
[DOI-URL]: XXXX






[product-screenshot]: images/screenshot.png
<!-- Shields.io badges. You can a comprehensive list with many more badges at: https://github.com/inttter/md-badges -->

[Next.js]: https://img.shields.io/badge/next.js-000000?style=for-the-badge&logo=nextdotjs&logoColor=white
[Next-url]: https://nextjs.org/

[React.js]: https://img.shields.io/badge/React-20232A?style=for-the-badge&logo=react&logoColor=61DAFB
[React-url]: https://reactjs.org/

[Vue.js]: https://img.shields.io/badge/Vue.js-35495E?style=for-the-badge&logo=vuedotjs&logoColor=4FC08D
[Vue-url]: https://vuejs.org/

[Angular.io]: https://img.shields.io/badge/Angular-DD0031?style=for-the-badge&logo=angular&logoColor=white
[Angular-url]: https://angular.io/

[Svelte.dev]: https://img.shields.io/badge/Svelte-4A4A55?style=for-the-badge&logo=svelte&logoColor=FF3E00
[Svelte-url]: https://svelte.dev/

[Laravel.com]: https://img.shields.io/badge/Laravel-FF2D20?style=for-the-badge&logo=laravel&logoColor=white
[Laravel-url]: https://laravel.com

[Bootstrap.com]: https://img.shields.io/badge/Bootstrap-563D7C?style=for-the-badge&logo=bootstrap&logoColor=white
[Bootstrap-url]: https://getbootstrap.com

[JQuery.com]: https://img.shields.io/badge/jQuery-0769AD?style=for-the-badge&logo=jquery&logoColor=white
[JQuery-url]: https://jquery.com 







---

<!-- Badges -->

[![Docker Pulls](https://img.shields.io/docker/pulls/pavlopouloslab/arena3dweb.svg)](https://hub.docker.com/r/pavlopouloslab/arena3dweb)
[![Live Demo](https://img.shields.io/badge/demo-online-brightgreen)](https://www.arena3d.org)
[![GitHub Repo](https://img.shields.io/badge/GitHub-PavlopoulosLab%2FArena3D-blue)](https://github.com/pavlopoulos-lab/arena3d)

# Arena3D

> Interactive 3D visualization of multilayered networks.

---

## 📖 Table of Contents

1. [Overview](#-overview)
2. [What's New in Arena3D 3.0](#-whats-new-in-arena3d-30)
3. [Key Features](#-key-features)
4. [Getting Started](#-getting-started)
   - [Online Demo](#online-demo)
   - [Local Installation](#local-installation)
5. [Example Data](#-example-data)
6. [Usage](#-usage)
7. [REST API](#-rest-api)
8. [Development & Testing](#-development--testing)
9. [Citing Arena3D](#-citing-arena3d)
10. [License](#-license)

---

## 📝 Overview

Arena3D is a web application for visualizing and analysing multilayered networks in 3D space. Each layer is a floor (square, disk, cube, sphere or fog cloud), nodes can appear in several layers, and intra- and inter-layer edges can carry weights, directions and multiple information channels.

It pairs a **FastAPI** backend (Python + python-igraph and leidenalg for layouts, clustering, alignment and topology) with a **Vite / TypeScript / Three.js** frontend. It runs in any modern browser, on desktops, tablets and phones.

---

## ✨ What's New in Arena3D 3.0

Arena3D 3.0 is a full rewrite of Arena3D<sup>web</sup> (R/Shiny) and adds:

- **Cross-layer alignment**: lay out several layers at once so copies of a node line up (_coupled_), or trade alignment against each layer's own structure (_soft_, _anchor to a reference layer_, _chain_). Every multi-layer layout reports a misalignment score.
- **NORMA-2.0 group layouts**: virtual node, group gravity and super-node layouts on clusters, annotations or the layers themselves, with a local layout inside each group.
- **3D layers and 3D networks**: floors as squares or disks; layers as cubes, spheres or fog clouds with 3D layouts inside, each with its own colour and opacity; a _Single network_ mode (top bar) that treats the data as one graph.
- **Edge bundling**: force-directed bundling of intra- and inter-layer edges, each with its own strength, or of the whole graph in Single network mode, to untangle dense views.
- **Weighted and multi-channel layouts**: edge weights and per-channel weights drive force-directed layouts.
- **Multilayer analytics**: multiplex degree, participation coefficient, multilayer PageRank, multiplex Leiden clustering, layer similarity heatmaps with UpSet plots, and network statistics (density, components, diameter, path length, clustering, assortativity, degree distribution), on an undirected, directed or multi-edged graph; every report in sortable tables.
- **Live database import**: a Database Importers panel with one expandable, colour-coded card per source, as in NORMA — STRING (evidence types as channels), Reactome pathways and Gene Ontology terms as layers, IntAct, OmniPath, NDEx and a STRING · IntAct · OmniPath comparison; a fetched network can replace the loaded one, join it as new layers with copies of a node linked across layers, or load as a single 3D network.
- **Export and hand-offs**: an Export panel with high-resolution PNG, SVG, GLB (3D) and WebM video; Cytoscape (_Send to Cytoscape_ through cyREST, CX2, Cytoscape.js JSON, SIF + tables), GraphML, MuxViz and sessions; chord diagrams, adjacency heatmaps, Sankey diagrams (SVG, SankeyMATIC, Plotly) and Circos input files; one click to an interactive heatmap in the Vega editor, the network in Gephi Lite (hosted by `/api/share`), the proteins on STRING, the gene lists of the layers in [Flame](https://flame.pavlopouloslab.info) for functional enrichment, or [NORMA](https://normaviz.org) with each layer as an annotation group.
- **Exploration**: a Find panel for nodes and edges (exact, contains, prefix, suffix, regular expression; edges by either end, source, target, both or channel) with camera focus; unlimited zoom with a double-click to fit the network; neighbourhood expansion; shortest paths across layers; weight-threshold filtering.
- **Groups, the NORMA way**: a group list with colours, counts, per-group hulls and selection; NORMA-format group files; pie-chart nodes, convex hulls or fog clouds; a super-node view; group overlap tables; STRING functional enrichment of selected nodes.
- **Node values and a legend**: upload expression or score tables and colour nodes by any column; an on-canvas legend for layers, groups, metrics and values.
- **Rich styling and accessibility**: fourteen node shapes, per node or per layer; floors as solid planes, wireframes, grids, dotted grids or outlines; axes drawn as coordinate systems; palettes including Okabe–Ito and cividis; ten scene themes with contrasting container colours; a colour-blind-friendly mode and a colour-vision-deficiency preview; a Performance panel (resolution, detail, presets, live stats).
- **Phones and tablets**: touch gestures (orbit, pinch, pan, double-tap, long-press) and bottom-sheet panels.
- **Layout per network mode**: in Single network mode the Layout panel works the NORMA way (one graph, clustering, groups drawn as fog clouds or hulls); layer arrangements (parallel, zig-zag, star, cube, helix, sphere, grid, circle, chord diagram, stack, fan, by links); impossible layout/clustering combinations are disabled with a note; communities can be found as a step of their own and reused as annotations.
- **Several networks at once**: every load is kept in a list, switching restores each network as left, two networks can be compared; annotation sets per network; NORMA-style group statistics; label styles per layer.
- **Menus grouped by task, each with its own colour**: Home · File · Database Importers · View · Find · Layer selection · Layout · Edit · Analyze · Export · Help; the Export panel folds into cards and the Edit panels have titled sections; Help pages open with screenshots of their panels.

See [CHANGELOG.md](CHANGELOG.md) for full details.

---

## 🚀 Key Features

- **Multilayer integration**: load and combine network layers with cross-layer edges, from TSV files, standard formats, sessions or public databases.
- **3D interactivity**: translate, rotate and scale the scene or individual layers; arrange layers in parallel, helix, sphere, grid or by inter-layer links.
- **Layouts and clustering**: force-directed, circular, grid, tree and other layouts in 2D and 3D, per layer, across layers or aligned; Louvain, Walktrap, fast greedy, label propagation and Leiden clustering.
- **Styling**: colour by layer, cluster, annotation, degree or any metric; shape, size and edge-width controls; themes.
- **Graph support**: weighted/unweighted, directed/undirected, multi-channel graphs; up to 10,000 edges online, more locally.
- **Undo/redo**: every scene change can be undone.
- **Sessions**: save and reload complete scenes as JSON.

---

## 🛠 Getting Started

### Online Demo

Access the live app at: [https://www.arena3d.org](https://www.arena3d.org)

### Local Installation

#### Docker (Recommended)

```bash
git clone https://github.com/pavlopoulos-lab/arena3d.git
cd Arena3D
docker compose up -d --build   # single production image (nginx + Uvicorn), http://localhost:8080
```

For local development instead (separate backend + frontend containers with live-reload):

```bash
docker compose -f docker-compose.dev.yml up   # builds + runs backend (8000) and frontend (5173)
```

#### From Source

**Backend** (Python, managed with [`uv`](https://docs.astral.sh/uv/)):

```bash
cd backend
uv sync
uv run uvicorn app.main:app --reload   # http://localhost:8000
```

**Frontend** (Node + npm):

```bash
cd frontend
npm install
npm run dev                            # http://localhost:5173 (/api proxied to :8000)
```

---

## 📂 Example Data

Bundled networks in [`frontend/public/data/`](frontend/public/data) (also listed under Help → Examples):

| File                    | Content                                                                |
| ----------------------- | ---------------------------------------------------------------------- |
| `figure2A_data.tsv`     | Four-layer weighted network (the **Load Example** button)              |
| `covid19_data.tsv`      | SARS-CoV-2 host–virus interactions with drugs, processes and complexes |
| `GPCRs_data.tsv`        | GPCRs, G proteins, GRKs and effectors                                  |
| `aspirin_3channels.tsv` | Drug–protein network with three weighted channels                      |
| `prego.tsv`             | PREGO organism–environment–process associations                        |
| `edgelist_2columns.tsv` | Minimal two-column edge list (one layer)                               |

Node and edge attribute files and saved sessions (`*_export.json`) sit next to them.

---

## 💻 Usage

1. **Load** a network: File → upload a file or open a session; Database Importers → import from STRING, IntAct, OmniPath or NDEx; or pick an example on the Home page.
2. **Lay out** the layers: Layout → choose the layers, an algorithm and what to apply it to (per layer, across layers, selected nodes, aligned), then optionally alignment or a group layout. Edge bundling is under Edit → Edges.
3. **Explore**: search nodes, expand neighbourhoods, find shortest paths, filter by weight.
4. **Analyse**: Analyze → node metrics, network statistics, layer comparison, enrichment.
5. **Style**: Edit → nodes, edges, layers and palettes; switch on the colour-blind-friendly mode.
6. **Export**: session JSON, GraphML, CX2, MuxViz, SVG, GLB, PNG, video, or send to NORMA.

On touch screens, drag with one finger to orbit, pinch to zoom, drag with two fingers to pan, double-tap to select and long-press a node for its menu.

---

## 🔌 REST API

Every Arena3D server documents its API at `/api/docs` (OpenAPI at `/api/openapi.json`); no key is needed and cross-origin requests are allowed.

**Open a network from any tool** — `POST /api/open` takes a list of edges (or the text of an Arena3D TSV file), lays it out on the server and returns a link that opens it in Arena3D:

```bash
curl -X POST https://www.arena3d.org/api/open -H "Content-Type: application/json" \
  -d '{"edges": [{"source": "TP53", "target": "MDM2", "source_layer": "PPI"},
                 {"source": "TP53", "target": "BAX", "source_layer": "Regulation"},
                 {"source": "TP53", "target": "TP53", "source_layer": "PPI", "target_layer": "Regulation"}],
       "layout": "Fruchterman-Reingold"}'
```

Other endpoints:

| Endpoint                                                               | Purpose                                                             |
| ---------------------------------------------------------------------- | ------------------------------------------------------------------- |
| `POST /api/external`, `GET /api/external/{token}`                      | Hand off a complete session (positions, colours) and resolve a link |
| `POST /api/network`                                                    | Parse TSV, GraphML, GML, SIF or CX2 into nodes, edges and layers    |
| `POST /api/layout`                                                     | Layouts, clustering, cross-layer alignment and group layouts        |
| `POST /api/topology`, `/api/network-stats`, `/api/layer-similarity`    | Node metrics, network statistics, layer overlap                     |
| `POST /api/enrichment`                                                 | STRING functional enrichment                                        |
| `POST /api/import/string`, `/api/import/databases`, `/api/import/ndex` | Database import                                                     |
| `GET /api/config`                                                      | Server limits and defaults                                          |

Links returned by `/api/open` and `/api/external` are valid for one hour; set `ARENA_PUBLIC_URL` (e.g. `https://www.arena3d.org`) so they carry the public host.

--- | --- |
| `POST /api/layout` | Layouts, clustering, alignment and group layouts |
| `POST /api/network-stats` | Per-layer and whole-network statistics |
| `POST /api/layer-similarity` | Node and edge overlap between layers |
| `POST /api/enrichment` | STRING functional enrichment |
| `POST /api/import/string`, `/api/import/databases`, `/api/import/ndex` | Database import |

External applications can also open a network in Arena3D directly through the API.

---

## 🧪 Development & Testing

```bash
# backend
cd backend
uv run ruff check . && uv run mypy app && uv run pytest

# frontend
cd frontend
npm run lint && npx tsc --noEmit && npm test -- --run
npx playwright install chromium     # first time only
npm run test:e2e                    # desktop, phone and tablet projects
npm run help:shots                  # refresh the Help screenshots (frontend/public/images/help/ui)
```

See [AGENTS.md](AGENTS.md) for contribution conventions and [PLAN-ROADMAP.md](PLAN-ROADMAP.md) for the roadmap.

---

## 📚 Citing Arena3D

The following publications refer to Arena3D under its former name, Arena3Dweb.

- **Arena3D<sup>web</sup>: interactive 3D visualization of multilayered networks**  
  Karatzas E., Baltoumas F.A., Panayiotou N.A., Schneider R., Pavlopoulos G.A.  
  _Nucleic Acids Research_, 2021;49(W1):W36-W45.  
  doi: [10.1093/nar/gkab278](https://doi.org/10.1093/nar/gkab278)

- **Arena3D<sup>web</sup>: interactive 3D visualization of multilayered networks supporting multiple directional information channels, clustering analysis and application integration**  
  Kokoli M., Karatzas E., Baltoumas F.A., Schneider R., Pafilis E., Paragkamian S., Doncheva N.T., Jensen L.J., Pavlopoulos G.A.  
  _NAR Genomics and Bioinformatics_, 2023;5(2):lqad053.  
  doi: [10.1093/nargab/lqad053](https://doi.org/10.1093/nargab/lqad053)

---

## 📄 License

This project is released under the **GNU Affero General Public License v3.0**. See [LICENSE](LICENSE) for details.














---
# CoMLiSI

Computational Membrane Lipid Structure Inspector (CoMLiSI) is a tool capable of reading RCSB Protein Data Bank (PDB) and Gromacs (GRO) formatted files containing all-atom representations of lipid structures for molecular dynamics (MD) simulations, identifying structural features of these lipid structures, and highlighting any structural discrepancies within. The software is part of the In Silico Biology suite, and can be found at [InSilicoBiology/CoMLiSI](https://www.insilicobiology.ca/shiny/CoMLiSI/).





capable of reading RCSB Protein Data Bank (PDB) and Gromacs (GRO) formatted files containing all-atom representations of lipid structures, identifying structural features of these lipid structures, such as the presence and location of *cis* or *trans* bonds, or bonds with resonance structure, and highlighting any structural discrepancies

the bonding pattern, and displaying the characteristics and location of double bonds, and highlight any structural abnormalities, to the user.

The software is part of the Complimet Suite and can be found at [Complimet/CoMLiSI](https://www.complimet.ca/shiny/dev_site/CoMLiSI).





sidco_plus
Matlab code used for publication and complimet.ca/sidco+ site Provided files were used for all figures shown in the paper and provide methodology and code used for Monte Carlo simulation, calculation of all different types of correlations, p-values and CI (specifics provided in the associated publication). All code is written in Matlab and provided as is (with substantial comments and information). Names of files correspond to the figures in the manuscript. Code used for SIDCO+ site are also provided in full. Site uses compiled version of this code that is called through RShiny app.R, also provided on the site. To implement this application locally user can either run it directly from Matlab of use compiled version (with R2026 Run Time library for Windows or Linux). Code for all figures in the manuscript are provided in manuscript branch; Code for sidco+ is provided in application branch.




***

# Editing this README

## Suggestions for a good README

Every project is different, so consider which of these sections apply to yours. The sections used in the template are suggestions for most open source projects. Also keep in mind that while a README can be too long and detailed, too long is better than too short. If you think your README is too long, consider utilizing another form of documentation rather than cutting out information.

## Name
Choose a self-explaining name for your project.

## Description
Let people know what your project can do specifically. Provide context and add a link to any reference visitors might be unfamiliar with. A list of Features or a Background subsection can also be added here. If there are alternatives to your project, this is a good place to list differentiating factors.

## Badges
On some READMEs, you may see small images that convey metadata, such as whether or not all the tests are passing for the project. You can use Shields to add some to your README. Many services also have instructions for adding a badge.

## Visuals
Depending on what you are making, it can be a good idea to include screenshots or even a video (you'll frequently see GIFs rather than actual videos). Tools like ttygif can help, but check out Asciinema for a more sophisticated method.

## Installation
Within a particular ecosystem, there may be a common way of installing things, such as using Yarn, NuGet, or Homebrew. However, consider the possibility that whoever is reading your README is a novice and would like more guidance. Listing specific steps helps remove ambiguity and gets people to using your project as quickly as possible. If it only runs in a specific context like a particular programming language version or operating system or has dependencies that have to be installed manually, also add a Requirements subsection.

## Usage
Use examples liberally, and show the expected output if you can. It's helpful to have inline the smallest example of usage that you can demonstrate, while providing links to more sophisticated examples if they are too long to reasonably include in the README.

## Support
Tell people where they can go to for help. It can be any combination of an issue tracker, a chat room, an email address, etc.

## Roadmap
If you have ideas for releases in the future, it is a good idea to list them in the README.

## Contributing
State if you are open to contributions and what your requirements are for accepting them.

For people who want to make changes to your project, it's helpful to have some documentation on how to get started. Perhaps there is a script that they should run or some environment variables that they need to set. Make these steps explicit. These instructions could also be useful to your future self.

You can also document commands to lint the code or run tests. These steps help to ensure high code quality and reduce the likelihood that the changes inadvertently break something. Having instructions for running tests is especially helpful if it requires external setup, such as starting a Selenium server for testing in a browser.

## Authors and acknowledgment
Graeme SV McDowell, Anuradha Surendra, Qassim Alkassir, Danny Salem, Steffany AL Bennett, Miroslava Čuperlović-Culf

## License
For open source projects, say how it is licensed.

## Project status
Currently being developed/refined. In preparation for publication, thus some code fixing is 


If you have run out of energy or time for your project, put a note at the top of the README saying that development has slowed down or stopped completely. Someone may choose to fork your project or volunteer to step in as a maintainer or owner, allowing your project to keep going. You can also make an explicit request for maintainers.
