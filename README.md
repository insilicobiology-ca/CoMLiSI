<!-- GitHub CoMLiSI Readme.md -->

<!-- Using the Best Readme Template, found at: https://github.com/othneildrew/Best-README-Template -->
<a id="readme-top"></a>

<!-- PROJECT SHIELDS -->
<!--
*** Using markdown reference style links, similar to the template.
*** In theory this will help with readability.
*** As per the project shields, I'm not 100% sure what the best ones to use would be.
*** I think something like, license, DOI, latest version, open issues.
-->


[![Live App][CoMLiSI-shield]][CoMLiSI-url]
[![License][license-shield]][license-url]
[![DOI][DOI-shield]][DOI-URL]
![Latest_Version][version-shield]
[![Issues][issues-shield]][issues-url]
[![Contributors][contributors-shield]][contributors-url]
[![Stargazers][stars-shield]][stars-url]
![Status][status-shield]


<!-- PROJECT LOGO -->
<br />
<div align="center">
  <a href="https://github.com/insilicobiology-ca/CoMLiSI">
    <img src="images/small_logo.png" alt="Logo" width="300" height="300">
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
    <li><a href="#about-comlisi">About CoMLiSI</a></li>
    <li><a href="#key-features">Key Features</a></li>
    <li><a href="#comlisi-recent-updates">Recent Updates</a></li>
    <li><a href="#getting-started">Getting Started</a>
      <ul>
        <li><a href="#prerequisites">Prerequisites</a></li>
        <li><a href="#installation">Installation</a></li>
        <li><a href="#built-with">Built With</a></li>
      </ul>
    </li>
    <li><a href="usage">Usage</a></li>
    <li><a href="example-data">Example Data</a></li>
    <li><a href="contributing">Contributing</a></li>
    <li><a href="roadmap">Roadmap</a></li>
    <li><a href="contact">Contact Us</a></li>
    <li><a href="cite-us">Cite Us</a></li>
    <li><a href="license">License</a></li>    
  </ol>
</details>

---


<!-- ABOUT CoMLiSI -->
## About CoMLiSI

[![Product Name Screen Shot][product-screenshot]]

Computational Membrane Lipid Structure Inspector (CoMLiSI) is a tool capable of reading RCSB Protein Data Bank (PDB) and Gromacs (GRO) formatted files containing all-atom representations of lipid structures for molecular dynamics (MD) simulations, identifying structural features of these lipid structures, and highlighting any structural discrepancies within. The software is part of the In Silico Biology suite, and can be found at [InSilicoBiology/CoMLiSI](https://www.insilicobiology.ca/shiny/CoMLiSI/).

<p align="right">(<a href="#readme-top">back to top</a>)</p>


<!-- Key Features -->
## Key Features
- Analyzes .PDB and .GRO all atom structure files
- Determines structural features, including position and conformation of double bonds
- Finds inconsistencies in the structure as provided in the structure file.

<p align="right">(<a href="#readme-top">back to top</a>)</p>

<!-- COMLISI UPDATES -->
## CoMLiSI Recent Updates

Any updates to CoMLiSI will be listed here. Stay tuned!


<p align="right">(<a href="#readme-top">back to top</a>)</p>

<!-- GETTING STARTED -->
## Getting Started

CoMLiSI can be freely accessed on our [live app][CoMLiSI-url], or can be downloaded and installed locally.

To get CoMLiSI setup locally, follow these steps:

<p align="right">(<a href="#readme-top">back to top</a>)</p>

### Prerequisites

CoMLiSI requires prior installation of:
- a Conda distribution with access to the conda-forge channel
- R
- Python 3.12

<p align="right">(<a href="#readme-top">back to top</a>)</p>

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



<p align="right">(<a href="#readme-top">back to top</a>)</p>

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

<p align="right">(<a href="#readme-top">back to top</a>)</p>

<!-- LICENSE -->
## License

CoMLiSI is distributed under the ***GNU General Public License v3***. See [`LICENSE.txt`](LICENSE.md) for more information.

<p align="right">(<a href="#readme-top">back to top</a>)</p>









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



[![Product Name Screen Shot][product-screenshot]][small-logo]

[small-logo]: images/small_logo.png
[product-screenshot]: images/screenshot.png

<!-- Shields.io badges. You can a comprehensive list with many more badges at: https://github.com/inttter/md-badges -->
[![Python](https://img.shields.io/badge/Python-3776AB?logo=python&logoColor=fff)](#)
[![R](https://img.shields.io/badge/R-%23276DC3.svg?logo=r&logoColor=white)](#)
[![No AI](https://custom-icon-badges.demolab.com/badge/No%20AI-2f2f2f?logo=non-ai&logoColor=white)](#)
[![GPLv3](https://img.shields.io/badge/GPLv3-FFFFFF)](#)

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


