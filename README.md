# apex-bmp-climate-cbw
Code and data for study on agricultural best management practice (BMP) performance under climate change in the Chesapeake Bay Watershed. Total nitrogen, total phosphorus, and sediment removal efficiencies are evaluated under future climate scenarios (RCP 4.5 & 8.5) in the watershed, using [APEX](https://epicapex.tamu.edu) v1501 at field scale. The objective is to help inform the Chesapeake Bay Program's existing BMP accounting framework.

Deliverables:
- Technical Report (internal to [Chesapeake Bay Program](https://www.google.com/search?client=safari&rls=en&q=chesapeake+bay+program&ie=UTF-8&oe=UTF-8))
- Manuscript: in preparation for journal submission (link/DOI to be added on acceptance)

## TLDR

This repository contains the code behind the paper's results and figures, as well as geospatial inputs and climate data. It does **not** contain the full APEX input/output archive (raw scenario files across all region x BMP x crop x climate regime combinations) **nor** the post-processed datasets. Models and derived datasets can be found on Zenodo [link/DOI to be added on acceptance] A representative subset of raw APEX input/output files for one region/crop/BMP combination is included under 'data/example_apex_io/'.

## what's here?
1. **`data/climate/`** - contains climate inputs: baseline hydro-climate forcing with future delta change factor summary file.
2. **`data/geospatial/`** - contains geospatial data: land segments, watershed and physiographic region boundaries. 
3. **`scripts/scenario_build/`** - applies future climate to existing weather files, compiles discrete decadal climate runs into continuous 2021-2090 scenario files, grid-search parameter calibration, and the synthetic storm injection experiment.
4. **`scripts/extraction/`** - reads raw APEX output (SAD, ACY, DHY files) and builds the derived analysis datasets resolved at different temporal scales: annual, crop-cycle phase, and storm event.
5. **`scripts/post-processing/`** - statistical tests (Mann-Kendall, Theil-Sen, Spearman, bootstrap CIs) that produce statistical claims made in the text and SI as well as figure generation.
6. **`scripts/toolbox/`** - helper scripts to adjust spinup, perturb and process climate, configure input files, and run a Sobol sensitivity analysis.

## data conventions
 
A few rules are applied consistently across the extraction and analysis scripts:
 
- MA (manure incorporation) is differenced against a dedicated `ma-base` baseline; every other BMP uses the shared `base` baseline.
- Rows with a crop failure (`YLDG + YLDF == 0`) are dropped, both for the row itself and its matched baseline.
- CC (cover crop) scenario SAD files carry two rows per day (cash + cover crop) with identical field-level loads; these are deduplicated to one row per day before summing.
- CC is only run for corn, soy, and wheat.
- The journal article manuscript excludes alfalfa

## setup
 
```bash
pip install -r requirements.txt
```
 
Note: some early-stage scripts (`src/toolbox/`, `src/scenario_build/`) reference the raw APEX scenario file tree, which isn't included here (see above). Those scripts document the folder structure they expect via their configuration blocks at the top of each file; running them requires either the full archive (available by request) or adapting the paths to the example data.
 
## data availability
 
Scenario-building, data extraction, and post-processing code are available in this repository. Climate and geospatial data are also included. 

Derived datasets are archived at Zenodo: [DOI to be added at submission].

Raw APEX scenario input/output files (full region x BMP x crop x climate matrix) are available from the corresponding author upon request, and are to be delivered directly to the Chesapeake Bay Program as project stakeholder.
 
## citation

Citation information will be added on publication.
