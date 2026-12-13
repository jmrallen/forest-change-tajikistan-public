<p align="center">
  <img src="images/banner.jpg" width="6540" alt="Project Logo">
</p>

# Land Tenure and Management Modify the Effect of Armed Conflict on Forests: Evidence from Central Asia

## Description 
This is the code repository for the manuscript *Land Tenure and Management Modify the Effect of Armed Conflict on Forest Cover: Evidence from Central Asia* (in writing).

## Setup
This implementation uses R 4.6.0, and Python 3.11.10. 
We use tools from the NASA Ames Stereo Pipeline (ASP) (3.6.0-alpha) and GDAL (3.12.0).
We use the geemap library (0.35.0) and the Earth Engine Python API (1.2.0) for processing imagery in the cloud.

R package versions are pinned via [renv](https://rstudio.github.io/renv/) (renv.lock at the repo root), so `renv::restore()` reproduces the exact package versions used for the paper instead of whatever is currently on CRAN.

## Quick-start
These steps run the empirical analysis pipeline (analysis.Rmd) on the pre-processed panel dataset shipped in this repo (./assets/panel.rds), without needing the private tenure data or the raw KH-9 derived assets (see Data Availability).

1) Clone the repository
```bash
git clone https://github.com/jmrallen/forest-change-tajikistan-public.git
cd forest-change-tajikistan
```

2) Restore the pinned R package versions (installs renv itself if needed)
```bash
Rscript -e 'if (!requireNamespace("renv", quietly = TRUE)) install.packages("renv"); renv::restore(prompt = FALSE)'
```
This reads renv.lock and installs every package (including synthdid, which is GitHub-only) at the exact version used for the paper.

3) Set `eval_gate` to `FALSE` so the pipeline skips the sections that build the panel from private/raw data, and instead reads it directly from ./assets/panel.rds
```bash
sed -i 's/eval_gate <- TRUE/eval_gate <- FALSE/' scripts/analysis.Rmd
```
(On Windows PowerShell: `(Get-Content scripts/analysis.Rmd) -replace 'eval_gate <- TRUE', 'eval_gate <- FALSE' | Set-Content scripts/analysis.Rmd`)

4) Render the notebook from the command line
```bash
Rscript -e "rmarkdown::render('scripts/analysis.Rmd')"
```
This produces scripts/analysis.html with the full set of results reported in the paper that do not depend on the restricted data.

## Structure
The code in this repository can be divided into three parts: **(1)** raw KH-9 HEXAGON orthorectification, **(2)** forest cover classification in KH-9 orthophotos, and **(3)** empirical analysis of conflict's impact on forest cover. Each part corresponds to a portion of the methods described in the paper. Code for the orthorectification is stored in ./stereo/, while the code for classification and analysis is stored under ./scripts/.

Work involving KH-9 imagery is very computationally expensive. All together, KH-9 imagery and derived features take up 5.55 TB of storage space. Segmentation was run on a Digital Research Alliance of Canada compute cluster, and will likely be very slow to run on a personal machine. For these reasons, we have made the main replication entry-point the empirical analysis pipeline in analysis.Rmd. We provide users with the pre-processed panel dataset (./assets/panel.rds), that will allow the pipeline to run without the need to re-run the orthorectification or classification stages.  

For replicating the creation of KH-9 camera models, the code in ./stereo/ can be modified using the _--tr_ argument to mapproject raw images at a 1 m ground resolution. Full resolution raw images can be downloaded from the USGS Earth Explorer website, using the metadata contained in /tables/hexagon_metadata.tex. To skip re-modelling the cameras, you can use the cameras available in ./stereo/cameras/. All mapprojected orthophotos that we use as inputs for classification are available as EarthEngine assets, and viewable [here](https://ee-jeremyallen248.projects.earthengine.app/view/forest-change-tajikistan).

For replicating the classification of forest cover, we provide the data containing our labeled land cover points and associated features (./assets/extracted_point.rds). This will allow you to train and evaluate the random forest model without needing to re-generate the underlying features. We provide a sample portion of the segmented features in the Zenodo repository (./zenodo/assets/KH9/classification_tiles/ishkashim_sample.tif) that can be used to validate the predicted outputs from the model.

## Data Availability
The tenure data collected from the field survey is sensitive, and in order to maintain respondent anonymity we are keeping the _leskhoz_ polygons as well as the governance coding strictly private. This is in line with the ethics application approved for this project (ID H25-00810) by The University of British Columbia's Behavioural Research Ethics Board (BREB). As a result, the analysis.Rmd file included here will not be able to access private data. To replicate our main results, we are including /assets/panel.rds, containing the panel dataset used in our analysis. This will allow users to bypass sections 1 and 2 of the analysis.Rmd where we construct it, and enter the pipeline with a ready-made panel. The panel.rds is identical to the standard df_long panel in every way, except that the coordinate columns (northing and easting in m) for each observation have been removed. We also limit the data temporal range to <2004, to keep the file size <50 MB. Dates >2003 do not feature in our empirical results in this paper. Data larger than 50 MB, such as the barren NDVI placebo (analysis.Rmd section 5.5) and Sughd DiD and RD (analysis.Rmd section 5.7) are available in Zenodo.  

## Scripts Overview

### stereo

#### KH9_ortho.sh
To run:
```bash
cd forest-change-tajikistan/stereo
```
Unzip the image files (forward/aft_sub16.tif) in the the new root, then:
```bash
bash ./KH9_ortho.sh
```
This is the primary script implementing the orthorectification pipeline described in Section **2.3** of the manuscript. The script takes a KH-9 HEXAGON image pair (<ins>forward_sub16.tif</ins> and <ins>aft_sub16.tif</ins>) raw image pair, a sample optical bar camera model (<ins>sample_sub16.tsai</ins>), and an SRTM DEM (<ins>dem-adj.tif</ins>, projected in UTM 42N with the WGS84 ellipsoid) as inputs. It is built to run in Windows Subsystem for Linux (WSL), using tools from the Ames Stereo Pipeline. The daily ASP build can be downloaded from the [GitHub repository](https://github.com/NeoGeographyToolkit/StereoPipeline/releases). The installation details can also be found in the [ASP documentation](https://stereopipeline.readthedocs.io/en/stable/installation.html). Its primary outputs are two pairs of orthophotos, mapprojected using cameras with two iterations of camera bundle adjustment, and cameras with an additional round of bundle adjustment using the jitter solver tool. All inputs and outputs are subsampled to 1/16 the native resolution for computational efficiency. The stereo folder does not include the full resolution raw images due to storage constraints, however they can be easily downloaded from the [USGS EarthExplorer](https://earthexplorer.usgs.gov/) website. Once downloaded, they can be stitched and cropped using the _image mosaic_ and _gdal translate_ tools, as described in Section **2.3** of the manuscript. The cameras bundle adjusted with _jitter_solve_ can be scaled to the desired resolution using the _scale_linescan.py_ script, described below. To extend this script to process other images, it will be necessary to update the --lon-lat-values in the initial cam_gen step to the corner coordinates in the image metadata, as well as the --utm zone and the DEM coverage.

If you are replicating the full orthorectification pipeline using the raw images downloaded from the USGS and are in need of the exact pixel coordinates for cropping the film rebate in the raw images, please contact the authors. In a future project, we will be providing a program that will automatically crop and store raw image coordinates publicly. 

#### scale_linescan.py
In cmd, run the file in python, ex. python ./forest-change-tajikistan/stereo/scale_linescan.py. There are four arguments, the input <ins>CSM camera model path</ins>, the output <ins>scaled camera model path</ins>, and 2× the <ins>"m_nSamples"</ins> and <ins>"m_nLines"</ins> parameters from the input CSM model. The output from this script is a camera model with 2× the resolution of the input camera.

### KH9_metadata.Rmd
This notebook builds the KH-9 imagery metadata table (tables/hexagon_metadata.tex) referenced in the manuscript from stereo/image_metadata.gpkg, and runs a georeferencing accuracy check by sampling points across the mapprojected orthophotos and computing pairwise distance and RMSE statistics.

### segmentation.py
This script implements the SNIC superpixel segmentation and GLCM texture extraction pipeline for the KH-9 orthophotos, replicating the original Google Earth Engine workflow proposed by Rizayeva et al. (2023) in Python so it can run at scale on a compute cluster. It tiles the input image, grows superpixels, computes texture bands per superpixel, and writes out the feature stack used as input to classification.Rmd.

### classification.Rmd
This notebook trains and evaluates the random forest classifier that turns the segmented KH-9 feature stack into predicted land cover, using the labeled training points and the Landsat/DEM covariates layered on top. It also produces the accuracy metrics and classified mosaics referenced in the manuscript's classification section.

### landsat-processing.ipynb
This notebook uses Google Earth Engine to build the Landsat 5/7 vegetation index (NDVI, NDWI, MSAVI) and ERA5 climate composites used as covariates in the panel, masking each year's summer composite to the classified forest, agriculture, and barren land cover classes before exporting the annual rasters.

### DoY_NDVI.ipynb
This notebook computes day-of-year forest NDVI phenology curves in Google Earth Engine for Tajikistan and Afghanistan, comparing the pre-conflict (1988-1991) and civil war (1992-2002) periods, and produces the phenology plot reported in the manuscript from the exported NDVI time series.

### analysis.Rmd
This is the main empirical analysis pipeline, building the panel dataset from the classified forest cover and tenure data and running the DiD, RD, and synthetic control estimates of armed conflict's effect on forest cover reported in the paper.

## Issues
If you encounter any issues with the code in this repository, please provide your feedback by raising an issue.

## Citation
