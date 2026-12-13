#!/usr/bin/env bash

DEM=./dem-adj.tif
FWD=./forward_sub16.tif
AFT=./aft_sub16.tif
TMPL=./sample_sub16.tsai

mkdir -p ba ba_rpc_gcp_ht stereo_mgm warp stereo_rpc_360 jitter stereo_csm warp_csm

# cam gen

cam_gen \
  --sample-file $TMPL \
  --camera-type opticalbar \
  --lon-lat-values '70.44 36.919 72.857 36.614 72.835 36.451 70.351 36.699' \
  $FWD \
  --reference-dem $DEM \
  --refine-camera \
  --gcp-file ./forward_sub16.gcp \
  -o ./forward_sub16.tsai

cam_gen \
  --sample-file $TMPL \
  --camera-type opticalbar \
  --lon-lat-values '70.366 36.988 72.856 36.716 72.856 36.716 70.389 36.757' \
  $AFT \
  --reference-dem $DEM \
  --refine-camera \
  --gcp-file ./aft_sub16.gcp \
  -o ./aft_sub16.tsai

# mapproject (verification)

mapproject --tr 12 \
  $DEM $FWD ./forward_sub16.tsai ./fwd_sub16.map.tif

mapproject --tr 12 \
  $DEM $AFT ./aft_sub16.tsai ./aft_sub16.map.tif

# bundle adjust 1

bundle_adjust \
  $FWD $AFT \
  ./forward_sub16.tsai ./aft_sub16.tsai \
  --mapprojected-data './fwd_sub16.map.tif ./aft_sub16.map.tif' \
  ./forward_sub16.gcp ./aft_sub16.gcp \
  --inline-adjustments \
  --solve-intrinsics \
  --intrinsics-to-float other_intrinsics \
  --intrinsics-to-share none \
  --heights-from-dem $DEM \
  --heights-from-dem-uncertainty 10000 \
  --ip-per-image 100000 \
  --ip-inlier-factor 1000 \
  --remove-outliers-params '75 3 1000 1000' \
  --num-iterations 250 \
  -o ./ba/run

# mapproject (ba cameras)

mapproject --tr 12 \
  $DEM $FWD ./ba/run-forward_sub16.tsai ./ba/run-forward_sub16.map.tif

mapproject --tr 12 \
  $DEM $AFT ./ba/run-aft_sub16.tsai ./ba/run-aft_sub16.map.tif

# stereo 1

parallel_stereo \
  ./ba/run-forward_sub16.map.tif ./ba/run-aft_sub16.map.tif \
  ./ba/run-forward_sub16.tsai ./ba/run-aft_sub16.tsai \
  --stereo-algorithm asp_mgm \
  --subpixel-mode 9 \
  --alignment-method affineepipolar \
  -t opticalbar --skip-rough-homography \
  --num-matches-from-disparity 100000 \
  --disable-tri-ip-filter \
  --ip-detect-method 1 \
  ./stereo_mgm/run \
  $DEM

point2dem --utm 42 --tr 30 ./stereo_mgm/run-PC.tif

# hillshades

gdaldem hillshade ./stereo_mgm/run-DEM.tif ./stereo_mgm/run-dem_hill.tif \
  -of GTiff -b 1 -z 1.0 -s 1.0 -az 315.0 -alt 45.0

gdaldem hillshade -multidirectional -compute_edges \
  $DEM ./stereo_mgm/ref-dem_hill.tif

# warp disparity

parallel_stereo \
  --correlator-mode \
  --stereo-algorithm asp_mgm \
  --subpixel-mode 9 \
  --ip-per-tile 10000 \
  ./stereo_mgm/run-dem_hill.tif \
  ./stereo_mgm/ref-dem_hill.tif \
  ./warp/run

# dem2gcp

dem2gcp \
  --warped-dem ./stereo_mgm/run-DEM.tif \
  --ref-dem $DEM \
  --warped-to-ref-disparity ./warp/run-F.tif \
  --left-image ./ba/run-forward_sub16.map.tif \
  --right-image ./ba/run-aft_sub16.map.tif \
  --left-camera ./ba/run-forward_sub16.tsai \
  --right-camera ./ba/run-aft_sub16.tsai \
  --match-file ./stereo_mgm/run-disp-forward_sub16__aft_sub16.match \
  --gcp-sigma 1.0 \
  --max-num-gcp 20000 \
  --output-gcp ./warp/out.gcp

# bundle adjust 2

bundle_adjust \
  ./ba/run-forward_sub16.map.tif ./ba/run-aft_sub16.map.tif \
  ./ba/run-forward_sub16.tsai ./ba/run-aft_sub16.tsai \
  ./warp/out.gcp \
  --inline-adjustments \
  --solve-intrinsics \
  --intrinsics-to-float all \
  --intrinsics-to-share none \
  --num-iterations 100 \
  --match-files-prefix ./stereo_mgm/run-disp-forward_sub16__aft_sub16 \
  --max-pairwise-matches 50000 \
  --remove-outliers-params '75.0 3.0 100 100' \
  --heights-from-dem $DEM \
  --heights-from-dem-uncertainty 250 \
  -o ./ba_rpc_gcp_ht/run

# mapproject (refined cameras)

mapproject --tr 12 \
  $DEM $FWD \
  ./ba_rpc_gcp_ht/run-run-forward_sub16.tsai \
  ./ba_rpc_gcp_ht/fwd_sub16.map.tif

mapproject --tr 12 \
  $DEM $AFT \
  ./ba_rpc_gcp_ht/run-run-aft_sub16.tsai \
  ./ba_rpc_gcp_ht/aft_sub16.map.tif

# stereo 2

parallel_stereo \
  ./ba_rpc_gcp_ht/fwd_sub16.map.tif ./ba_rpc_gcp_ht/aft_sub16.map.tif \
  ./ba_rpc_gcp_ht/run-run-forward_sub16.tsai ./ba_rpc_gcp_ht/run-run-aft_sub16.tsai \
  --stereo-algorithm asp_mgm \
  --subpixel-mode 9 \
  --alignment-method affineepipolar \
  -t opticalbar --skip-rough-homography \
  --num-matches-from-disparity 100000 \
  --disable-tri-ip-filter \
  --ip-detect-method 1 \
  ./stereo_rpc_360/run \
  $DEM

point2dem --utm 42 --tr 30 ./stereo_rpc_360/run-PC.tif

# linescan camera conversion

cam_gen --camera-type linescan \
  $FWD \
  --input-camera ./ba_rpc_gcp_ht/run-run-forward_sub16.tsai \
  -o ./jitter/forward_sub16.json

cam_gen --camera-type linescan \
  $AFT \
  --input-camera ./ba_rpc_gcp_ht/run-run-aft_sub16.tsai \
  -o ./jitter/aft_sub16.json

# rotate images for CSM

image_mosaic $FWD --ot Byte --rotate-90 -o ./jitter/forward_sub16.tif

image_mosaic $AFT --ot Byte --rotate-90 -o ./jitter/aft_sub16.tif

# mapproject (CSM cameras)

mapproject --tr 12 --ot Byte --tif-compress LZW \
  --threads 1 --parallel-options '--jobs 1' \
  $DEM \
  ./jitter/forward_sub16.tif \
  ./jitter/forward_sub16.json \
  ./jitter/fwd_sub16.map.tif

mapproject --tr 12 --ot Byte --tif-compress LZW \
  --threads 1 --parallel-options '--jobs 1' \
  $DEM \
  ./jitter/aft_sub16.tif \
  ./jitter/aft_sub16.json \
  ./jitter/aft_sub16.map.tif

# stereo csm

parallel_stereo \
  ./jitter/fwd_sub16.map.tif ./jitter/aft_sub16.map.tif \
  ./jitter/forward_sub16.json ./jitter/aft_sub16.json \
  --stereo-algorithm asp_mgm \
  --subpixel-mode 9 \
  --alignment-method affineepipolar \
  -t csm --skip-rough-homography \
  --num-matches-from-disparity 100000 \
  --disable-tri-ip-filter \
  --ip-detect-method 1 \
  ./stereo_csm/run \
  $DEM

point2dem --utm 42 --tr 30 ./stereo_csm/run-PC.tif

# resample reference DEM to CSM stereo extent

read xmin ymin xmax ymax < <(gdalinfo ./stereo_csm/run-DEM.tif | \
  awk '/^Lower Left/{ gsub(/[(),]/,""); printf $3" "$4" " }
       /^Upper Right/{ gsub(/[(),]/,""); printf $3" "$4 }')

gdalwarp -r cubicspline -tr 30 30 -t_srs EPSG:32642 \
  -te $xmin $ymin $xmax $ymax \
  $DEM ./stereo_csm/dem-adj-resampled.tif

# hillshades (csm)

gdaldem hillshade ./stereo_csm/run-DEM.tif ./stereo_csm/run-dem_hill.tif \
  -of GTiff -b 1 -z 1.0 -s 1.0 -az 315.0 -alt 45.0

gdaldem hillshade ./stereo_csm/dem-adj-resampled.tif ./stereo_csm/ref-dem_hill.tif \
  -of GTiff -b 1 -z 1.0 -s 1.0 -az 315.0 -alt 45.0

# warp disparity (csm)

parallel_stereo \
  --correlator-mode \
  --stereo-algorithm asp_mgm \
  --subpixel-mode 9 \
  --ip-per-tile 40000 \
  ./stereo_csm/run-dem_hill.tif \
  ./stereo_csm/ref-dem_hill.tif \
  ./warp_csm/run

# dem2gcp (csm)

dem2gcp \
  --warped-dem ./stereo_csm/run-DEM.tif \
  --ref-dem ./stereo_csm/dem-adj-resampled.tif \
  --warped-to-ref-disparity ./warp_csm/run-F.tif \
  --left-image ./jitter/fwd_sub16.map.tif \
  --right-image ./jitter/aft_sub16.map.tif \
  --left-camera ./jitter/forward_sub16.json \
  --right-camera ./jitter/aft_sub16.json \
  --match-file ./stereo_csm/run-disp-forward_sub16__aft_sub16.match \
  --gcp-sigma 1.0 \
  --max-num-gcp 20000 \
  --output-gcp ./warp_csm/out.gcp

# jitter solve

jitter_solve \
  ./jitter/fwd_sub16.map.tif ./jitter/aft_sub16.map.tif \
  ./jitter/forward_sub16.json ./jitter/aft_sub16.json \
  ./warp_csm/out.gcp \
  --match-files-prefix ./stereo_csm/run \
  --num-lines-per-position 1000 \
  --num-lines-per-orientation 1000 \
  --heights-from-dem $DEM \
  --heights-from-dem-uncertainty 500 \
  --max-initial-reprojection-error 100 \
  --num-iterations 100 \
  -o ./jitter/run

# mapproject (jitter-solved cameras)

mapproject --tr 12 --ot Byte --tif-compress LZW \
  --threads 1 --parallel-options '--jobs 1' \
  $DEM \
  ./jitter/forward_sub16.tif \
  ./jitter/run-forward_sub16.adjusted_state.json \
  ./jitter/fwd_sub16_js.map.tif

mapproject --tr 12 --ot Byte --tif-compress LZW \
  --threads 1 --parallel-options '--jobs 1' \
  $DEM \
  ./jitter/aft_sub16.tif \
  ./jitter/run-aft_sub16.adjusted_state.json \
  ./jitter/aft_sub16_js.map.tif
