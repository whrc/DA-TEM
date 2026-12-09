#!/usr/bin/env bash

# DART software - Copyright UCAR. This open source software is provided
# by UCAR, "as is", without charge, subject to all terms of use at
# http://www.image.ucar.edu/DAReS/DART/DART_download
# Modified for DA-TEM: build TEM converters alongside DART model-check and filter programs.

main() {

export DART=$(git rev-parse --show-toplevel)/DA_system
source "$DART"/build_templates/buildfunctions.sh

MODEL=dvmdostem
LOCATION=threed_sphere


programs=(
#closest_member_tool
filter
model_mod_check
perfect_model_obs
perturb_single_instance
)

serial_programs=(
create_fixed_network_seq
create_obs_sequence
fill_inflation_restart
obs_diag
)

model_programs=(
)

model_serial_programs=(	
tem_to_dart
tem_to_dart_par
dart_to_tem
)

# quickbuild arguments
arguments "$@"

# clean the directory
\rm -f -- *.o *.mod Makefile .cppdefs

# build any NetCDF files from .cdl files
cdl_to_netcdf

# build and run preprocess before making any other DART executables
buildpreprocess

# build 
buildit

# clean up
\rm -f -- *.o *.mod

}

main "$@"
