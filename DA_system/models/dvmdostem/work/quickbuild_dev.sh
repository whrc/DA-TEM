#!/usr/bin/env bash

# DART software - Copyright UCAR. This open source software is provided
# by UCAR, "as is", without charge, subject to all terms of use at
# http://www.image.ucar.edu/DAReS/DART/DART_download
# Modified for DA-TEM: build the TEM state and parameter converters.

main() {

export DART=$(git rev-parse --show-toplevel)/DA_system
source "$DART"/build_templates/buildfunctions.sh

MODEL=dvmdostem
LOCATION=threed_sphere


programs=(
#filter
#model_mod_check
)

serial_programs=(
)

model_programs=(
)

model_serial_programs=(
dart_to_tem
tem_to_dart
tem_to_dart_par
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
