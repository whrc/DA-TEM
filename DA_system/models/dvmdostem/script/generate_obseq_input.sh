#!/bin/bash
###########################################################
# Script: generate_obseq_input.sh
# Purpose: generate the input txt file for run create_obs_sequence
# 
# Define the obs inputs 
# Output: obseq_input.txt
#
# Usage: ./generate_obseq_input.sh $obsdate
# Author: Chu-Chun Chang  Feb 2025
##########################################################

outfile=obseq_input.txt   # output file

# General settings
#========================================================
numobs=2             # number of observations in sequence
numcopy=0            # number of copies of data (0 for just a definition)
qcvalue=0            # number of quality control values per field (0 or greater)
days=$1              # day number
sec=0                # seconds
seqfile=obs_seq.in   # filename for sequence


# Variable 1
#========================================================
mobs=0              #input a -1 if there are no more obs
obsid_var1=28       # observation identifier (23 = MODIS_LAI, 28=BIOMASS)
vtcor_var1=3        # vertical coordinate
vtloc_var1=0        # vertical location (surface = 0)
lon_var1=253.8022   # longitude
lat_var1=53.6289   # latitude
obserr_var1=50     # obs error variance


# Variable 2
#=========================================================
mobs=0              #input a -1 if there are no more obs
obsid_var2=23       # observation identifier (23 = MODIS_LAI, 28=BIOMASS)
vtcor_var2=3        # vertical coordinate
vtloc_var2=0        # vertical location (surface = 0)
lon_var2=253.8022   # longitude
lat_var2=53.6289     # latitude
obserr_var2=0.005     # obs error variance


#==========================================================
# Start writing to $outfile
#===========================================================
# Initialize additional obs content
extra_obs=""

if [ $numobs -eq  1 ]
then
  echo " Only one obs will be written out "
  extra_obs="$seqfile"

elif [ $numobs -eq 2 ]
then
  echo " Two obs here!"

extra_obs="$mobs
$obsid_var2
$vtcor_var2
$vtloc_var2
$lon_var2
$lat_var2
$days
$sec
$obserr_var2
$seqfile"

else
  echo " ERROR: wrong numobs in the script (should be 1 or 2)"
  exit 1
fi


# Write everything in a SINGLE `cat <<EOF` block

cat <<EOF > $outfile
$numobs
$numcopy
$qcvalue
$mobs
$obsid_var1
$vtcor_var1
$vtloc_var1
$lon_var1
$lat_var1
$days
$sec
$obserr_var1
$extra_obs
EOF


echo " Check output file : $outfile"
