#!/bin/bash
###########################################################
# SCRIPT: generate_obs_sequence.sh
#
# PURPOSE:
# Generate suquential synthetic observations for DA experiments 
#
#
# Author: Chu-Chun Chang  Oct 2024
########################################################## 

##########################################################
# WARNING: Editing input.nml first !!!
##########################################################

# Directory
BASEDART=/home/cchang/DART/DA-TEM/DA_system/models/dvmdostem/
DARTDIR=$BASEDART/work  # where executable programs are
#EXPDIR=/home/cchang/dvmdostem-workflows/MurphyDome_onesite_2010
EXPDIR=/home/cchang/dvmdostem-workflows/CA_Aspen_onesite_2010
WORKDIR=${DARTDIR}/work_CA_Aspen_obs
#OBSDIR=${DARTDIR}/exp04/obs    # where to save the observations
OBSDIR=${EXPDIR}/obs/LAI_biomass_july
#TRUTHDIR=${EXPDIR}/noDA_x0y1_EXP/ens12
#TRUTHDIR=/home/cchang/dvmdostem-workflows/bonanzacreeklter_DA_ensfcst/ens21      # truth data
TRUTHDIR=${EXPDIR}/noDA_EXP/ens13

# Configurations
NMLIST=${EXPDIR}/obs/input.nml.obseq             # input.nml template
NCYCLES=109           # how many DA cycle
DAVAR=lai_agb          # obs variable

# mkdir output obs directory
if [ ! -d $OBSDIR ]
then
  mkdir -p $OBSDIR
fi

# remove previous work directory
if [ -d $WORKDIR ]
then
  rm -r $WORKDIR 
fi


# mkdir temporary working directory
if [ ! -d $WORKDIR ]
then
  mkdir $WORKDIR
  cd $WORKDIR/
  # executable programs:
  cp $DARTDIR/preprocess ./
  cp $DARTDIR/create_obs_sequence ./
  cp $DARTDIR/perfect_model_obs ./
  cp ~/DART/DA-TEM/utilities/cdate_to_dart ./
  cp $BASEDART/script/generate_obseq_input.sh ./
  cp $DARTDIR/tem_to_dart ./
fi


cd $WORKDIR/
#=============================================================
# Prepare namelist and run-mask.nc
#=============================================================
  #cp $DARTDIR/input.nml.obseq ./input.nml
  cp $NMLIST ./input.nml
  cp $EXPDIR/ens01/run-mask.nc ./
  cp $DARTDIR/model_to_dart.nml ./

#==============================================================
# Run preprocess
#==============================================================
./preprocess 


#==============================================================
# Loop over time
#==============================================================
# Main loop to run N cycles
for (( i=1; i<=NCYCLES; i++ ))
do
  # Add 1901 to the extracted year
  year=$((1901 + $i))

  echo " $i the cycle = $year "

#--------------------------------------------------------------
# prepare neccessary data
#--------------------------------------------------------------
  #cp ${TRUTHDIR}/output/bkgd_cycle_${year}.nc ./bkgd_cycle.nc
  cp ${TRUTHDIR}/bkgd_${year}.nc ./bkgd_cycle.nc
  #cp bkgd_cycle_${year}.nc bkgd_cycle.nc 

#--------------------------------------------------------------
# obtain DART day/sec number
#--------------------------------------------------------------
  yyyymmdd=${year}0701
  days=$(./cdate_to_dart $yyyymmdd | grep "DART day number" | awk '{print $4}')
  echo " days = $days "

#--------------------------------------------------------------
# run tem_to_dart
#--------------------------------------------------------------
 namelist_file=model_to_dart.nml
 sed -i "/input_date/s/[0-9]\{8\}/${yyyymmdd}/" $namelist_file
 cp bkgd_cycle.nc model_bkgd.nc 
 ./tem_to_dart  

#-------------------------------------------------------------
# change the assimilation window
#-------------------------------------------------------------
 sed -i "/assimilation_date/s/[0-9]\{8\}/${yyyymmdd}/" input.nml


#-------------------------------------------------------------
# Prepare create_obs_sequence input file
#-------------------------------------------------------------
 ./generate_obseq_input.sh $days
 # output from this script: obseq_input.txt

#--------------------------------------------------------------
# run create_obs_sequence
#--------------------------------------------------------------
 ./create_obs_sequence < obseq_input.txt

#--------------------------------------------------------------
# run perfect_model_obs
#--------------------------------------------------------------
 ./perfect_model_obs


#--------------------------------------------------------------
# check, move, and clean data
#--------------------------------------------------------------
 if [ ! -f obs_seq.out ]
 then
    echo "WARNING: obs_seq.out not exists!!! "
    exit    
 fi	 

 mv obs_seq.out obs_${DAVAR}.${yyyymmdd} 
 mv perfect_output.nc truth.${yyyymmdd}
 rm bkgd_cycle.nc
 rm model_bkgd.nc 


  echo " =========== ${year}0701 Finished =========== "
done

#----------------------------------------------------------------
# move to obs directory
#----------------------------------------------------------------
cd $WORKDIR/
mv obs_${DAVAR}.* $OBSDIR/
mv truth.* $OBSDIR/
cp obs_seq.in $OBSDIR/obs_seq.in
cp obseq_input.txt $OBSDIR/obseq_input.txt

cp input.nml $OBSDIR/input.nml


