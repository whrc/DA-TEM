#!/bin/sh
#########################################################
# The purpose of this script:
#
# Prepare neccessary ensemble files for testing DART
#
# created by Chu-Chun Chang    April 2025
########################################################

# dvmdostem-DART directory
DART=~/DART/DA-TEM/DA_system/models/dvmdostem/work  # where the DART /work is 

# main directory for ensemble runs
DATADIR=/home/cchang/dvmdostem-workflows/bonanzacreeklter_onesite_2010

# EXP directory
WORKDIR=$DART/work_dart2tem_tmp


# ======== Parameters: 
nens=40       # number of ensemble
year=1993     # experiment year 

# ============ create WORKDIR if needed ================
if [ ! -d ${WORKDIR} ]
then
   mkdir -p ${WORKDIR}
   echo " working directory does not exist, mkdir : "${WORKDIR}
   cp ${DATADIR}/config_DA/input.nml.bzlter.lai_agb ${WORKDIR}/input.nml
   cp ${DART}/model_to_dart.nml ${WORKDIR}/model_to_dart.nml
fi


cd ${WORKDIR}/
cp ${DART}/dart_to_tem ${WORKDIR}/dart_to_tem
cp ${DATADIR}/config_DA/input.nml.bzlter.lai_agb ${WORKDIR}/input.nml
#cp ${DATADIR}/config_DA/model_to_dart.nml ${WORKDIR}/model_to_dart.nml


# ============ create ensemble directories =====================
iens=1
while [ $iens -le $nens ]
do
      
   if [ $iens -lt 10 ] 
   then
       cens=0$iens
   else
       cens=$iens
   fi

   currentdir=ens${cens}
   
   # copy the model ensembles to EXPDIR    
   cp $DATADIR/DA_laiagb_1990_EXP/DA/bkgd/model_bkgd_${cens}_2000.nc ${WORKDIR}/anal_cycle.nc
   #cp $DATADIR/${currentdir}/output/DA_statefile.nc ${WORKDIR}/anal_cycle.nc


   anal=$DATADIR/DA_laiagb_1990_EXP/DA/anal/model_anal_${cens}_${year}.nc
   cp ${anal} ${WORKDIR}/DA_statefile.nc

   
   # run dart2tem for the target ensemble
   echo " Start running dart_to_tem for ensemble : " $cens
   ./dart_to_tem > dart_to_tem_ens${cens}.log &
   pid=$!

   # Wait for the background process to complete
   wait $pid

   # Other unupdated variables remain the same
   #ncap2 -h -O -s "DA_SLA(:,:,:)=TEM_SLA(:,:,:)" $WORKDIR/DA_statefile.nc $WORKDIR/DA_statefile.nc
   #ncap2 -h -O -s "DA_LWC(:,:,:)=TEM_LWC(:,:,:)" $WORKDIR/DA_statefile.nc $WORKDIR/DA_statefile.nc
   #ncap2 -h -O -s "DA_STRN(:,:,0,0)=TEM_STRN(:,:,0,0)" $WORKDIR/DA_statefile.nc $WORKDIR/DA_statefile.nc
   #ncap2 -h -O -s "DA_RAWC(:,:,:)=TEM_RAWC(:,:,:)" $WORKDIR/DA_statefile.nc $WORKDIR/DA_statefile.nc
   #ncap2 -h -O -s "DA_SOMA(:,:,:)=TEM_SOMA(:,:,:)" $WORKDIR/DA_statefile.nc $WORKDIR/DA_statefile.nc
   #ncap2 -h -O -s "DA_SOMPR(:,:,:)=TEM_SOMPR(:,:,:)" $WORKDIR/DA_statefile.nc $WORKDIR/DA_statefile.nc
   #ncap2 -h -O -s "DA_SOMCR(:,:,:)=TEM_SOMCR(:,:,:)" $WORKDIR/DA_statefile.nc $WORKDIR/DA_statefile.nc

   mv ${WORKDIR}/DA_statefile.nc  ${WORKDIR}/dart2tem_output_${cens}.nc
   mv ${WORKDIR}/anal_cycle.nc ${WORKDIR}/dart2tem_input_${cens}.nc


   echo "ens $iens completed!! "
     
   iens=`expr $iens + 1`
   
done
