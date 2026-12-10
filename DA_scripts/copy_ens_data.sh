#!/bin/sh
#########################################################
# The purpose of this script:
#
# copy dvmdostem outputs for each ensembles
#
# created by Chu-Chun Chang    May 2024
########################################################


WORKDIR=/home/cchang/dvmdostem-workflows/CA_onesite_2010
TEMPLATE=/home/cchang/dvmdostem-workflows/CA_onesite
nens=40   # number of ensemble
OUTPUT=${WORKDIR}/restart_ens/
#OUTPUT=/home/cchang/eq_emulator/restart_ens_soil
DVMDIR=/home/cchang/dvm-dos-tem


#if [ ! -d ${OUTPUT} ]
#then
#   mkdir -p ${OUTPUT}	
#   mkdir -p ${OUTPUT}/config
#fi


iens=1
while [ $iens -le $nens ]
do

   if [ $iens -lt 10 ]
   then
       cens=0$iens
   else
       cens=$iens
   fi

   currentdir=${WORKDIR}/ens${cens}
   #file1=${WORKDIR}/${currentdir}/output/restart-pr.nc
   #file1=${WORKDIR}/${currentdir}/output/restart-sp.nc
   #file2=${WORKDIR}/${currentdir}/output/restart-eq.nc 
   #file3=${WORKDIR}/${currentdir}/output/VEGC_yearly_eq.nc
   #file4=${WORKDIR}/${currentdir}/config/config.js
   #rm ${currentdir}/dvmdostem
   #cp ${DVMDIR}/dvmdostem ${currentdir}/dvmdostem

   cp ${TEMPLATE}/parameters/cmt_dimvegetation.txt ${currentdir}/parameters/cmt_dimvegetation.txt

   #if [ ! -f ${file2} ]
   #then
   #  echo " directory not exist!! : "${file2}
   #  exit
   #fi

   echo " ============== Start coping data for ens =  "$cens
   #cp ${file1} ${OUTPUT}/restart-sp_ens${cens}.nc
   #cp ${file2} ${OUTPUT}/restart-eq_ens${cens}.nc 
   #cp ${file2} ${OUTPUT}/restart-eq-ens${cens}.nc
   #cp ${file3} ${OUTPUT}/VEGC_yearly_eq-ens${cens}.nc
   #cp ${file4} ${OUTPUT}/config/config-ens${cens}.js

   iens=`expr $iens + 1`
done

