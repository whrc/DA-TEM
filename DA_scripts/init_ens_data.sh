#!/bin/sh
#########################################################
# Seed each ensemble member with its equilibrium restart from the no-DA run:
# noDA_EXP/ensNN/restart-eq.nc -> ensNN/output/restart-eq.nc.
#
# created by Chu-Chun Chang    May 2024
########################################################


EXPDIR=~/dvmdostem-workflows/CA_Aspen_onesite_2010
nens=40   # number of ensemble
INPUTDIR=$EXPDIR/noDA_EXP


#file_list="
restart-eq.nc
#restart-sp.nc
#bkgd_1902.nc
#"

file_list="restart-eq.nc"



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
   echo " ==================>  Running ensemble $cens "

   # copy ensemble data
   for file in $file_list; do
     echo "Processing $file"
     cp ${INPUTDIR}/${currentdir}/$file ${EXPDIR}/${currentdir}/output/$file 
   done

   # copy new dvmdostem 
   #cp /home/cchang/dvm-dos-tem/dvmdostem ${EXPDIR}/${currentdir}/dvmdostem


   # copy configuration file
   #cp ${EXPDIR}/config_template/config.js ${EXPDIR}/${currentdir}/config/config.js
   #cp ${EXPDIR}/config_template/DA_timesteps_LAI_july.csv ${EXPDIR}/${currentdir}/config/DA_timesteps_LAI.csv
   #cp ${EXPDIR}/config_template/output_spec.csv ${EXPDIR}/${currentdir}/config/output_spec.csv
   # copy saved background (DA_statefile.nc s)
   #cp ${EXPDIR}/${currentdir}/output/bkgd_1902.nc ${EXPDIR}/${currentdir}/output/DA_statefile.nc

   iens=`expr $iens + 1`
done

