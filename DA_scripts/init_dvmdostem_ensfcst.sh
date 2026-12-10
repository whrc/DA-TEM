#!/bin/sh
#########################################################
# Program: init_dvmdostem_ensfcst.sh
#
# The purpose of this script:
#
# Initialize dvmdostem (DA_concept with pause) for each ensembles
# Each ensemble will have pre-run & EQ  with different climate
#
# This script runs long ens-fcst without DA
#
# created by Chu-Chun Chang    Oct 2024
########################################################

# dvmdostem directory
DVMDIR=/home/cchang/dvm-dos-tem
DVMSH=/home/cchang/scripts/DA_scripts/dvmdostem_pipe.sh   # dvmdostem_pipe.sh: run single dvmdostem with pipe 

# main directory for ensemble runs
#WORKDIR=/home/cchang/dvmdostem-workflows/Toolik_LTER_ensrun
#TEMPLATE=/home/cchang/dvmdostem-workflows/bonanzacreeklter_onesite
#TEMPLATE=/home/cchang/dvmdostem-workflows/Toolik_onesite
#TEMPLATE=/home/cchang/dvmdostem-workflows/CA_onesite
#TEMPLATE=/home/cchang/dvmdostem-workflows/trail_valley_onesite
#TEMPLATE=/home/cchang/dvmdostem-workflows/MurphyDome_onesite
TEMPLATE=/home/cchang/dvmdostem-workflows/CA_Aspen_onesite

# Export environment variables
#EXPDIR=/home/cchang/dvmdostem-workflows/CA_onesite_2010      
#EXPDIR=/home/cchang/dvmdostem-workflows/trail_valley_onesite_2010
#EXPDIR=/home/cchang/dvmdostem-workflows/MurphyDome_onesite_2010
EXPDIR=/home/cchang/dvmdostem-workflows/CA_Aspen_onesite_2010

# ======== Parameters: 
nens=40   # number of ensemble
fcmt=65    # force CMT type(CA_Aspen)
#fcmt=3     # force CMT type(Murphy Dome)
#fcmt=50   # force CMT type(Trail Valley)
#fcmt=69   # force CMT type(CA_Old_Black_Spruce)
#fcmt=5    # force CMT type(Toolik)
#fcmt=1    # force CMT type(bonanzacreek)


# ======== Perturb by climate year during EQ run
clim_period=1    # year of period for historic climate in EQ
syrline=89 # the line number for start year in config.js
eyrline=90 # the line number for end year in config.js
#randseed=~/scripts/random_seed.txt   # random seed (year) file
randseed_script=~/scripts/emulator_scripts/random_seed.py
#randseed=~/scripts/emulator_scripts/selected_years.txt
#randseed=~/scripts/emulator_scripts/selected_years_2000.txt
randseed=~/scripts/emulator_scripts/selected_5years.txt

# ========== check if random seed file exist ================
if [ ! -f $randseed ]
then
  echo "WARNING : random_seed.txt not found!!"
  echo "Generating random seed file : "$randseed

  # generate random seed for hoistoric climate year
  #python $randseed_script 1901 2010 $nens $randseed
fi


# ========== Model Run settings
py=500    # pre-run years        
ey=1000   # equillibrium yrs
sy=0      # spin-up yrs
ty=0      # transient yrs
ny=0      # scenario yrs

# dvmdostem model run flag
MODEL_FLAG="--force-cmt $fcmt -l fatal -p $py -e $ey -s $sy -t $ty -n $ny --no-output-cleanup"


#====================================================================
# mkdir EXPDIR
#=====================================================================
if [ ! -d ${EXPDIR} ]
then
   echo "mkdir EXPDIR: ${EXPDIR}"	
   mkdir ${EXPDIR}
   mkdir -p ${EXPDIR}/diag
   #mkdir -p ${EXPDIR}/config_template
   mkdir -p ${EXPDIR}/config_DA   
   mkdir -p ${EXPDIR}/obs
   mkdir -p ${EXPDIR}/mean
   mkdir -p ${EXPDIR}/run
   mkdir -p ${EXPDIR}/config_para
   cp -r ${TEMPLATE}/config ${EXPDIR}/config_template
fi


cd ${EXPDIR}/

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

   currentdir=${EXPDIR}/ens${cens}

   # check if ensemble directory exists. If not, initialize it:
   if [ ! -d ${currentdir} ]
   then
     echo " Generating ens directory: ${currentdir}"
     mkdir ${currentdir}
   fi 
     # copy template to ensemble folder 
     #cp -r ${TEMPLATE}/config  ${currentdir}/config
     
     # This is the config file that without DA mode = true
     #cp ${TEMPLATE}/ens${cens}/config/config.js ${currentdir}/config/config.js
     #rm -r ${currentdir}/parameters
     #cp -r ${TEMPLATE}/ens${cens}/parameters ${currentdir}/parameters
     #cp -r ${TEMPLATE}/parameters/CMT65 ${currentdir}/parameters

     cp ${TEMPLATE}/parameters/cmt_calparbgc.txt ${currentdir}/parameters/cmt_calparbgc.txt
     # cp ${EXPDIR}/config_para/origin_parameters/cmt_bgcsoil.txt ${currentdir}/parameters/cmt_bgcsoil.txt
     #cp ${EXPDIR}/config_para/SLA_ensembles/CMT05_SLA_ens012.txt ${currentdir}/parameters/cmt_dimvegetation.txt
     #cp ${EXPDIR}/config_para/SLA_ensembles/CMT50_SLA_ens0${cens}.txt ${currentdir}/parameters/cmt_dimvegetation.txt
     #cp ${EXPDIR}/config_para/SLA_ensembles/CMT03_SLA_ens0${cens}.txt ${currentdir}/parameters/cmt_dimvegetation.txt
     cp ${EXPDIR}/config_para/SLA_ensembles/CMT65_SLA_ens0${cens}.txt ${currentdir}/parameters/cmt_dimvegetation.txt

     #cp -r ${TEMPLATE}/output ${currentdir}/output

     #mkdir -p ${currentdir}/output
     
     #cp ${TEMPLATE}/ens${cens}/output/restart-eq.nc ${currentdir}/output/restart-eq.nc
     #cp ${TEMPLATE}/ens${cens}/run-mask.nc ${currentdir}/run-mask.nc
     
     # July 8 
     #cp ${TEMPLATE}/run-mask.nc ${currentdir}/run-mask.nc

     ## copy a link of executable dvmdostem
     #cp ${DVMDIR}/dvmdostem ${currentdir}/dvmdostem     
  

   echo " ============= Perturb Climate for ens = "$cens
   #cp ${TEMPLATE}/config/config.js ${currentdir}/config/config.js
   
   #cp ${TEMPLATE}/config/DA_timesteps_LAI.csv ${currentdir}/config/DA_timesteps_LAI.csv
   
   # modify the config file for each ensemble
   #----------------------------------------------------------------
    SY=$(sed -n "${iens}p" "${randseed}")  #start year
    EY=`expr $SY + 3`                      #end year

   # replace the start/end years for historic climate
    sed -i "${syrline}s/1901/$SY/" ${currentdir}/config/config.js
    sed -i "${eyrline}s/1931/$EY/" ${currentdir}/config/config.js
 
   echo " ============== Start to run dvmdostem for ens =  "$cens
   
   sleep 1

   cd ${currentdir}/ 
   ./dvmdostem --force-cmt ${fcmt} -p ${py} -e ${ey} -s ${sy} -t ${ty} -n ${ny} > EQ.log &
   ##./dvmdostem --force-cmt ${fcmt} -p ${py} -e ${ey} -s ${sy} -t ${ty} -n ${ny} > /dev/null 2>&1 &
  
   #
   # Get the process ID of the submitted job
   pid=$!

   # Wait for the background process to complete
   if wait "$pid"; then
       echo "Process with PID $pid completed successfully."
   else
       echo "Error: Process with PID $pid failed!" >&2
       exit 1
   fi



   echo " ============== END running dvmdostem for ens = "$cens
   
   sleep 2 
   
   if [ -f ${currentdir}/output/restart-eq.nc ]
   then
        echo " ens member $cens run completed successfully "
   else
       echo " WARNING!!!! Failed ens member = "$cens	   
   fi      

   iens=`expr $iens + 1`
done
