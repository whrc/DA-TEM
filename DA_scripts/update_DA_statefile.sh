#!/bin/sh
#####################################################################
#  Run one TEM-DART assimilation cycle: convert each member's background,
#  assimilate the dated observations with filter, and write the analysis
#  back to each member's DA_statefile.nc before the ensemble resumes.
#  Save the background, analysis, and diagnostics for this cycle.
#
#  Usage:
#  ./update_DA_statefile.sh NENS YEAR MONTH EXPDIR
#
#  Created by Chu-Chun Chang    Nov 2024
####################################################################

nens=$1    # number of ensembles
year=$2    # assimilation year
month=$3   # assimilation month
EXPDIR=$4  # EXP directory
day=01     

DART=~/DART/DA-TEM/DA_system/models/dvmdostem/work # where all DART executable and namelist files are                  
WORKDIR=${EXPDIR}/work_onesite_CA_Aspen  # temporary working directory for DA
OBSDIR=${EXPDIR}/obs/LAI_biomass_july            # observation directory
DAVAR=lai_agb # analysis variable (for obs)
CONFIGDIR=${EXPDIR}/config_DA         # Directory of configuration files
#DARTNML=input.nml.Toolik.lai_agb      # DART input.nml you want to use
#DARTNML=input.nml.Toolik.adapInfl
#DARTNML=input.nml.Toolik.RTPS2
#DARTNML=input.nml.TrailValley.inf112
DARTNML=input.nml.inf112

INFTMP_INIT_MEAN=${CONFIGDIR}/input_priorinf_mean.nc # adaptive inflation initial mean
INFTMP_INIT_SD=${CONFIGDIR}/input_priorinf_sd.nc  # adaptive inflation initial sd
ADAPTIVE_INFL=false                    # true = do adpative inflation / false= NOT TO DO sdapribve inflation   

# grid and N pool inflation
x=0
y=0
Ninf_mean=1.08
Ninf_sigma=0.6



echo "============= Hello from update_DA_statefile.sh =============="
echo " Important Settings: "
echo " Number of ensembles : $nens "
echo "             DA year : $year "
echo "            DA month:  $month"
echo "       EXP directory : $EXPDIR "

#================================================
# Step 1: prepare working directory for DA
#================================================
#----------------------------------
# Build working directory for DA
#----------------------------------
if [ ! -d $WORKDIR ]
then
   echo "mkdir $WORKDIR"	
   mkdir -p $WORKDIR/obs
   mkdir -p $WORKDIR/mean

   cd $WORKDIR/
   cp $DART/tem_to_dart ./
   cp $DART/filter ./
   cp $DART/dart_to_tem ./

   cp ${EXPDIR}/ens01/run-mask.nc ./   
   cp ${EXPDIR}/restart_input.txt ./
   cp ${EXPDIR}/restart_output.txt ./
fi

# data saving
if [ ! -d $EXPDIR/anal ]
then
  mkdir $EXPDIR/anal
  mkdir $EXPDIR/bkgd
  mkdir $EXPDIR/mean
  if [ "$ADAPTIVE_INFL" = true ];then 
     echo " ADAPTIVE INFLATION! mkdir: $EXPDIR/inflation "	  
     mkdir $EXPDIR/inflation  
     cp $INFTMP_INIT_MEAN $EXPDIR/inflation/output_priorinf_mean.nc
     cp $INFTMP_INIT_SD $EXPDIR/inflation/output_priorinf_sd.nc
  fi
fi

# DA work dir
if [ ! -d $WORKDIR/bkgd ]
then
   echo "mkdir $WORKDIR/bkgd"
   mkdir -p $WORKDIR/bkgd
   mkdir -p $WORKDIR/anal
fi


cd ${WORKDIR}/
#==============================================================
# Step 2: prepare background and obs data (and inflation files)
#==============================================================
#-----------------------------------------------
# modify the dvmdostem date in model_to_dart.nml
#-----------------------------------------------
# Variables for line number and year
cp ${CONFIGDIR}/$DARTNML ./input.nml
cp ${CONFIGDIR}/model_to_dart.nml ./

line_number=17
file="model_to_dart.nml"  # File to modify

#sed -i "${line_number}s/\([[:space:]]*input_date[[:space:]]*=[[:space:]]*\)[0-9]\{4\}/\1${year}/" "$file"

input_date_value="${year}$(printf "%02d" $month)$(printf "%02d" $day)"

sed -i "${line_number}s/\([[:space:]]*input_date[[:space:]]*=[[:space:]]*\)[0-9]\{8\}/\1${input_date_value}/" "$file"

#-----------------------------------------------
# prepare inflation data
#-----------------------------------------------
 # copy inflation file from  previous cycle as current input
 if [ "$ADAPTIVE_INFL" = true ];then
     cp $EXPDIR/inflation/output_priorinf_mean.nc $WORKDIR/input_priorinf_mean.nc
     cp $EXPDIR/inflation/output_priorinf_sd.nc $WORKDIR/input_priorinf_sd.nc
 fi
#-------------------------------------
# Run tem_to_dart for each ensemble
#-------------------------------------

iens=1
while [ $iens -le $nens ]
do

   if [ $iens -lt 10 ]
   then
       cens=0$iens
   else
       cens=$iens
   fi

   # bkgd
   cp ${EXPDIR}/ens${cens}/output/DA_statefile.nc ${WORKDIR}/bkgd_cycle.nc
   cp ${EXPDIR}/ens${cens}/output/DA_statefile.nc ${EXPDIR}/ens${cens}/output/bkgd_${year}.nc
   #cp ${EXPDIR}/noDA_EXP/ens${cens}/bkgd_${year}.nc ${WORKDIR}/bkgd_cycle.nc

   # copy restart file as a template for tem_to_dart output
   if [ -f ${WORKDIR}/model_bkgd.nc ]
   then
      rm ${WORKDIR}/model_bkgd.nc
   fi

   cp bkgd_cycle.nc model_bkgd.nc # copy as output template 
  
   # tem_to_dart input: bkgd_cycle.nc
   # tem_to_dart output: model_bkgd.nc

   echo " Start running tem_to_dart for ensemble" $cens
   log_file=tem_to_dart_ens${cens}.log
   # Run tem_to_dart
   ./tem_to_dart > $log_file &
   # get PID
   pid=$!

   # Wait for the background process to complete
   if wait "$pid"; then
      echo "Process with PID $pid completed successfully. Log: $log_file"
   else
      echo "Error: Process with PID $pid failed. Check log: $log_file" >&2
      exit 1
   fi

  sleep 1 
  # move and store data in EXPDIR
  cp model_bkgd.nc ${EXPDIR}/bkgd/model_bkgd_${cens}_${year}${month}${day}.nc
  mv model_bkgd.nc ${WORKDIR}/bkgd/model_bkgd_${cens}.nc  

iens=`expr $iens + 1`

echo " ====> Complete tem_to_dart for ens = ${cens} "

done

echo " ===============> Complete ALL tem_to_dart!!"

#-----------------------------------------
# Prepare observation data
#-----------------------------------------
 cp $OBSDIR/obs_${DAVAR}.${year}${month}${day} $WORKDIR/obs_seq.out


 sleep 3
#============================================================
# Step 3: Run DART DA
#============================================================
#-----------------------------------------
# Run DA 
#--- --------------------------------------
echo "================> Start RUN DART DA (./filter)"
./filter > DA_${DAVAR}_${year}.log &
# get PID
 pid=$! 

# Wait for the background process to complete
# wait $pid

# Wait for the background process to complete
if wait "$pid"; then
   echo "Process with PID $pid completed successfully. DA Log: DA_${DAVAR}_${year}.log"
else
   echo "Error: Process with PID $pid failed. Check DA log: DA_${DAVAR}_${year}.log" >&2
   exit 1
fi


sleep 5

#------------------------------------------
# check if DA successfully outputs analysis
#------------------------------------------
if [ ! -f ${WORKDIR}/analysis_mean.nc ]
then
    echo "DA ERROR: No analysis outputs!! STOP "
    exit
else
    echo " ===================> Complete DART DA!!"	
fi    

#===============================================================
# Step 4 : Update model DA_statefile.nc
#===============================================================
#------------------------------------------
# Run dart_to_tem
#------------------------------------------

iens=1
while [ $iens -le $nens ]
do
   if [ $iens -lt 10 ]
   then
       cens=0$iens
   else
       cens=$iens
   fi

   # dart_to_tem input
   anal=${WORKDIR}/anal/model_anal_${cens}.nc
   cp ${anal} ${WORKDIR}/anal_cycle.nc
   
   # dart_to_tem output template
   #cp ${WORKDIR}/bkgd/model_bkgd_${cens}.nc ${WORKDIR}/DA_statefile.nc
   
   # temporary testing (CCC 11/20)
   cp ${EXPDIR}/ens${cens}/output/bkgd_${year}.nc ${WORKDIR}/DA_statefile.nc

   # anal_cycle.nc --> dart_to_tem input
   # DA_statefile.nc --> dart_to_tem output   
   
   echo " Start running dart_to_tem for ensemble : " $cens
   ./dart_to_tem > dart_to_tem_ens${cens}.log &
   pid=$!

   # Wait for the background process to complete
    wait $pid

   #------------------------------------------
   #  Update DA_statefile.nc
   #------------------------------------------    
   # because some of the variables are empty in the DA_statefile.nc, if we don't update them through DA and directly
   # re-input back to dvmdostem, then the model will complain
   # so, we need ncap2 all the 8 non-assimilated variables
   # usage of ncap2: ncap2 -s "T2=T*T" in.nc out.nc
   #ncap2 -h -O -s "DA_VEGC(:,:,0,0)=TEM_VEGC(:,:,0,0)" $WORKDIR/DA_statefile.nc $WORKDIR/DA_statefile.nc # only when biomass is not updated
   #ncap2 -h -O -s "DA_LAI(:,:,:)=TEM_LAI(:,:,:)" $WORKDIR/anal_cycle.nc $WORKDIR/DA_statefile.nc # only when LAI is not updated

   # extract LAI analysis from DART output
   #ncks -v TEM_LAI $WORKDIR/anal_cycle.nc -o $WORKDIR/tmp_LAI.nc
   # rename variable
   #ncrename -v TEM_LAI,DA_LAI $WORKDIR/tmp_LAI.nc
   # replace LAI
   #ncks -A -v DA_LAI $WORKDIR/tmp_LAI.nc $WORKDIR/DA_statefile.nc
   # remove tmp file
   #rm tmp_LAI.nc

   # Other unupdated variables remain the same
   #ncap2 -h -O -s "DA_SLA(:,:,:)=TEM_SLA(:,:,:)" $WORKDIR/DA_statefile.nc $WORKDIR/DA_statefile.nc
   ncap2 -h -O -s "DA_LWC(:,:,:)=TEM_LWC(:,:,:)" $WORKDIR/DA_statefile.nc $WORKDIR/DA_statefile.nc
   #ncap2 -h -O -s "DA_STRN(:,:,1,0)=TEM_STRN(:,:,1,0)" $WORKDIR/DA_statefile.nc $WORKDIR/DA_statefile.nc
   ncap2 -h -O -s "DA_RAWC(:,:,:)=TEM_RAWC(:,:,:)" $WORKDIR/DA_statefile.nc $WORKDIR/DA_statefile.nc
   ncap2 -h -O -s "DA_SOMA(:,:,:)=TEM_SOMA(:,:,:)" $WORKDIR/DA_statefile.nc $WORKDIR/DA_statefile.nc
   ncap2 -h -O -s "DA_SOMPR(:,:,:)=TEM_SOMPR(:,:,:)" $WORKDIR/DA_statefile.nc $WORKDIR/DA_statefile.nc
   ncap2 -h -O -s "DA_SOMCR(:,:,:)=TEM_SOMCR(:,:,:)" $WORKDIR/DA_statefile.nc $WORKDIR/DA_statefile.nc
 
   # Now, store this DA_statefile.nc as analysis and update the DA_statefile.nc
   cp ${WORKDIR}/DA_statefile.nc ${EXPDIR}/anal/model_anal_${cens}_${year}${month}${day}.nc  # overwrite the analysis output
   mv ${WORKDIR}/DA_statefile.nc ${EXPDIR}/ens${cens}/output/DA_statefile.nc # update ensemble DA_statefile.nc for resuming the run

   echo "Ensemble $cens DA & IC updated Completed!"

   sleep 1

iens=`expr $iens + 1`
  
done

#=====================================================================
# Calulate ensemble mean (after dart_to_tem)
#=====================================================================
 ncea -O ${EXPDIR}/anal/model_anal_*_${year}${month}${day}.nc ${EXPDIR}/anal/analysis_mean_${year}${month}${day}.nc

#======================================================================
# modify the inflation mean & std lower bound only for N variables
#======================================================================

if [ "$ADAPTIVE_INFL" = true ];then

ncap2 -O -s "leaf_N(:,${y},${x})=${Ninf_mean}; stem_N(:,${y},${x})=${Ninf_mean}; root_N(:,${y},${x})=${Ninf_mean}" \
output_priorinf_mean.nc output_priorinf_mean.nc

ncap2 -O -s "leaf_N(:,${y},${x})=${Ninf_sigma}; stem_N(:,${y},${x})=${Ninf_sigma}; root_N(:,${y},${x})=${Ninf_sigma}" \
output_priorinf_sd.nc output_priorinf_sd.nc

fi	



#=======================================================================
# Final Step: Save neccessary data and clean up
#=======================================================================
# Here, I only save ensembles and mean background + analysis, obs increment
cd ${WORKDIR}/
mv analysis_mean.nc ${EXPDIR}/mean/analysis_mean_${year}${month}.nc
mv preassim_mean.nc ${EXPDIR}/mean/preassim_mean_${year}${month}.nc
mv output_mean.nc ${EXPDIR}/mean/output_mean_${year}${month}.nc
mv obs_seq.final ${EXPDIR}/mean/obs_seq_${year}${month}.final
mv analysis_sd.nc ${EXPDIR}/mean/analysis_sd_${year}${month}.nc
mv preassim_sd.nc ${EXPDIR}/mean/preassim_sd_${year}${month}.nc
mv output_sd.nc ${EXPDIR}/mean/output_sd_${year}${month}.nc 
mv forecast_mean.nc ${EXPDIR}/mean/forecast_mean_${year}${month}.nc
mv forecast_sd.nc ${EXPDIR}/mean/forecast_sd_${year}${month}.nc


## diagnosis for inflation
mv analysis_priorinf_mean.nc ${EXPDIR}/mean/analysis_priorinf_mean_${year}${month}.nc
mv preassim_priorinf_mean.nc ${EXPDIR}/mean/preassim_priorinf_mean_${year}${month}.nc
mv analysis_priorinf_sd.nc ${EXPDIR}/mean/analysis_priorinf_sd_${year}${month}.nc
mv preassim_priorinf_sd.nc ${EXPDIR}/mean/preassim_priorinf_sd_${year}${month}.nc
mv analysis_postinf_mean.nc ${EXPDIR}/mean/analysis_postinf_mean_${year}${month}.nc
mv analysis_postinf_sd.nc ${EXPDIR}/mean/analysis_postinf_sd_${year}${month}.nc


## inflation file
if [ "$ADAPTIVE_INFL" = true ];then
   cp input_priorinf_mean.nc ${EXPDIR}/inflation/input_priorinf_mean_${year}${month}.nc
   cp input_priorinf_sd.nc ${EXPDIR}/inflation/input_priorinf_sd_${year}${month}.nc
   mv output_priorinf_mean.nc ${EXPDIR}/inflation/output_priorinf_mean.nc # save for next cycle
   mv output_priorinf_sd.nc ${EXPDIR}/inflation/output_priorinf_sd.nc # save for nect cycle
fi

## Clean up
rm -r bkgd
rm -r anal
rm obs_seq.out
rm output_*.nc




