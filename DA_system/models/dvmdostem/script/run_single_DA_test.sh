#!/bin/sh
##############################################################
# This script is for testing the filter
# with single obs at single cycle
#
# Chu-Chun Chang @ Oct 2024
#############################################################

DARTDIR=/home/cchang/DART/DA-TEM/DA_system/models/dvmdostem/work  # where filter is
WORKDIR=/home/cchang/DART/DA-TEM/DA_system/models/dvmdostem/work/work_noNupdate
EXPDIR=~/dvmdostem-workflows/Toolik_onesite_2010  # EXP dorectory
OBSDIR=${EXPDIR}/obs/LAI_biomass_july     # obs directory
DAVAR=lai_agb                # assimilation variable 

nens=40
year=1902
month=07
day=01

# mkdir temporary work directory if it does not exist
if [ ! -d $WORKDIR ]
then
  mkdir $WORKDIR
  mkdir -p $WORKDIR/bkgd
  mkdir -p $WORKDIR/anal
  mkdir -p $WORKDIR/mean

  cd $WORKDIR/
  cp $DARTDIR/filter ./
  cp $DARTDIR/dart_to_tem ./
  cp $DARTDIR/tem_to_dart ./
  #cp $DARTDIR/input.nml ./
fi


cd $WORKDIR/
cp $EXPDIR/config_DA/input.nml.Toolik.RTPS3 ./input.nml
#cp $DARTDIR/input.nml.bzlter.lai_agb ./input.nml
cp $EXPDIR/config_DA/model_to_dart.nml ./model_to_dart.nml
cp $EXPDIR/DA_adapInfl_bf2000_EXP/DA/inflation/input_priorinf_mean_${year}07.nc ./input_priorinf_mean.nc
cp $EXPDIR/DA_adapInfl_bf2000_EXP/DA/inflation/input_priorinf_sd_${year}07.nc ./input_priorinf_sd.nc

#--------------------------------------------------
# modify the dvmdostem date in model_to_dart.nml
#--------------------------------------------------
line_number=17
file="model_to_dart.nml"  # File to modify

#sed -i "${line_number}s/\([[:space:]]*input_date[[:space:]]*=[[:space:]]*\)[0-9]\{4\}/\1${year}/" "$file"

input_date_value="${year}0701"

sed -i "${line_number}s/\([[:space:]]*input_date[[:space:]]*=[[:space:]]*\)[0-9]\{8\}/\1${input_date_value}/" "$file"



# prepare observation to work directory
#cp $OBSDIR/obs_seq_${DAVAR}.out $WORKDIR/obs_seq.out
cp $OBSDIR/obs_${DAVAR}.${year}0701 $WORKDIR/obs_seq.out

# prepare input/output list
cp $EXPDIR/restart_input.txt $WORKDIR/restart_input.txt
cp $EXPDIR/restart_output.txt $WORKDIR/restart_output.txt

# run-mask.nc
#cp $DARTDIR/run-mask.nc $WORKDIR/run-mask.nc
cp $EXPDIR/ens01/run-mask.nc $WORKDIR/run-mask.nc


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
   cp ${EXPDIR}/DA_adapInfl_bf2000_EXP/ens${cens}/bkgd_${year}.nc ${WORKDIR}/bkgd_cycle.nc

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
  mv model_bkgd.nc ${WORKDIR}/bkgd/model_bkgd_${cens}.nc

iens=`expr $iens + 1`

echo " ====> Complete tem_to_dart for ens = ${cens} "

done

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
if wait "$pid"; then
   echo "Process with PID $pid completed successfully. DA Log: DA_${DAVAR}_${year}.log"
else
   echo "Error: Process with PID $pid failed. Check DA log: DA_${DAVAR}_${year}.log" >&2
   exit 1
fi


sleep 5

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
   cp ${EXPDIR}/DA_adapInfl_bf2000_EXP/ens${cens}/bkgd_${year}.nc ${WORKDIR}/DA_statefile.nc

   # anal_cycle.nc --> dart_to_tem input
   # DA_statefile.nc --> dart_to_tem output

   echo " Start running dart_to_tem for ensemble : " $cens
   ./dart_to_tem > dart_to_tem_ens${cens}.log &
   pid=$!
   # Wait for the background process to complete
    wait $pid
   

   ncap2 -h -O -s "DA_LWC(:,:,:)=TEM_LWC(:,:,:)" $WORKDIR/DA_statefile.nc $WORKDIR/DA_statefile.nc
   ncap2 -h -O -s "DA_STRN(:,:,1,0)=TEM_STRN(:,:,1,0)" $WORKDIR/DA_statefile.nc $WORKDIR/DA_statefile.nc
   ncap2 -h -O -s "DA_RAWC(:,:,:)=TEM_RAWC(:,:,:)" $WORKDIR/DA_statefile.nc $WORKDIR/DA_statefile.nc
   ncap2 -h -O -s "DA_SOMA(:,:,:)=TEM_SOMA(:,:,:)" $WORKDIR/DA_statefile.nc $WORKDIR/DA_statefile.nc
   ncap2 -h -O -s "DA_SOMPR(:,:,:)=TEM_SOMPR(:,:,:)" $WORKDIR/DA_statefile.nc $WORKDIR/DA_statefile.nc
   ncap2 -h -O -s "DA_SOMCR(:,:,:)=TEM_SOMCR(:,:,:)" $WORKDIR/DA_statefile.nc $WORKDIR/DA_statefile.nc


   # Now, store this DA_statefile.nc as analysis and update the DA_statefile.nc
   cp ${WORKDIR}/DA_statefile.nc ./anal/model_anal_${cens}_${year}.nc  # overwrite the analysis output
   #mv ${WORKDIR}/DA_statefile.nc ${EXPDIR}/ens${cens}/output/DA_statefile.nc # update ensemble DA_statefile.nc for resuming the run

   echo "Ensemble $cens DA & IC updated Completed!"

   sleep 1

iens=`expr $iens + 1`

done



cd ${WORKDIR}/
mv analysis_mean.nc ./mean/analysis_mean_${year}.nc
mv preassim_mean.nc ./mean/preassim_mean_${year}.nc
mv obs_seq.final ./mean/obs_seq_${year}.final
mv analysis_sd.nc ./mean/analysis_sd_${year}.nc
mv preassim_sd.nc ./mean/preassim_sd_${year}.nc

## diagnosis for inflation
mv analysis_priorinf_mean.nc ./mean/analysis_priorinf_mean_${year}.nc
mv preassim_priorinf_mean.nc ./mean/preassim_priorinf_mean_${year}.nc
mv analysis_priorinf_sd.nc ./mean/analysis_priorinf_sd_${year}.nc
mv preassim_priorinf_sd.nc ./mean/preassim_priorinf_sd_${year}.nc



