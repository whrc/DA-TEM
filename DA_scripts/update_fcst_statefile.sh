#!/bin/sh

#module load nco

# Forecast-only cycle: save each member's DA_statefile.nc as bkgd_YEAR.nc,
# then fill the DA restart fields from TEM without running the DART filter.
# Usage: ./update_fcst_statefile.sh NENS YEAR MONTH EXPDIR

#WORKDIR=~/dvm-dos-tem/DA_concept_test/output   # where DA_statefile.nc is

nens=$1
year=$2
month=$3
EXPDIR=$4



iens=1
while [ $iens -le $nens ]
do

   if [ $iens -lt 10 ]
   then
       cens=0$iens
   else
       cens=$iens
   fi
   
   WORKDIR=$EXPDIR/ens${cens}/output
   cd $WORKDIR/

   cp DA_statefile.nc bkgd_${year}.nc
    

   # because some of the variables are empty in the DA_statefile.nc, if we don't update them through DA and directly
   # re-input then back to dvmdostem, the model will complain
   # so, we still need ncap2 all the 8 variables
   #ncap2 -h -O -s "DA_VEGC(:,:,1,0)=TEM_VEGC(:,:,1,0)" $WORKDIR/DA_statefile.nc $WORKDIR/DA_statefile.nc
   ncap2 -h -O -s "DA_VEGC(:,:,0,0)=TEM_VEGC(:,:,0,0)" $WORKDIR/DA_statefile.nc $WORKDIR/DA_statefile.nc

   #ncap2 -O -s "DA_VEGC(1,1,:,0,0)=leaf_C(:,0,0)" $DADIR/DA_statefile.nc $WORKDIR/DA_statefile.nc
   #ncap2 -O -s "DA_VEGC(1,2,:,0,0)=stem_C(:,0,0)" $DADIR/DA_statefile.nc $WORKDIR/DA_statefile.nc
   #ncap2 -O -s "DA_VEGC(1,3,:,0,0)=root_C(:,0,0)" $DADIR/DA_statefile.nc $WORKDIR/DA_statefile.nc
   ncap2 -h -O -s "DA_SLA(:,:,:)=TEM_SLA(:,:,:)" $WORKDIR/DA_statefile.nc $WORKDIR/DA_statefile.nc
   ncap2 -h -O -s "DA_LAI(:,:,:)=TEM_LAI(:,:,:)" $WORKDIR/DA_statefile.nc $WORKDIR/DA_statefile.nc
   ncap2 -h -O -s "DA_LWC(:,:,:)=TEM_LWC(:,:,:)" $WORKDIR/DA_statefile.nc $WORKDIR/DA_statefile.nc
   #ncap2 -h -O -s "DA_STRN(:,:,1,0)=TEM_STRN(:,:,1,0)" $WORKDIR/DA_statefile.nc $WORKDIR/DA_statefile.nc
   ncap2 -h -O -s "DA_STRN(:,:,0,0)=TEM_STRN(:,:,0,0)" $WORKDIR/DA_statefile.nc $WORKDIR/DA_statefile.nc
   ncap2 -h -O -s "DA_RAWC(:,:,:)=TEM_RAWC(:,:,:)" $WORKDIR/DA_statefile.nc $WORKDIR/DA_statefile.nc
   ncap2 -h -O -s "DA_SOMA(:,:,:)=TEM_SOMA(:,:,:)" $WORKDIR/DA_statefile.nc $WORKDIR/DA_statefile.nc
   ncap2 -h -O -s "DA_SOMPR(:,:,:)=TEM_SOMPR(:,:,:)" $WORKDIR/DA_statefile.nc $WORKDIR/DA_statefile.nc
   ncap2 -h -O -s "DA_SOMCR(:,:,:)=TEM_SOMCR(:,:,:)" $WORKDIR/DA_statefile.nc $WORKDIR/DA_statefile.nc

   sleep 3

   echo "DA_statefile.nc Updated for ens $cens !! "

   iens=`expr $iens + 1`
done

