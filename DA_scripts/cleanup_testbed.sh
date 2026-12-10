#/bin/bash

# This script cleans up the testded
#EXPDIR=/home/cchang/dvmdostem-workflows/bonanzacreeklter_onesite_2010
#EXPDIR=/home/cchang/dvmdostem-workflows/Toolik_onesite_2010
#EXPDIR=/home/cchang/dvmdostem-workflows/trail_valley_onesite_2010
#EXPDIR=/home/cchang/dvmdostem-workflows/CA_onesite_2010
#EXPDIR=/home/cchang/dvmdostem-workflows/MurphyDome_onesite_2010
EXPDIR=/home/cchang/dvmdostem-workflows/CA_Aspen_onesite_2010
nens=40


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

   rm $WORKDIR/*_yearly_tr.nc
   rm $WORKDIR/*_monthly_tr.nc
   rm $WORKDIR/*_monthly_sp.nc
   rm $WORKDIR/*_yearly_sp.nc
   rm $WORKDIR/model_pause*.txt
   rm $WORKDIR/DA_statefile.nc
   #rm $WORKDIR/bkgd_*.nc

   iens=`expr $iens + 1`


done

#rm $EXPDIR/anal/model_anal_*.nc
#rm $EXPDIR/bkgd/model_bkgd_*.nc

