#!/bin/sh
#########################################################
# Move selected model outputs, restarts, and background snapshots out of
# each ensemble member's output/ directory into the experiment archive.
# For DA runs, also move the analysis directories and copy the DART namelists.
#
# created by Chu-Chun Chang    May 2024
########################################################


#EXPDIR=~/dvmdostem-workflows/bonanzacreeklter_onesite_2010
#EXPDIR=~/dvmdostem-workflows/Toolik_onesite_2010
#EXPDIR=~/dvmdostem-workflows/CA_onesite_2010
#EXPDIR=~/dvmdostem-workflows/trail_valley_onesite_2010
#EXPDIR=~/dvmdostem-workflows/MurphyDome_onesite_2010
EXPDIR=~/dvmdostem-workflows/CA_Aspen_onesite_2010
DADIR=$EXPDIR/work_onesite_CA_Aspen # DA work directory
nens=40   # number of ensemble
OUTDIR=$EXPDIR/DA_inf112_EXP  # saved directory
RUNDA=true

#file_list="
#restart-sp.nc
#restart-eq.nc
#"

file_list="
GPP_yearly_tr.nc
LAI_yearly_tr.nc 
VEGN_yearly_tr.nc
VEGC_yearly_tr.nc
DEEPC_yearly_tr.nc
MINEC_yearly_tr.nc
SHLWC_yearly_tr.nc
ALD_yearly_tr.nc
AVLN_yearly_tr.nc
RH_monthly_tr.nc 
RG_monthly_tr.nc 
RM_monthly_tr.nc
INGPP_yearly_tr.nc
NPP_yearly_tr.nc
INNPP_yearly_tr.nc
restart-eq.nc
restart-sp.nc
restart-tr.nc
"

if [ ! -d ${OUTDIR} ]
then
   mkdir ${OUTDIR}	
   if [ $RUNDA = ture ];then 
      mkdir -p ${OUTDIR}/DA
   fi   
fi

# copy configuration
#cp ${EXPDIR}/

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
   if [ ! -d ${OUTDIR}/${currentdir} ]
   then
      mkdir ${OUTDIR}/${currentdir} 	   
   fi

   # copy ensemble data
   for file in $file_list; do
     echo "Processing $file"
     mv ${EXPDIR}/${currentdir}/output/$file ${OUTDIR}/${currentdir}/$file 
   done

   # copy saved background (DA_statefile.nc s)
   mv ${EXPDIR}/${currentdir}/output/bkgd_*.nc ${OUTDIR}/${currentdir}/
   #rm ${EXPDIR}/${currentdir}/output/model_pause_19*.txt

   iens=`expr $iens + 1`
done


if [ $RUNDA = true ];then
   ## copy DA results
   mv ${EXPDIR}/bkgd ${OUTDIR}/DA/
   mv ${EXPDIR}/anal ${OUTDIR}/DA/
   mv ${EXPDIR}/mean ${OUTDIR}/DA/
   mv ${EXPDIR}/inflation ${OUTDIR}/DA/

   #mv ${DADIR}/bkgd ${OUTDIR}/DA/
   #mv ${DADIR}/anal ${OUTDIR}/DA/
   #cp -r ${EXPDIR}/obs_exp04/LAI_biomass ${OUTDIR}/obs
   cp ${DADIR}/input.nml ${OUTDIR}/DA/input.nml
   cp ${DADIR}/model_to_dart.nml ${OUTDIR}/DA/model_to_dart.nml
fi


