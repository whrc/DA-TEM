#!/usr/bin/env bash
# For each year, average the ensemble's bkgd_YEAR.nc files with NCO ncea
# and write one NetCDF file under the experiment's mean/ directory.

EXPDIR=~/dvmdostem-workflows/CA_Aspen_onesite_2010/noDA_EXP  # e.g., /data/my_experiment
START_YEAR=1902
END_YEAR=2010
NENS=40  # for an informational check

#anal_dir=${EXPDIR}/anal

# ---- Main loop ----
for (( year=START_YEAR; year<=END_YEAR; year++ )); do
  #pattern="${anal_dir}/model_anal_*_${year}${month}${day}.nc"
  pattern=${EXPDIR}/ens*/bkgd_${year}.nc
  files=( $pattern )

  if (( ${#files[@]} == 0 )); then
    echo "Warning: No files found for ${year} (${pattern}); skipping."
    continue
  fi
 
  echo "Year = ${year}"

   echo "Averaging ${#files[@]} files for year ${year} -> $(basename "$out")"
   #echo "Averaging ${pattern} files for year ${year} -> $(basename "$out")"
   ncea -O ${pattern}  ${EXPDIR}/mean/bkgd_mean_${year}0701.nc
#  mv -f "$tmp" "$out"
done

echo "Done."
