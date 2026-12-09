#!/bin/bash
#
# Simple script to grep the obs value in obs_seq.out
#


OBSDIR=~/dvmdostem-workflows/CA_Aspen_onesite_2010/obs/LAI_biomass_july
DAVAR=lai
#DAVAR=agb

# Define the range of years
start_year=1902  # Replace with your starting year
end_year=2010    # Replace with your ending year

# Output file to store results
output_file=${OBSDIR}/observations_output_${DAVAR}.txt
> "$output_file"  # Clear the output file if it exists


cd $OBSDIR/

# Loop over each year
for year in $(seq "$start_year" "$end_year"); do
  # Define the observation file name
  obs_file="obs_lai_agb.${year}0701"

  # Check if the file exists
  if [ -f "$obs_file" ]; then
    # Extract the value from line 13
     #observation_value=$(sed -n '13p' "$obs_file") #agb
     observation_value=$(sed -n '25p' "$obs_file") #lai

    # Write the year and observation value to the output file
    echo "$year $observation_value" >> "$output_file"
    echo "$observation_value"
  else
    echo "Warning: File $obs_file not found." >> "$output_file"
  fi
done
