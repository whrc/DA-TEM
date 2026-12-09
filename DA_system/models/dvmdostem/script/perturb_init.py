#!/usr/bin/env python3

import netCDF4 as nc
import numpy as np
import shutil
import os

# File paths
restart_dir ='/home/cchang/DART/DA-TEM/DA_system/models/dvmdostem/work/exp02/bkgd'
da_dir ='/home/cchang/DART/DA-TEM/DA_system/models/dvmdostem/work/exp03'
tmp_file ='../work/DA_statefile.nc'

# define ensembles
ensize = 40


## Loop over each ensemble
for n in range(1, ensize+1):
    # File paths
    restart_file = f"{restart_dir}/model_bkgd_{n:02d}.nc"
    da_file = f"{da_dir}/DA_statefile_{n:02d}.nc"

    print(f"Processing ensemble {n:02}")
    print(f"  Reading from : {restart_file}")
    print(f" perturbing as : {da_file}")

    # Copy the template file to create DA_statefile_{nn}.nc
    if os.path.exists(da_file):
        os.remove(da_file)  # Remove existing file to ensure fresh copy
    print(f"Copied {tmp_file} to {da_file}")    
    shutil.copy(tmp_file, da_file)

    # Open the restart_{nn}.nc file in read mode
    with nc.Dataset(restart_file, 'r') as restart_ds:
        # Open the DA_statefile_{nn}.nc in append mode (so we can modify it)
        with nc.Dataset(da_file, 'a') as da_ds:
            # Read the LAI variable from restart_{nn}.nc (assuming it's named 'LAI')
            restart_lai = restart_ds.variables['lai'][:]
            restart_vegc = restart_ds.variables['vegc'][:]

            # The LAI dimensions in restart_{nn}.nc are (10, 10, 10)
            # Extract the (1, 1, pft) slice for use in DA_statefile_{nn}.nc
            
            lai_slice = restart_lai[0, 0, :]  # Extract the slice
            vegc_slice = restart_vegc[0, 0, :, :] # Extract the (1, 1, pftpart, pft)

            # Read the LAI variable in DA_statefile_{nn}.nc (assuming it's named 'LAI')
            da_lai = da_ds.variables['TEM_LAI']  # Replace <DA_LAI_varname> with actual name
            da_vegc = da_ds.variables['TEM_VEGC']

            # Check the shape of the target variable
            print(f"Shape of target LAI in DA_statefile: {da_lai.shape}")
            print(f"Shape of target VEGC in DA_statefile: {da_vegc.shape}")

            # Replace the slice (1, 1, :, 1) in DA_statefile_{nn}.nc with the extracted LAI
            da_lai[0, :, 0, 0] = lai_slice
            da_vegc[0, :, :, 0, 0] = vegc_slice
            #
            print(f"  Replaced LAI slice in DA_statefile_{n:02d}.nc\n")

print(f"Successfully processed {ensize} ensembles.")
