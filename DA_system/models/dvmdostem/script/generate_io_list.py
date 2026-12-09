#!/usr/bin/env python
import os
import shutil

# Define output directory and ensemble size
DATADIR = '/home/cchang/dvmdostem-workflows/bonanzacreeklter_testbed' # output directory
BKGDDIR = 'bkgd'          # model ens bkgd directory
ANALDIR = 'anal'          # model analysis ens directory
ensnum = 40
infile = 'restart_input.txt'    # input file name list
outfile = 'restart_output.txt'  # output file name list

# open a text file to write on ensemble INPUT file list
with open(infile, 'w') as f:
    # loop over ensembles
    for ens in range(1, ensnum + 1):
        # define filename
        filename = f"{BKGDDIR}/model_bkgd_{ens:02d}.nc"
        # write out filename
        f.write(filename + '\n')

print(f" file {infile} has been generated!")

# open a text file to write on ensemble file names
with open(outfile, 'w') as f:
    # loop over ensembles
    for ens in range(1, ensnum + 1):
        # define filename
        filename = f"{ANALDIR}/model_anal_{ens:02d}.nc"
        # write out filename
        f.write(filename + '\n')

print(f" file {outfile} has been generated!")


# move to EXP directory
dest= f"{DATADIR}/{infile}"
shutil.move(infile, dest)

print(f" file {infile} move to {dest}")

dest= f"{DATADIR}/{outfile}"
shutil.move(outfile, dest)

print(f" file {outfile} move to {dest}")

