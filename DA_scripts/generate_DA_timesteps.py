#!/usr/bin/env python3
# This script runs sequential DA cycling

import os
import csv

# Parameters you can customize
x = 0
y = 0
stage = 'tr'
month = 0 # month 0 = January, 6 = July
day = 0
x1 = 1    # Starting year
x2 = 109   # Ending year

# output directory
output_dir = '/home/cchang/dvmdostem-workflows/bonanzacreeklter_onesite/config'


# Output CSV file name
output_file = 'DA_timesteps_LAI.csv'

# Open CSV file and write header + data
output = os.path.join(output_dir,output_file)
with open(output, mode='w', newline='') as file:
    writer = csv.writer(file)

    # Write header
    writer.writerow(['//x', 'y', 'stage', 'year', 'month', 'day'])

    # Loop over years and write rows
    for year in range(x1, x2 + 1):  # Inclusive loop
        writer.writerow([x, y, stage, year, month, day])

print(f"{output_file} has been generated with years {x1} to {x2}.")
