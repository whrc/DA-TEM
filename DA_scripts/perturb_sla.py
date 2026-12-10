#!/usr/bin/env python3
# ======================================================================
# Script: perturb_sla.py
#
# This script perturbs sla for target CMT and outputs N ensemble files 
#
# Author: Chu-Chun Chang    @ Apr 2025
# ======================================================================

import os
import re
import numpy as np

# === USER SETTINGS ===
#exp_dir = "/home/cchang/dvmdostem-workflows/bonanzacreeklter_onesite_2010"
#exp_dir = "/home/cchang/dvmdostem-workflows/Toolik_onesite_2010"
#exp_dir = "/home/cchang/dvmdostem-workflows/CA_onesite_2010"
#exp_dir = "/home/cchang/dvmdostem-workflows/trail_valley_onesite_2010"
#exp_dir ="/home/cchang/dvmdostem-workflows/MurphyDome_onesite_2010"
exp_dir = "/home/cchang/dvmdostem-workflows/CA_Aspen_onesite_2010"

input_file = f"{exp_dir}/config_para/origin_parameters/cmt_dimvegetation.txt"  # Full parameter file with all CMTs
#input_file = f"{exp_dir}/config/parameters/cmt_dimvegetation.txt"
#target_cmt = "CMT69"                  # The CMT block to perturb
#target_cmt = "CMT50"                  # The CMT block to perturb
#target_cmt = "CMT03"
target_cmt = "CMT65"                  # The CMT block to perturb
nens = 40                             # Number of ensemble members
perturb_std_ratio = 0.10              # 10% Gaussian noise
output_dir = f"{exp_dir}/config_para/SLA_ensembles"       # Where to save output files

# === CREATE OUTPUT FOLDER IF NEEDED ===
os.makedirs(output_dir, exist_ok=True)

# === LOAD THE ORIGINAL FILE LINES ===
with open(input_file, 'r') as f:
    original_lines = f.readlines()


# === LOOP THROUGH ENSEMBLES ===
for ens in range(1, nens + 1):
    lines = original_lines.copy()
    print(f" =========== Ensemble {ens} =========== ")
    in_target = False
    active_pfts = []

    for i, line in enumerate(lines):
        # Look for the start of the target CMT block
        if line.strip().startswith(f"// {target_cmt}"):
            in_target = True
            continue

        # Extract vegfrac to determine active PFTs 
        if in_target and "// vegfrac:" in line:
            numbers = list(map(float, re.findall(r"[-+]?\d*\.\d+|\d+", line)))
            active_pfts = [idx for idx, val in enumerate(numbers) if val != 0.0]
            #print(f"{active_pfts}")

        # If inside the target block and find SLA line
        if in_target and "// sla:" in line:
            # Step 1: Extract numbers from the line using regex
            sla_values = list(map(float, re.findall(r"[-+]?\d*\.\d+|\d+", line.split("//")[0])))

            # Step 2: Apply 10% Gaussian perturbation
            perturbed_sla = []
            for idx, val in enumerate(sla_values):
                if idx in active_pfts and val != 0.0:
                    noise = np.random.normal(0, perturb_std_ratio * val)
                    new_val = max(val + noise, 0.0)
                else:
                    new_val = 0.0
                # Format: "0.0" for zero; otherwise, 6 decimal places
                if new_val == 0.0:
                    formatted = f"{'0.0':<5}"  # left-align the string "0.0" in 13-character space
                else:
                    formatted = f"{new_val:<10.5f}"  # left-align the float with 6 decimal places
                
                perturbed_sla.append(formatted)

            print(f"old value = {sla_values}")
            print(f"new value = {perturbed_sla}")


            # Step 3: Format back to text line
            comment = line.split("//")[1] if "//" in line else ""
            spacing = "   ".join(perturbed_sla).ljust(80)

            # Step 4: Replace the original SLA line
            lines[i] = f"{' ' * 8}{spacing}          //{comment.strip()}\n"
            #lines[i] = f"{spacing}          //{comment.strip()}\n"
            break

        # Stop when another CMT block is encountered
        if in_target and line.strip().startswith("// CMT") and not line.strip().startswith(f"// {target_cmt}"):
            break

    # === SAVE TO ENSEMBLE FILE ===
    output_file = os.path.join(output_dir, f"{target_cmt}_SLA_ens{ens:03d}.txt")
    with open(output_file, 'w') as f:
        f.writelines(lines)

    # ==== replace the parameter file with perturbed one 
    ens_name = f"ens{ens:02d}"
    target_path = os.path.join(exp_dir, ens_name, "parameters", "cmt_dimvegetation.txt")
    with open(target_path, 'w') as f:
        f.writelines(lines)

    print(f"Saved: {target_path}")

