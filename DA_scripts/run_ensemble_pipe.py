#!/usr/bin/env python3
# This script runs sequential DA cycling
# created by Chu-Chun Chang

import os
import time
import subprocess
import sys
import shutil

## Define Directories
#EXPDIR = "/home/cchang/dvmdostem-workflows/bonanzacreeklter_onesite_2010"      # Base directory containing the ensemble directories
#EXPDIR = "/home/cchang/dvmdostem-workflows/Toolik_onesite_2010"
#EXPDIR = "/home/cchang/dvmdostem-workflows/CA_onesite_2010"
#EXPDIR = "/home/cchang/dvmdostem-workflows/trail_valley_onesite_2010"
#EXPDIR = "/home/cchang/dvmdostem-workflows/MurphyDome_onesite_2010"
EXPDIR = "/home/cchang/dvmdostem-workflows/CA_Aspen_onesite_2010"


nens = 40                            # Number of ensembles (ens01 to ens40)
PAUSE_FILE = "model_pause.txt"       # File indicating the model is paused

RESUME_DA_SCRIPT = "/home/cchang/scripts/DA_scripts/update_DA_statefile.sh"  # Script to run DA
RESUME_FCST_SCRIPT = "/home/cchang/scripts/DA_scripts/update_fcst_statefile.sh"  # Script to continue fcst

CONFIG_TEMPLATE=os.path.join(EXPDIR,"config_template")
CONFIG_FILENAME="config_DA.js"

## Model Running Settings
#fcmt=5   # community type (Toolik)
#fcmt=50  # community type (Trail Valley)
#fcmt=69   # community type (CA)
#fcmt=3     # community type (Murphy Dome)
fcmt=65    # communty type(CA_Aspen)

TY = 110  # transient running years 
MODEL_FLAG = f"--force-cmt {fcmt} -l fatal --restart-run -p 0 -e 0 -s 10 -t {TY} -n 0 --no-output-cleanup"  
NYEARS = 109  # Number of cycles
RMONTH = "07"   # running month
MAX_RETRIES = 20 # Maximum retries before exiting (e.g., 60 retries = 5 minutes if retry interval is 5 seconds)

# Function to initialize all ensembles (start them once at the beginning)
def initialize_ensembles():
    processes = []
    pipes = []
    
    for i in range(1, nens + 1):
        cens = f"ens{i:02d}"
        dir_path = os.path.join(EXPDIR, cens) # ensemble directory
        output_dir = os.path.join(dir_path, "output")
        pipe_path = os.path.join(dir_path, f"pipe_{i}")

        # copy configuration files
        destination = os.path.join(dir_path,"config")
        config_file = os.path.join(CONFIG_TEMPLATE, CONFIG_FILENAME)
        time_file = os.path.join(CONFIG_TEMPLATE, "DA_timesteps_LAI.csv")
        shutil.copy(config_file, os.path.join(destination, "config.js"))
        #shutil.copy(time_file, os.path.join(destination, "DA_timesteps_LAI.csv"))
        #shutil.copy(os.path.join(CONFIG_TEMPLATE,"output_spec.csv"),os.path.join(destination,"output_spec.csv"))

        # Create a named pipe for this process
        if not os.path.exists(pipe_path):
            os.mkfifo(pipe_path)
        pipes.append(pipe_path)

        # Start the dvmdostem process in the background with the named pipe
        process = subprocess.Popen(
            f"(tail -f {pipe_path} | ./dvmdostem {MODEL_FLAG}) > {os.path.join(dir_path, 'model.log')}",
            shell=True, cwd=dir_path, executable='/bin/bash'
        )
        processes.append((process, output_dir, pipe_path))
        print(f"Started dvmdostem for ensemble {i} in {dir_path} with PID {process.pid}")
    
    return processes, pipes

# Function to check if all ensembles are paused, with a maximum retry limit
def all_processes_paused(directories, year, max_retries=MAX_RETRIES):
    retry_count = 0
    
    while retry_count < max_retries:
        all_paused = True
        for output_dir in directories:
            if not os.path.exists( os.path.join(output_dir, PAUSE_FILE)):
                all_paused = False
                break            
        if all_paused:
            return True  # All processes are paused
        
        # Wait and increment retry count
        retry_count += 1
        print(f"Waiting for processes to pause... Retry {retry_count}/{max_retries}")
        time.sleep(10)

    # If max retries reached, exit the script with an error
    print("Error: Processes did not reach pause state within the maximum retry limit.", file=sys.stderr)
    sys.exit(1)  # Exit the script with an error status


# Function to resume all ensembles by sending 'c' through each pipe
def resume_ensembles(processes):
    for process, output_path, pipe_path in processes:
        try:
            with open(pipe_path, 'w') as pipe:
                pipe.write("c\n")  # Send 'c' to resume the process via the pipe
            print(f"Resumed process in {output_path}")
        except BrokenPipeError:
            print(f"Warning: Process in {output_path} has terminated unexpectedly.")

# Function to clean up pipes and processes on exit
def cleanup(pipes, processes):
    print("Cleaning up...")
    for pipe in pipes:
        try:
            os.remove(pipe)
        except FileNotFoundError:
            pass
    for process, _, _ in processes:
        process.terminate()
        process.wait()

# Main function to run the yearly cycles
def run_yearly_cycles():
    # Initialize all ensembles (only done once)
    processes, pipes = initialize_ensembles()
    directories = [output_path for _, output_path, _ in processes]

    time.sleep(10)

    try:
        for year in range(1, NYEARS + 1):
            
            cyear=year+1901
            print(f"Starting year {cyear}...")

            # Step 2: Wait for all processes to pause
            print("Waiting for all ensembles to reach the pause state...")

            if not all_processes_paused(directories, year, max_retries=MAX_RETRIES):
                print(f"Error: Year {year} - failed to pause all ensembles within maximum retries.", file=sys.stderr)
                sys.exit(1)

            print(f"All ensembles are paused for year {year}.")

            # Step 3: Run the script to prepare new initial conditions
            print("Collecting data and preparing new initial conditions...")
            subprocess.run(["bash", RESUME_DA_SCRIPT, str(nens), str(cyear), str(RMONTH), EXPDIR])
            #subprocess.run(["bash", RESUME_FCST_SCRIPT, str(nens), str(cyear), str(RMONTH), EXPDIR])

            #if (cyear >= 1990):
            #    print(f"Run DA, year = {cyear}...")
            #    subprocess.run(["bash", RESUME_DA_SCRIPT, str(nens), str(cyear), str(RMONTH), EXPDIR])
            #else:
            #    print(f"Run FCST, year = {cyear}...")
            #    subprocess.run(["bash", RESUME_FCST_SCRIPT, str(nens), str(cyear), str(RMONTH), EXPDIR])

            # Step 4: Rename model pause files to model_pause_{year}.txt in each output directory
            for output_dir in directories:
                original_pause_file = os.path.join(output_dir, "model_pause.txt")
                renamed_pause_file = os.path.join(output_dir, f"model_pause_{cyear}.txt")
                if os.path.exists(original_pause_file):
                    os.rename(original_pause_file, renamed_pause_file)
                    print(f"Renamed pause file for {output_dir} to {renamed_pause_file}")  

            # Step 5: Resume all processes
            print("Resuming all ensembles...")
            resume_ensembles(processes)

            print(f"Year {cyear} completed.")

        print("All cycles completed for all ensembles.")

    finally:
        cleanup(pipes, processes)

# Run the yearly cycles
if __name__ == "__main__":
    run_yearly_cycles()
