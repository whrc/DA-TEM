# Running a DA-TEM ensemble assimilation experiment

These scripts run DVM-DOS-TEM ensemble members through a sequence of observation dates. At each date, the models pause. DART combines their forecasts (the **background**) with observations to estimate updated states (the **analysis**). DA-TEM writes one updated state file per member, then resumes the models. See the [model interface and converters](../DA_system/README.md) for what is exchanged.

![TEM forecasts pass through tem_to_dart to the DART filter. Observations enter the filter, and dart_to_tem returns the analysis to each ensemble member before it resumes.](../docs/da-cycle.svg)

The checked-in [driver](run_ensemble_pipe.py) is configured for **CA Aspen, 40 members, community type 65, and 109 annual July cycles (1902–2010)**. Those are driver settings, not defaults shared by all scripts. Most paths, dates, and ensemble sizes are constants near the top of the individual files, not command-line options.

## 1. Prepare the experiment

Use a Linux environment with Bash, Python 3, and NCO (`ncap2`, `ncea`). NumPy is needed for SLA perturbations. Each member needs a `dvmdostem` executable that supports the pause/resume protocol. The DA update also needs built `tem_to_dart`, `filter`, and `dart_to_tem` executables; see the [DART build scripts](../DA_system/models/dvmdostem/work/).

Set `EXPDIR` to the experiment directory in the driver and adjust the paths in each helper you use. In particular, change `RESUME_DA_SCRIPT` and, for forecast-only runs, `RESUME_FCST_SCRIPT` to point to the scripts in **this checkout**. The committed driver points to the author's home directory.

Paths below are relative to `EXPDIR`. Prepare these inputs before starting the driver:

- `ens01/` … `ens40/`: runnable model directories, each with `dvmdostem`, `config/`, `parameters/`, and `output/`. The DA updater also reads `ens01/run-mask.nc`.
- `config_template/config_DA.js`: the driver copies this over each member's `config/config.js` at startup. Place the matching pause schedule in each member's configuration; the driver's schedule-copy line is commented out.
- `config_DA/input.nml.inf112` and `config_DA/model_to_dart.nml`: the selected DART and converter settings. Match the ensemble size to the driver. The update script edits `input_date` on line 17 of the converter namelist; check that line if using another template.
- `restart_input.txt` and `restart_output.txt`: DART's member-file lists. The [list generator](../DA_system/models/dvmdostem/script/generate_io_list.py) writes these; set its destination and ensemble size first.
- `obs/LAI_biomass_july/obs_lai_agb.YYYYMMDD`: one DART observation sequence per cycle for leaf area index and above-ground biomass. For example, the first July cycle reads `obs_lai_agb.19020701`. A [synthetic observation generator](../DA_system/models/dvmdostem/script/generate_obs_sequence.sh) is available separately.

## 2. Set the schedule, parameters, and initial states

1. **Schedule the pauses.** [`generate_DA_timesteps.py`](generate_DA_timesteps.py) writes `DA_timesteps_LAI.csv` for transient model years 1–109. It defaults to a Bonanza Creek output path and `month = 0` (January). For the driver's July experiment, change the output path and use `month = 6`, `day = 0` in the model CSV; the driver uses `RMONTH = "07"` and the updater uses calendar day `01`.
2. **Prepare the vegetation parameters.** [`copy_ens_data.sh`](copy_ens_data.sh) copies a common `cmt_dimvegetation.txt` into each member; it does not archive outputs. If using a perturbed ensemble, [`perturb_sla.py`](perturb_sla.py) draws specific leaf area (SLA) values for active plant functional types, saves the parameter files in `config_para/SLA_ensembles/`, and overwrites each member's parameter file. Running the common-copy step afterward would erase those differences. The perturbation script does not set a random seed; retain the generated files to reproduce the same ensemble.
3. **Choose a source of equilibrium restarts.** [`init_dvmdostem_ensfcst.sh`](init_dvmdostem_ensfcst.sh) runs the pre-run and equilibrium stages with member-specific climate years. Its active configuration expects prepared member directories, member-specific SLA files, and a climate-start-year list. Alternatively, [`init_ens_data.sh`](init_ens_data.sh) copies existing `noDA_EXP/ensNN/restart-eq.nc` files into `ensNN/output/`. That helper currently contains a stray standalone `restart-eq.nc` command before the copy loop; remove or comment out that line in your run copy.

## 3. Run and check a cycle

Once the paths and inputs above are set, launch the driver from the repository root:

```bash
python3 DA_scripts/run_ensemble_pipe.py
```

The driver starts one model process per member. It waits until **every** `ensNN/output/model_pause.txt` exists, then calls [`update_DA_statefile.sh`](update_DA_statefile.sh) with `NENS YEAR MONTH EXPDIR`. For the first example cycle, the updater:

1. Saves each member's `output/DA_statefile.nc` as `output/bkgd_1902.nc` and runs `tem_to_dart` on that background.
2. Runs DART `filter` with the July 1 observation sequence.
3. Runs `dart_to_tem` on each analysis, carries forward fields not updated by DA, and replaces that member's `output/DA_statefile.nc`.

The driver then renames each pause marker to `model_pause_1902.txt` and sends `c` through each member's named pipe to resume it. For a **forecast-only control**, select the [`update_fcst_statefile.sh`](update_fcst_statefile.sh) call **instead of** the DA call in the driver. It saves the background and fills restart fields from TEM without observations or `filter`; it takes the same four arguments.

To check the first cycle, look for `bkgd/model_bkgd_01_19020701.nc`, `anal/model_anal_01_19020701.nc`, and `mean/obs_seq_190207.final`. The filter log is `work_onesite_CA_Aspen/DA_lai_agb_1902.log`; each member also has a `model.log`. The driver does not check the update helper's return code before resuming, so a “cycle completed” message alone does not confirm that assimilation succeeded.

## 4. Archive outputs and calculate means

- [`archive_ens_outputs.sh`](archive_ens_outputs.sh) **moves** selected outputs, restarts, and background snapshots into `OUTDIR/ensNN/`. With `RUNDA=true`, it also moves DA products and copies the namelists. Before archiving a DA run, create `OUTDIR/DA/` at the configured destination: the script currently tests `ture` instead of `true` when creating it.
- [`compute_ensmean.sh`](compute_ensmean.sh) uses `ncea` to average archived `ens*/bkgd_YEAR.nc` files into `mean/bkgd_mean_YEAR0701.nc`. Point its `EXPDIR` at the archive (the default is `noDA_EXP`), create its `mean/` directory, and check that all expected members are present. This is a **background** mean; the DA updater separately writes `anal/analysis_mean_YYYYMMDD.nc`.
- [`cleanup_testbed.sh`](cleanup_testbed.sh) **deletes** matching monthly and yearly spin-up/transient outputs, pause markers, and `DA_statefile.nc` in each member's `output/`. Use it only when those working files are no longer needed; it is not part of an assimilation cycle.
