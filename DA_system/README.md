# DA-TEM: ensemble data assimilation for DVM-DOS-TEM

Chu-Chun Chang developed the TEM-specific integration in [DA-TEM](https://github.com/whrc/DA-TEM).
It connects the DVM-DOS-TEM ecosystem model to NCAR’s [Data Assimilation Research Testbed (DART)](https://github.com/NCAR/DART).
For example, DART can compare an above-ground biomass observation with the sum of modeled leaf and stem carbon. DA-TEM then returns the updated vegetation state to TEM for the next model run.

## Follow an assimilation cycle

1. **TEM to DART.** [`tem_to_dart.f90`](models/dvmdostem/tem_to_dart.f90) reads TEM vegetation carbon and structural nitrogen and separates each into leaf, stem, and root pools for DART.
2. **Assimilate observations.** [`model_mod.f90`](models/dvmdostem/model_mod.f90) tells DART how to locate and interpolate TEM state variables. The [land observation operator](observations/forward_operators/obs_def_land_mod.f90) defines the biomass calculation.
3. **DART to TEM.** [`dart_to_tem.f90`](models/dvmdostem/dart_to_tem.f90) writes vegetation carbon and leaf area index to the TEM state file. Namelist settings control optional nitrogen and specific leaf area updates.

The [work directory](models/dvmdostem/work/) contains build scripts and namelists.
The [experiment scripts](models/dvmdostem/script/) show how to generate observations, test the converters, and run a single assimilation cycle. Set their experiment paths for your machine before running them.
For the ensemble filter and other shared DART components, see the [upstream DART documentation](https://dart-documentation.readthedocs.io/en/latest/).

## Credit and licensing

When reporting results, cite **Chu-Chun Chang, DA-TEM: Data assimilation for DVM-DOS-TEM** and include the [repository](https://github.com/whrc/DA-TEM) and the tag or commit you used. Cite the underlying framework separately: *The Data Assimilation Research Testbed* [Software], UCAR/NCAR/CISL/DAReS, [doi:10.5065/D6WQ0202](https://doi.org/10.5065/D6WQ0202).

See [DA-TEM licensing and attribution](LICENSING.md) for the distinction between the project’s MIT license and the Apache 2.0 license on DART-derived code.
