# OceanBioME: Fast and Flexible Ocean Biogeochemical Modelling for mCDR Verification 
This repo contains details about the OceanBioME and Carbonanigans as presented at AGU26. Details are below for the global historical biogeochemical run and OAE experiments, and the regional OAE experiments.
A paper describing the spin-up and validation is in prep.

## Model information
Carbonanigans is a global ocean-sea ice biogeochemical model based on [Oceananigans](https://github.com/CliMA/Oceananigans.jl) + [ClimaSeaIce](https://github.com/CliMA/ClimaSeaIce.jl) + [OceanBioME](https://github.com/OceanBioME/OceanBioME.jl) + [NumericalEarth](https://github.com/NumericalEarth/NumericalEarth.jl).
Currently we have a validated 1° historical run following pre industrial spin-up with an implicit productivity biogeochemistry (from OceanBioME).
The 1° run is forced with [JRA55-do](https://doi.org/10.1016/j.ocemod.2018.07.002) and the [GCB](https://doi.org/10.5194/essd-18-3211-2026) atmospheric carbon dioxide.

The biogeochemistry primarily from the [MITgcm BGC](https://globalchange.mit.edu/sites/default/files/MITJPSPGC_Rpt122.pdf) lineage with [MARBL](https://doi.org/10.1029/2021MS002647) inorganic cycling implemented in OceanBioME. 
<img width="5432" height="3090" alt="image" src="https://github.com/user-attachments/assets/20b265dd-184f-4b1a-8cf5-0325a9e6d9f3"/>

The 1° model uses the ORCA1 grid which is nominally a 1 degree tri-polar grid with refinements to 1/3° at the equator
Vertically we use 100 z* levels with 1.5m vertical spacing at the surface stretching by 7.49% for each level.

The ocean component represents unresolved eddies with the IsopycnalSkewSymmetricDiffusivity (GM/Redi), uses the [CATKE](https://doi.org/10.1029/2024MS004522) vertical mixing scheme, and includes is stabilised with a weak biharmonic viscosity.
The sea ice solves the elastic-viscous-plastic rheology, and uses a zero-layer slab thermodynamics with condition through ice and snow over four thickness categories.
Fluxes (momentum, heat, freshwater) are parameterised with the [Large and Yeager](https://doi.org/10.5065/D6KK98Q6) bulk formula.

## Spin-up and initialization
Physics: the model was first spun up with only the physics for 6xJRA55-do cycles (1958 through 2017), followed by 3x repeat year 1958 through 1969. 
These runs were initialised from WOA23 temperature and salinity and from rest. Sea ice was initialised from ECCO reanalysis.
Biogeochemistry: following physics spin up biogeochemistry was added and the 1958 through 1969 period was looped a further 14 times with pre industrial atmospheric carbon dioxide concentrations (284.32ppm) with the physics reset at the start of each cycle.
The pre-industrial spin-up was initialised from WOA23 for phosphate and oxygen, GLODAPv2 for alkalinity and DIC (pre industrial), [iron climatology](https://doi.org/10.3389/fmars.2022.837183), ligands at 3 mol L/mol Fe, and DOP from CESM2. 
The model was then run forward using the GCB atmospheric CO2 (1804 to 1997) with the same physics loop until June 1958 after which JRA55-do was used.
At the end of the JRA55-do period we transition to ERA5 with corrections to humidity, short wave and long wave radiation, and air temperature to match JRA55-do for the overlapping 2000 through 2019 period.
Freshwater (rivers and iceberg calving) are supplied by JRA55-do throughout (looping the first and last year for the extra years).

## Biogeochemical forcing
Rivers carry PO4, DIC, Alk, and iron.
Iron is supplied at a constant 0.01mmolFe/m3
Other loads broadly follow the RivR2O loads ([Lacroix et al. 2020](https://doi.org/10.5194/bg-17-55-2020)) with corrections to several rivers which were incorrectly integrated.
Freshwater (rivers etc., precipitation, evaporation) change the volume of the cell and therefore dilute/concentrate biogeochemical tracers.
Organic matter is buried on the floor following [Dunne 2007](https://doi.org/10.1029/2006GB002907) where higher flux results in a higher burial fraction, and the remainder is instantly remineralised.
Calcium carbonate is entirely buried when the calcite saturation exceeds 0.8 following [Long et al. (2021)](https://doi.org/10.1029/2021MS002647).
The atmospheric CO₂ concentration follows the GCB which uses ice core fits before 1958 ([Joos and Spahni, 2008](https://doi.org/10.1073/pnas.0707386105)), Mauna Loa ([Keeling, 1976](https://doi.org/10.3402/tellusa.v28i6.11322)) from 1958 to 1979 (corrected up by 0.667ppm), and then NOAA's global mean ([Lan et al., 2025](https://doi.org/10.15138/9N0H-ZH07)) from 1979 onwards.
