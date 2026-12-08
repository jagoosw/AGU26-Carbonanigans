# Carbonanigans: Fast and Flexible Ocean Biogeochemical Modelling for mCDR Verification
This repo contains details about the OceanBioME and Carbonanigans as [presented at AGU26](https://agu26.ipostersessions.com/default.aspx?s=8D-C9-E3-39-65-3A-BC-38-6B-5A-A6-91-3C-DD-9C-ED&guestview=true). Details are below for the global historical biogeochemical run and OAE experiments, and the regional OAE experiments.
A paper describing the spin-up and validation is in prep.
The current Carbonanigans global ocean configurations can be found [here](https://github.com/jagoosw/Carbonanigans.jl) (work in progress so liable to changes). 
Restart files available soon.
But first movies...

**Content**
- Movies: historical carbon uptake, global and regional OAE releases
- Model description
- Model spin up and initialisation
- Model BGC forcing
- Regional model setup
- Code availability

## Historical carbon uptake
[![Video Title](https://img.youtube.com/vi/uEftoHrGtC8/maxresdefault.jpg)](https://www.youtube.com/watch?v=uEftoHrGtC8)

## OAE release
### Global


https://github.com/user-attachments/assets/0aea4d8e-9907-4b0a-80f7-8e839db57f70



https://github.com/user-attachments/assets/f1e65b44-b62c-48b5-ae1c-aedb07b4ecf0



https://github.com/user-attachments/assets/b1df66ad-35e1-4ee8-ba9f-c2fa37718886

<img width="2400" height="1800" alt="image" src="https://github.com/user-attachments/assets/23a280a8-2dde-4dd6-896b-bbb14b0dccfa" />

### Regional
https://github.com/user-attachments/assets/654cd7db-b335-485b-add5-fd6e3f867124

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

**Physics-only spin-up**
- Initialised from WOA23 temperature and salinity, from rest; sea ice from ECCO reanalysis.
- 6 × JRA55-do cycles (1958–2017), followed by 3 × repeat-year 1958–1969.

**Biogeochemical spin-up (pre-industrial)**
- Biogeochemistry added after the physics spin-up.
- 1958–1969 looped a further 14 times with pre-industrial atmospheric CO₂ (284.32 ppm), with the physics reset at the start of each cycle.
- Initial conditions:
  - Phosphate and oxygen: WOA23
  - Alkalinity and DIC (pre-industrial): GLODAPv2
  - Iron: [climatology](https://doi.org/10.3389/fmars.2022.837183)
  - Ligands: 3 mol L / mol Fe
  - DOP: CESM2

**Historical run**
- Run forward with GCB atmospheric CO₂ (1804 to 1997) using the same physics loop until June 1958, after which JRA55-do is used.
- At the end of the JRA55-do period we transition to ERA5, with corrections to humidity, short-wave and long-wave radiation, and air temperature to match JRA55-do over the overlapping 2000–2019 period.
- Freshwater (rivers and iceberg calving) is supplied by JRA55-do throughout (looping the last year for the ERA5 period).

## Biogeochemical forcing

**Rivers**
- Carry PO₄, DIC, alkalinity, and iron.
- Iron is supplied at a constant 0.01 mmol Fe/m³.
- Other loads broadly follow the RivR2O loads ([Lacroix et al. 2020](https://doi.org/10.5194/bg-17-55-2020)), with corrections to several rivers that were incorrectly integrated.

**Seafloor burial**
- Organic matter: buried following [Dunne 2007](https://doi.org/10.1029/2006GB002907), where higher flux gives a higher burial fraction; the remainder is instantly remineralised.
- Calcium carbonate: entirely buried when calcite saturation exceeds 0.8, following [Long et al. (2021)](https://doi.org/10.1029/2021MS002647).

**Atmospheric CO₂**
- Follows the GCB, which uses:
  - Ice core fits before 1958 ([Joos and Spahni, 2008](https://doi.org/10.1073/pnas.0707386105))
  - Mauna Loa ([Keeling, 1976](https://doi.org/10.3402/tellusa.v28i6.11322)) from 1958 to 1979 (corrected by +0.667 ppm)
  - NOAA global mean ([Lan et al., 2025](https://doi.org/10.15138/9N0H-ZH07)) from 1979 onwards

## Regional model

**California Current at 1/48° (≈ 2 km)** 
- Domain: 30–48°N, 134–115.5°W on a regular lat-lon grid (Δy = 2.3 km, Δx = 1.5–2.0 km), with 42 vertical levels (exponentially stretched to 5500 m) and ETOPO bathymetry.
- Open west, south and north boundaries with GLORYS daily T, S, velocity and sea-surface height (oblique radiation, Flather conditions, and a sponge layer); BGC boundaries fixed at the initial state.
- Forced with JRA55-do atmosphere, radiation and rivers (Columbia spread over a 0.25° footprint), with weak surface salinity restoring to WOA; CATKE vertical mixing; 4-minute time step on a single H100.
- Same MITgcm-DIC biogeochemistry as the global model, run for a 2010 spin-up and then 2011 with six 1 Tmol alkalinity releases at coastal sites (Columbia River, Cape Blanco, Cape Mendocino, Monterey Bay, Point Conception, San Diego), each tracked in its own carbonate system against a reference.

# Code availability
We are preparing a paper describing this model which will accompany a stable release and restart checkpoints. The current progress is available in [Carbonanigans.jl](https://github.com/jagoosw/Carbonanigans.jl/pull/4). Please get in touch if you want to run the model right now for updates. My email is jago.strong-wright@yale.edu.  

The model is built with [Oceananigans](https://github.com/CliMA/Oceananigans.jl), [ClimaSeaIce](https://github.com/CliMA/ClimaSeaIce.jl), [NumericalEarth](https://github.com/NumericalEarth/NumericalEarth.jl), and [OceanBioME](https://github.com/OceanBioME/OceanBioME.jl). A stable 1 degree OMIP setup is available in [ClimaOcean](https://github.com/CliMA/ClimaOcean.jl).
