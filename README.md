# OceanBioME: Fast and Flexible Ocean Biogeochemical Modelling for mCDR Verification 

## Model information
Carbonanigans v1, paper in prep. Biogeochemistry primarily from the MITgcm BGC (https://globalchange.mit.edu/sites/default/files/MITJPSPGC_Rpt122.pdf) lineage with MARBL inorganic cycling (https://doi.org/10.1029/2021MS002647) implemented in OceanBioME. Physics is Oceananigans with ClimaSeaIce, JRA55 atmosphere (transition to ERA5 post 2018), NumericalEarth coupling, paper in prep. 

## Model dimensions
Horizontally we use the eORCA1 grid which is nominally a 1 degree tri-polar grid with refinements to 1/3 degrees at the equator.
Vertically we use 100 z* levels with 1.5m vertical spacing at the surface stretching by 7.49% for each level.
We step the model with 90 minute timesteps (300 barotropic substeps).
We re-grid to the base grid (1.5m stretched 7.49% each level) and horizontally re-grid conservatively re-grid to 1x1 degree (ConservativeRegriding.jl).
Native ocean surface area:, native ocean volume ().

## Spin-up and initialization
Physics: the model was first spun up with only the physics for 6xJRA55-do cycles (1958 through 2017), followed by 3x repeat year 1958 through 1969. These runs were initialised from WOA23 temperature and salinity and from rest. Sea ice was initialised from [].
Biogeochemistry: following physics spin up biogeochemistry was added and the 1958 through 1969 period was looped a further 14 times with pre industrial atmospheric carbon dioxide concentrations (284.32ppm) with the physics reset at the start of each cycle. The pre-industrial spin-up was initialised from WOA23 for phosphate and oxygen, GLODAPv2 for alkalinity and DIC (pre industrial), https://doi.org/10.3389/fmars.2022.837183 iron climatology, ligands at 3 mol L/mol Fe, and DOP from CESM2. The model was then run forward using the GCB atmospheric CO2 (1804 to 1997) with the same physics loop until June 1958 after which JRA55-do was used.

## Model forcing
The JRA55-do atmospheric forcing is used until 2017 when the product ends. We then switch to ERA5 with correction to humidity, short wave and long wave radiation, and air temperature to derived to correct ERA5 to JRA55 for the 2000 through 2019 period.
Freshwater (rivers and iceberg calving) are supplied by JRA55-do.
Rivers carry PO4, DIC, Alk, and iron.
Iron is supplied at a constant 0.01mmolFe/m3
Other loads broadly follow the RivR2O loads (Lacroix et al. 2020) with corrections to several rivers which were incorrectly integrated.
Freshwater (rivers etc., precipitation, evaporation) change the volume of the cell and therefore dilute/concentrate biogeochemical tracers.
Organic matter is buried on the floor following Dunne 2007 where higher flux results in a higher burial fraction, and the remainder is instantly remineralised.
Calcium carbonate is entirely buried when the calcite saturation exceeds 0.8 following Long et al. (2021).
The atmospheric co2 concentration follows the GCB which uses ice core fits before 1958 (Joos and Spahni, 2008), Mauna Loa (Keeling, 1976) from 1958 to 1979 (corrected up by 0.667ppm), and then NOAA's global mean (Lan et al., 2025) from 1979 onwards.
The atmospheric co2 is spatially homogeneous and interpolated from a monthly timeseries.