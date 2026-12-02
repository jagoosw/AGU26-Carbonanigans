# California Current 1/48° with alkalinity releases

`california_current_48th.jl` runs an Oceananigans + NumericalEarth + OceanBioME California Current model (30–48°N, 134–115.5°W, 1/48° ≈ 2 km, 42 levels) with the MITgcm-DIC biogeochemistry and six alkalinity releases at coastal sites (Columbia River, Cape Blanco, Cape Mendocino, Monterey Bay, Point Conception, San Diego). Each release goes into its own carbonate system and is compared with a reference one.

It runs in two phases, chosen from what is on disk:

1. **Spin-up (2010):** one carbonate system, no output. The state at the end of 2010 is saved as `spinup/end_of_2010.jld2`.
2. **Release (2011):** started from that state, with the reference and six release carbonate systems.

The run uses a CUDA GPU. It takes about 1 day of H100 time for the spin-up and about 2 days for the release.

## Files

- `california_current_48th.jl`: the script.
- `ocean_only_gas_exchange.jl`: a workaround, included by the script, so the OceanBioME gas exchange works without sea ice.
- `Project.toml`, `Manifest.toml`: the Julia environment. It uses [NumericalOcean](https://github.com/jagoosw/GlobalOcean) (the same package OAEMIP uses) and development branches of Oceananigans, OceanBioME, NumericalEarth and others (pinned in `[sources]`), so it needs network access to GitHub.

NumericalOcean provides the pieces this script would otherwise define itself: the `bgc_init.nc` dataset reader (`BGCInitClimatology`, `BGCInitSolubleIronDeposition`), Mauna Loa CO₂ (`MaunaLoaCO₂`, downloaded on first use) and the alkalinity releases (`GaussianInjection`).

## Setup

1. **Julia:** Julia 1.10 or later, with a CUDA GPU.
2. **Install the environment:**
   ```
   julia --project=. -e 'using Pkg; Pkg.instantiate()'
   ```
3. **Copernicus Marine credentials** (GLORYS initial and boundary data): run `copernicusmarine login`, or create `~/.copernicusmarine`. GLORYS is downloaded on first use.
4. **JRA55-do forcing:** the script reads the input4MIPs JRA55-do files from `jra55_directory`. Download them there first (NumericalEarth's JRA55 loaders also use this directory).
5. **Unified BGC dataset** (biogeochemical initial conditions and iron deposition), see below.
6. **Edit the paths** in the "Settings" block at the top of the script. They currently point to the author's cluster:
   - `data_directory`: where NumericalEarth downloads ETOPO, GLORYS, WOA and others.
   - `jra55_directory`: the JRA55-do files.
   - `bgc_init_directory`: the folder that holds `bgc_init.nc`.
   - `output_directory`: output, checkpoints and the `finished` marker.

ETOPO, GLORYS and WOA (for surface salinity restoring) are downloaded automatically.

## Biogeochemical initial conditions (`bgc_init.nc`)

The initial state of PO₄, Fe, DOP, O₂, DIC and alkalinity, and the iron deposition, come from a monthly 1° climatology built from the C-Worthy **Unified BGC dataset**. It combines WOA 2023 nutrients and oxygen, GLODAPv2 carbon chemistry, in-situ iron reconstructions and CESM output.

- It is downloaded manually from Google Drive, as listed in the [ROMS-Tools dataset documentation](https://roms-tools.readthedocs.io/en/latest/datasets_overview.html): <https://drive.google.com/uc?id=1NKbAe1ARtU68Np3bcwdd7nadeEUgdcef> (use version 2.1 or later, `BGCdataset_v2_1.nc`).
- Put the file in `bgc_init_directory` **named `bgc_init.nc`**.
- The script expects these variables, with a `depth` coordinate (102 levels, 360 × 180 grid, 12 months):

  | script name | variable in the file | units |
  |---|---|---|
  | phosphate | `PO4` | mmol m⁻³ |
  | dissolved iron | `Fe` | mmol m⁻³ |
  | DOP | `DOP` | mmol m⁻³ |
  | oxygen | `O2` | mmol m⁻³ |
  | DIC | `DIC` | mmol m⁻³ |
  | alkalinity | `Alk` | mmol m⁻³ |
  | iron deposition | `iron` (2-D) | nmol cm⁻² s⁻¹ |

## Running

From this directory:

```
julia --project=. --threads=4 --gcthreads=4,1 california_current_48th.jl
```

On Slurm, run that line in a GPU job, for example one H100 for 3 days. The script stops 30 minutes before the wall-time limit and checkpoints. It carries on from the latest checkpoint when run again, so resubmit the same job until `output_directory/finished` exists. Do not resubmit after an error.

## Output

Written to `output_directory` (Float32, 2011 only, about 30 GB). Δ is a site's carbonate system minus the reference:

| file | contents |
|---|---|
| `surface_daily.jld2` | daily surface T, S, u, v, PO₄, O₂, DIC1, Alk1 and each site's ΔAlk and ΔDIC |
| `surface_flux_daily.jld2` | daily net ΔDIC air–sea flux for each site (mmol m⁻² s⁻¹, positive out of the ocean) |
| `integrals.jld2` | daily domain integrals of ΔAlk, ΔDIC and ΔDIC flux for each site |

Output names carry the site, for example `ΔAlk_columbia_river`. Checkpoints are written to `spinup/` and the output directory.
