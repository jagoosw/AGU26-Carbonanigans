# # California Current at 1/48° (≈ 2 km) with MITgcm-DIC and alkalinity releases at six coastal sites (cluster, CUDA)
#
# California Current at 1/48° with the MITgcm-DIC biogeochemistry (OceanBioME) and six alkalinity releases, each into its own carbonate system: `DIC1`/`Alk1` is the reference and the release at site n
# goes into `Alk(n+1)`, so `Alk(n+1) - Alk1` and `DIC(n+1) - DIC1` are its perturbation. Run from this directory
# with
#
#     julia --project=. california_current_48th.jl
#
# Two phases, chosen from what is on disk, so resubmitting the same job always carries on:
#
#   1. spin-up, 2010: one carbonate system (`DIC`/`Alk`), no output, checkpoints in `spinup/`; at the end of 2010 the
#      last one is kept as `spinup/end_of_2010.jld2` for this and future experiments
#   2. release, 2011: the model with every replicate, started from `end_of_2010.jld2` (the physics, PO₄, Fe, DOP and
#      O₂ as saved, and the saved DIC and Alk copied into every carbonate system), then picked up from its own
#      checkpoints on resubmission
#
# Resolution: 1/48° (Δy = 2.3 km, Δx = 1.5-2.0 km), with a 4-minute step. The release phase carries
# 21 tracers against 11 in the spin-up. Expect ≈ 1 day of H100 time for the
# spin-up and ≈ 2 for the release, i.e. one or two 3-day jobs. The script checkpoints before the
# wall-time limit and carries on from the checkpoint when rerun, so resubmit the same job until it writes `finished`.
#
# Release output (Float32, 2011 only, no halos; ≈ 30 GB), with Δ the site's system minus the reference. Checkpoints
# (Float64, with halos) add ≈ 6 GB for the end-of-2010 state and ≈ 11 GB for the latest release one:
#
# | file                    | what                                                                                 | size   |
# |-------------------------|--------------------------------------------------------------------------------------|--------|
# | surface_daily.jld2      | daily snapshots at the surface of T, S, u, v, PO₄, O₂, DIC1, Alk1 and each site's ΔAlk and ΔDIC | 22 GB |
# | surface_flux_daily.jld2 | daily snapshots of each site's net ΔDIC air–sea flux (mmol m⁻² s⁻¹, positive out of the ocean) | 7 GB  |
# | integrals.jld2          | daily means of each site's domain integrals of ΔAlk, ΔDIC (mmol) and ΔDIC flux (mmol s⁻¹) | tiny |
#
# Output names carry the site: ΔAlk_columbia_river, ΔDIC_flux_san_diego, ...
#
# Input data: see README.md.

# Where all input data (GLORYS, JRA55, ETOPO, ...) are read from and downloaded to. Must be set before
# `using NumericalEarth`.
data_directory = "/nfs/roberts/pi/pi_ey239/js5256/california/data"
ENV["NUMERICALEARTH_DATA_DIRECTORY"] = data_directory

using NumericalEarth
using NumericalOcean
using Oceananigans
using Oceananigans.Units
using OceanBioME
using Oceananigans.Grids: immersed_peripheral_node, immersed_inactive_node, node
using Oceananigans.Operators: Δzᶠᶜᶜ, Δzᶜᶠᶜ
using Oceananigans: restore_prognostic_state!
using Oceananigans.OutputWriters: load_checkpoint_state, checkpoint_path
using Oceananigans.TurbulenceClosures.TKEBasedVerticalDiffusivities: CATKEMixingLength
using Oceananigans.Advection: EnstrophyConserving
using Oceananigans.BoundaryConditions: ObliqueRadiation, TracerReservoir
using NumericalEarth.Oceans: spᶠᶜᶜ, spᶜᶠᶜ
using NumericalEarth.DataWrangling: SurfaceFluxRestoring
using CopernicusMarine     # GLORYS downloads
using WorldOceanAtlasTools # WOA downloads (SSS restoring)
using Dates: Date, DateTime, Day, Millisecond, month
using Printf
using CUDA

#####
##### Settings
#####

arch       = GPU()
resolution = 1/48              # degrees: Δy = 2.3 km, Δx = 2.0 km at 30°N, 1.8 km at 39°N, 1.5 km at 48°N
longitude  = (-134, -115.5)    # °E
latitude   = (30, 48)          # °N
Nz         = 42
depth      = 5500              # m
Δt         = 4minutes          # advective CFL 0.44 at 2.85 m s⁻¹ on the smallest Δx (1.55 km, 48°N)
initial_Δt = 1minute           # the run starts at this and ramps up to Δt
first_date = DateTime(2010, 1, 1)   # 2010 spin-up, then the releases through 2011
last_date  = DateTime(2011, 12, 31)
jra55_directory = "/nfs/roberts/pi/pi_ey239/js5256/OAEMIP/data/forcing_data/"   # input4MIPs JRA55-do files

# Alkalinity releases, one per carbonate system after the reference: `release_total` mmol (1 Tmol) at each site at a constant rate through 2011, Gaussian of standard deviation `release_σ` (m) cut off at 3σ
# around the site (°E, °N), in the surface cells. The centres are wet on the 1/48° grid's coast; what of the footprint
# falls on land goes into the wet cells instead (65-85% of it is wet).
release_sites = (columbia_river   = (-124.08, 46.24),   # off the river mouth
                 cape_blanco      = (-124.60, 42.84),
                 cape_mendocino   = (-124.45, 40.44),
                 monterey_bay     = (-121.95, 36.80),   # mid-bay
                 point_conception = (-120.50, 34.42),
                 san_diego        = (-117.27, 32.68))   # off Point Loma
release_σ        = 10e3
release_total    = 1000e12
release_start    = 365days
release_duration = 365days

bgc_init_directory = "/nfs/roberts/pi/pi_ey239/js5256/OAEMIP/data"   # holds bgc_init.nc
output_directory   = "/nfs/roberts/pi/pi_ey239/js5256/california_jra55_dic_sites_48th"
spinup_directory   = joinpath(output_directory, "spinup")
spinup_checkpoint  = joinpath(spinup_directory, "end_of_2010.jld2")

glorys_dates = first_date:Day(1):last_date  # daily means

seconds_since_start(date) = (date - first_date) / Millisecond(1000)

# The release phase once the end-of-2010 state exists, the spin-up before
phase = isfile(spinup_checkpoint) ? :release : :spinup
site_names = keys(release_sites)
carbonate_systems = phase == :release ? 1 + length(release_sites) : 1
@info "Phase: $phase, with $carbonate_systems carbonate system(s)"

#####
##### Grid
#####

Nx = round(Int, (longitude[2] - longitude[1]) / resolution)
Ny = round(Int, (latitude[2] - latitude[1]) / resolution)

z = ExponentialDiscretization(Nz, -depth, 0; scale = 700, mutable = true)

underlying_grid = LatitudeLongitudeGrid(arch; size = (Nx, Ny, Nz), halo = (7, 7, 7),
                                        longitude, latitude, z,
                                        topology = (Bounded, Bounded, Bounded))

bottom_height = regrid_bathymetry(underlying_grid; minimum_depth = 10, major_basins = 1, interpolation_passes = 5)
grid = ImmersedBoundaryGrid(underlying_grid, GridFittedBottom(bottom_height);
                            active_cells_map = true)

@info "Grid" grid

#####
##### GLORYS on the model grid: initial state and open-boundary data
#####

glorys_region = BoundingBox(longitude = (longitude[1] - 0.5, longitude[2] + 0.5), latitude = (latitude[1] - 0.5, latitude[2] + 0.5))

glorys_kwargs = (dataset = GLORYSDaily(), dates = glorys_dates, region = glorys_region)

Tᵉ = FieldTimeSeries(Metadata(:temperature;  glorys_kwargs...), grid; time_indices_in_memory = 3)
Sᵉ = FieldTimeSeries(Metadata(:salinity;     glorys_kwargs...), grid; time_indices_in_memory = 3)
uᵉ = FieldTimeSeries(Metadata(:u_velocity;   glorys_kwargs...), grid; time_indices_in_memory = 3)
vᵉ = FieldTimeSeries(Metadata(:v_velocity;   glorys_kwargs...), grid; time_indices_in_memory = 3)
ηᵉ = FieldTimeSeries(Metadata(:free_surface; glorys_kwargs...), grid; time_indices_in_memory = 3)

#####
##### bgc_init.nc: the 1° monthly biogeochemical climatology (from the C-Worthy Unified BGC dataset, see README.md),
##### read with NumericalOcean's `BGCInitClimatology`. Its tracers are in mmol m⁻³, as are OceanBioME's.
#####

NumericalOcean.bgc_dir[] = bgc_init_directory

bgc_init(name, date = DateTime(2001, month(first_date), 1)) =
    set!(CenterField(grid), Metadatum(name; dataset = BGCInitClimatology(), date))

#####
##### Bottom drag
#####

drag_parameters = (κ = 0.41, z₀ = 0.01)

@inline log_layer_Cd(Δz, p) = (p.κ / log(1 + Δz / (2 * p.z₀)))^2

@inline u_bottom_drag(i, j, grid, clock, Φ, p) = - log_layer_Cd(Δzᶠᶜᶜ(i, j, 1, grid), p) * spᶠᶜᶜ(i, j, 1, grid, Φ, 0)
@inline v_bottom_drag(i, j, grid, clock, Φ, p) = - log_layer_Cd(Δzᶜᶠᶜ(i, j, 1, grid), p) * spᶜᶠᶜ(i, j, 1, grid, Φ, 0)
@inline u_immersed_drag(i, j, k, grid, clock, Φ, p) = - log_layer_Cd(Δzᶠᶜᶜ(i, j, k, grid), p) * spᶠᶜᶜ(i, j, k, grid, Φ, 0)
@inline v_immersed_drag(i, j, k, grid, clock, Φ, p) = - log_layer_Cd(Δzᶜᶠᶜ(i, j, k, grid), p) * spᶜᶠᶜ(i, j, k, grid, Φ, 0)

#####
##### Open boundaries (west, south, north)
#####

@inline x_boundary(j, k, grid, clock, fields, p) = @inbounds p.ψ[p.i, j, k, Time(clock.time)]
@inline y_boundary(i, k, grid, clock, fields, p) = @inbounds p.ψ[i, p.j, k, Time(clock.time)]

@inline function x_flather(j, k, grid, clock, fields, p)
    n = Time(clock.time)
    U = zero(grid)
    for k′ in 1:grid.Nz
        dry = immersed_peripheral_node(p.face, j, k′, grid, Face(), Center(), Center()) |
              immersed_inactive_node(p.face, j, k′, grid, Face(), Center(), Center())
        U += ifelse(dry, zero(grid), @inbounds(p.u[p.i, j, k′, n]) * Δzᶠᶜᶜ(p.face, j, k′, grid))
    end
    return (U, @inbounds p.η[p.i, j, 1, n])
end

@inline function y_flather(i, k, grid, clock, fields, p)
    n = Time(clock.time)
    V = zero(grid)
    for k′ in 1:grid.Nz
        dry = immersed_peripheral_node(i, p.face, k′, grid, Center(), Face(), Center()) |
              immersed_inactive_node(i, p.face, k′, grid, Center(), Face(), Center())
        V += ifelse(dry, zero(grid), @inbounds(p.v[i, p.j, k′, n]) * Δzᶜᶠᶜ(i, p.face, k′, grid))
    end
    return (V, @inbounds p.η[i, p.j, 1, n])
end

Δy = grid.radius * deg2rad(resolution)              # ≈ 2.3 km, normal to the south and north edges
Δx = Δy * cosd((latitude[1] + latitude[2]) / 2)     # ≈ 1.8 km at 39°N, normal to the west edge
ubind = 0.1                                         # m s⁻¹

x_reservoir = TracerReservoir(inflow_length_scale = Δx, outflow_length_scale = Δx)
y_reservoir = TracerReservoir(inflow_length_scale = Δy, outflow_length_scale = Δy)
x_radiation = ObliqueRadiation(inflow_timescale = Δx / ubind, outflow_timescale = Inf)
y_radiation = ObliqueRadiation(inflow_timescale = Δy / ubind, outflow_timescale = Inf)

u_bcs = FieldBoundaryConditions(
    west  = NormalFlowBoundaryCondition(x_boundary; discrete_form = true, scheme = x_radiation, parameters = (ψ = uᵉ, i = 1)),
    south = ValueBoundaryCondition(y_boundary;      discrete_form = true, scheme = y_reservoir, parameters = (ψ = uᵉ, j = 1)),
    north = ValueBoundaryCondition(y_boundary;      discrete_form = true, scheme = y_reservoir, parameters = (ψ = uᵉ, j = Ny)),
    bottom = IMEXFluxBoundaryCondition(0, u_bottom_drag; discrete_form = true, parameters = drag_parameters),
    immersed = ImmersedBoundaryCondition(bottom = IMEXFluxBoundaryCondition(0, u_immersed_drag; discrete_form = true, parameters = drag_parameters)))

v_bcs = FieldBoundaryConditions(
    west  = ValueBoundaryCondition(x_boundary;      discrete_form = true, scheme = x_reservoir, parameters = (ψ = vᵉ, i = 1)),
    south = NormalFlowBoundaryCondition(y_boundary; discrete_form = true, scheme = y_radiation, parameters = (ψ = vᵉ, j = 1)),
    north = NormalFlowBoundaryCondition(y_boundary; discrete_form = true, scheme = y_radiation, parameters = (ψ = vᵉ, j = Ny)),
    bottom = IMEXFluxBoundaryCondition(0, v_bottom_drag; discrete_form = true, parameters = drag_parameters),
    immersed = ImmersedBoundaryCondition(bottom = IMEXFluxBoundaryCondition(0, v_immersed_drag; discrete_form = true, parameters = drag_parameters)))

T_bcs = FieldBoundaryConditions(
    west  = ValueBoundaryCondition(x_boundary; discrete_form = true, scheme = x_reservoir, parameters = (ψ = Tᵉ, i = 1)),
    south = ValueBoundaryCondition(y_boundary; discrete_form = true, scheme = y_reservoir, parameters = (ψ = Tᵉ, j = 1)),
    north = ValueBoundaryCondition(y_boundary; discrete_form = true, scheme = y_reservoir, parameters = (ψ = Tᵉ, j = Ny)))

S_bcs = FieldBoundaryConditions(
    west  = ValueBoundaryCondition(x_boundary; discrete_form = true, scheme = x_reservoir, parameters = (ψ = Sᵉ, i = 1)),
    south = ValueBoundaryCondition(y_boundary; discrete_form = true, scheme = y_reservoir, parameters = (ψ = Sᵉ, j = 1)),
    north = ValueBoundaryCondition(y_boundary; discrete_form = true, scheme = y_reservoir, parameters = (ψ = Sᵉ, j = Ny)))

U_bcs = FieldBoundaryConditions(
    west  = GravityWaveRadiationBoundaryCondition(x_flather; discrete_form = true, parameters = (u = uᵉ, η = ηᵉ, i = 1, face = 1)))

V_bcs = FieldBoundaryConditions(
    south = GravityWaveRadiationBoundaryCondition(y_flather; discrete_form = true, parameters = (v = vᵉ, η = ηᵉ, j = 1, face = 1)),
    north = GravityWaveRadiationBoundaryCondition(y_flather; discrete_form = true, parameters = (v = vᵉ, η = ηᵉ, j = Ny, face = Ny + 1)))

#####
##### Sponge and vertical mixing
#####

@inline function sponge_coefficient(i, j, k, grid, ℓx, ℓy, ℓz, clock, fields, p)
    λ, φ, _ = node(i, j, k, grid, ℓx, ℓy, ℓz)
    n = min(λ - p.west, φ - p.south, p.north - φ) / p.Δ + 1/2   # ROMS index from the edge: 1 at the first interior ρ-point
    return p.ν * max(0, 1 - n / p.width)
end

sponge = HorizontalScalarDiffusivity(ν = sponge_coefficient, κ = sponge_coefficient, discrete_form = true,
                                     parameters = (west = longitude[1], south = latitude[1], north = latitude[2],
                                                   Δ = resolution, width = 16, ν = Δx / 10))

catke = CATKEVerticalDiffusivity(; mixing_length = CATKEMixingLength(Cᵇ = 0.01),
                                   maximum_viscosity = 3, maximum_tracer_diffusivity = 3,
                                   maximum_tke_diffusivity = 3, negative_tke_damping_time_scale = 10)

#####
##### Surface salinity restoring
#####

piston_velocity = 1 / 6   # m day⁻¹
S_restoring = DatasetRestoring(Metadata(:salinity; dataset = WOAMonthly(), region = glorys_region), arch;
                               rate = piston_velocity / (minimum_zspacing(underlying_grid) * days),   # Δz of the top cell
                               time_indices_in_memory = 12)

#####
##### Rivers, atmosphere and radiation (multi-year JRA55), with Mauna Loa CO₂ as an atmospheric tracer for the gas exchange
#####

jra55_kwargs = (dataset = MultiYearJRA55(), dir = jra55_directory, start_date = first_date, end_date = last_date)

jra55_region = BoundingBox(longitude = (longitude[1] - 1, longitude[2] + 1), latitude = (latitude[1] - 1, latitude[2] + 1))

# Atmospheric CO₂ (ppm): Mauna Loa monthly means (seasonally detrended), downloaded on first use
pCO₂ = MaunaLoaCO₂(arch; start_date = first_date, end_date = last_date + Day(1))

# Each mouth's discharge is spread over the wet cells within `maximum_search_radius` (in NumericalEarth's global-grid
# cell units) of it. Five cells (0.1° here) put the Columbia's spring discharge on a few dozen 2 km cells, whose 0.44 m
# top layer freshened to S ≈ 0 and diluted DIC below zero (the first spin-up crashed on 2010-04-07 in the carbonate
# solver); 0.25° spreads it over about six times the area.
river_footprint = 0.25   # degrees
search_radius = river_footprint / ((360 / Nx + 180 / Ny) / 2)
land = JRA55PrescribedLand(grid; jra55_kwargs..., region = jra55_region,
                           spread_radius = 1.2, maximum_search_radius = search_radius)

atmosphere = JRA55PrescribedAtmosphere(arch; jra55_kwargs..., region = jra55_region, time_indices_in_memory = 24,
                                       tracers = (; pCO₂))
radiation  = JRA55PrescribedRadiation(arch;  jra55_kwargs..., region = jra55_region, time_indices_in_memory = 24)

#####
##### Biogeochemistry: MITgcmDIC, with one carbonate system in the spin-up and the
##### reference plus one per site in the release
#####

# Surface PAR: 0.43 × the shortwave entering the ocean, which NumericalEarth copies in every step; attenuation 0.1 m⁻¹
surface_PAR = PARFromShortwave(grid; photosynthetic_fraction_of_shortwave = 0.43)
light_attenuation = PrescribedAttenuationPAR(grid, surface_PAR; attenuation = 0.1)

plankton = ImplicitProductivity(; maximum_community_productivity = 9.0 / 360days, # mmol P m⁻³ s⁻¹
                                  light_half_saturation = 30.0,                   # W m⁻²
                                  carbon_ratio = 117.0)                           # mol C / mol P

# POP sinks implicitly (an exponential profile of length 10 m day⁻¹ / 0.03 day⁻¹ = 333 m down each column every step),
# and what reaches the floor is remineralised there (closed bottom)
biogeochemistry = MITgcmDIC(grid; plankton, light_attenuation,
                            inorganic_carbon = CarbonateSystem(carbonate_systems),
                            open_bottom = false,
                            implicit_sinking = true)

# One system is `DIC`/`Alk`, replicates are `DIC1`/`Alk1`, `DIC2`/`Alk2`, ...
DIC_names = carbonate_systems == 1 ? (:DIC,) : ntuple(n -> Symbol(:DIC, n), carbonate_systems)
Alk_names = carbonate_systems == 1 ? (:Alk,) : ntuple(n -> Symbol(:Alk, n), carbonate_systems)
bgc_tracers = (:PO₄, :Fe, :DOP, DIC_names..., Alk_names..., :O₂)

# Initial state (mmol m⁻³), January. Every carbonate system starts from the same DIC and Alk. DOP is slightly negative
# at depth in the file (to -1e-3 mmol m⁻³), so it is clipped at zero.
DIC₀ = bgc_init(:dissolved_inorganic_carbon)
Alk₀ = bgc_init(:alkalinity)
DOP₀ = bgc_init(:dissolved_organic_phosphorus)
interior(DOP₀) .= max.(interior(DOP₀), 0)
bgc₀ = (PO₄ = bgc_init(:phosphate), Fe = bgc_init(:dissolved_iron), DOP = DOP₀, O₂ = bgc_init(:dissolved_oxygen),
        NamedTuple(name => DIC₀ for name in DIC_names)..., NamedTuple(name => Alk₀ for name in Alk_names)...)

# Open boundaries: the initial state at the edge, fixed in time (`set!` copies `bgc₀` into the model, so these stay)
@inline x_fixed_boundary(j, k, grid, clock, fields, p) = @inbounds p.c[p.i, j, k]
@inline y_fixed_boundary(i, k, grid, clock, fields, p) = @inbounds p.c[i, p.j, k]

open_boundary_conditions(c) =
    FieldBoundaryConditions(
        west  = ValueBoundaryCondition(x_fixed_boundary; discrete_form = true, scheme = x_reservoir, parameters = (; c, i = 1)),
        south = ValueBoundaryCondition(y_fixed_boundary; discrete_form = true, scheme = y_reservoir, parameters = (; c, j = 1)),
        north = ValueBoundaryCondition(y_fixed_boundary; discrete_form = true, scheme = y_reservoir, parameters = (; c, j = Ny)))

# Only the lateral sides: NumericalEarth fills the top (gas exchange for every DIC and O₂, freshwater dilution)
bgc_bcs = NamedTuple(name => open_boundary_conditions(bgc₀[name]) for name in bgc_tracers)

boundary_conditions = (; u = u_bcs, v = v_bcs, T = T_bcs, S = S_bcs, U = U_bcs, V = V_bcs, bgc_bcs...)

# Soluble iron deposition: the annual mean of the BGCInit climatology (mmol Fe m⁻² s⁻¹, negative into the ocean). An
# additional surface flux, so Fe keeps NumericalEarth's freshwater dilution.
iron_series = BGCInitSolubleIronDeposition(grid)
iron_deposition = Field{Center, Center, Nothing}(grid)
interior(iron_deposition) .= sum(interior(iron_series), dims = 4) ./ size(iron_series, 4)

# Alkalinity releases (release phase only): `release_total` mmol spread over the surface cells within 3σ of each site,
# weighted by a Gaussian of standard deviation `release_σ`, at a constant rate
forcing = if phase == :release
    NamedTuple(Symbol(:Alk, n + 1) => GaussianInjection(grid, site, release_start; σ = release_σ,
                                                         total_injection = release_total,
                                                         duration = release_duration)
               for (n, site) in enumerate(release_sites))
else
    NamedTuple()
end

#####
##### Ocean
#####

ocean = ocean_simulation(grid; Δt,
                         momentum_advection = WENOVectorInvariant(vorticity_order = 9, time_discretization = AdaptiveVerticallyImplicitDiscretization(cfl = 0.5)),
                         tracer_advection = WENO(order = 7, time_discretization = AdaptiveVerticallyImplicitDiscretization(cfl = 0.5)),
                         coriolis = HydrostaticSphericalCoriolis(scheme = EnstrophyConserving()),
                         closure = (catke, sponge),
                         free_surface = SplitExplicitFreeSurface(grid; cfl = 0.7, fixed_Δt = Δt),
                         biogeochemistry,
                         forcing,
                         boundary_conditions,
                         additional_surface_fluxes = (; S = SurfaceFluxRestoring(S_restoring), Fe = iron_deposition),
                         river_routing = land.river_routing)

# Initial state: GLORYS and bgc_init.nc on `first_date` (replaced by the end-of-2010 state in the release phase)
set!(ocean.model; T = Tᵉ[1], S = Sᵉ[1], u = uᵉ[1], v = vᵉ[1], η = ηᵉ[1], bgc₀...)

#####
##### Coupled model and simulation
#####

# Gas exchange without sea ice (a workaround for NumericalEarth's OceanBioME extension, see the file)
include(joinpath(@__DIR__, "ocean_only_gas_exchange.jl"))

coupled = OceanOnlyModel(ocean; atmosphere, radiation, land)
stop_time = phase == :spinup ? release_start : seconds_since_start(last_date + Day(1))
# Stop 30 minutes before the 3-day Slurm limit and checkpoint then, so a resubmitted job
# carries on from there
simulation = Simulation(coupled; Δt = initial_Δt, stop_time, wall_time_limit = 71.5hours)

# Ramp the time step up from `initial_Δt`, doubling every 3 simulated days until it reaches `Δt` (≈ 6 days)
ramp_time_step!(sim) = sim.Δt = min(Δt, initial_Δt * 2^(sim.model.clock.time / 3days))
add_callback!(simulation, ramp_time_step!, IterationInterval(1))

o = ocean.model
c = o.tracers
J = coupled.interfaces.net_fluxes.ocean      # surface fluxes, mmol m⁻² s⁻¹, positive out of the ocean

# Each site's perturbation: its carbonate system minus the reference
site_difference(fields, prefix) = NamedTuple(site => fields[Symbol(prefix, n + 1)] - fields[Symbol(prefix, 1)]
                                             for (n, site) in enumerate(site_names))
labelled(prefix, differences) = NamedTuple(Symbol(prefix, :_, site) => Δ for (site, Δ) in pairs(differences))

wall_time = Ref(time_ns())
function progress(sim)
    t = sim.model.clock.time
    wall = 1e-9 * (time_ns() - wall_time[])
    speed = 100 * sim.Δt / wall   # model seconds per wall second over the last 100 iterations
    @info @sprintf("%s (%s, %.1f%% of the phase), iteration %d, Δt = %s, %.0f model days per wall day, about %s left; max|u| = %.2f m/s, SST ∈ (%.1f, %.1f) °C",
                   Date(first_date + Millisecond(round(Int, 1000t))), phase, 100t / sim.stop_time, sim.model.clock.iteration,
                   prettytime(sim.Δt), speed, prettytime((sim.stop_time - t) / speed),
                   maximum(abs, o.velocities.u), extrema(view(c.T, :, :, Nz))...)
    DIC_surface = Array(interior(c[first(DIC_names)], :, :, Nz))
    DIC_min, ij = findmin(DIC_surface)
    @info @sprintf("    surface S ∈ (%.2f, %.2f), PO₄ ∈ (%.2f, %.2f), %s ∈ (%.0f, %.0f) mmol m⁻³, minimum at (%.2f°E, %.2f°N)",
                   extrema(view(c.S, :, :, Nz))..., extrema(view(c.PO₄, :, :, Nz))..., first(DIC_names), DIC_min,
                   maximum(DIC_surface), longitude[1] + (ij[1] - 0.5) * resolution, latitude[1] + (ij[2] - 0.5) * resolution)
    if phase == :release
        for (n, site) in enumerate(site_names)
            @info @sprintf("    %-17s max ΔAlk = %7.1f, max ΔDIC = %6.1f mmol m⁻³", site,
                           maximum(c[Symbol(:Alk, n + 1)] - c.Alk1), maximum(c[Symbol(:DIC, n + 1)] - c.DIC1))
        end
    end
    wall_time[] = time_ns()
end
add_callback!(simulation, progress, IterationInterval(100))

if phase == :spinup
    #####
    ##### Spin-up: no output, checkpoints only to resubmit; the last is kept as `spinup_checkpoint`
    #####

    simulation.output_writers[:checkpointer] = Checkpointer(coupled; dir = spinup_directory, prefix = "spinup",
                                                            schedule = TimeInterval(30days), cleanup = true)

    pickup = isdir(spinup_directory) && any(startswith("spinup"), readdir(spinup_directory))
    run!(simulation; pickup, checkpoint_at_end = true)

    if simulation.model.clock.time >= stop_time
        mv(checkpoint_path(true, simulation.output_writers), spinup_checkpoint)
        @info "Spin-up finished; saved the end-of-2010 state to $spinup_checkpoint. Resubmit for the releases."
    end
else
    #####
    ##### Releases: output (see the table at the top), written on the ocean model; `including = []` because the
    ##### coupled model lacks the ocean's properties
    #####

    ΔAlk = site_difference(c, :Alk)
    ΔDIC = site_difference(c, :DIC)
    ΔDIC_flux = site_difference(J, :DIC)

    surface = (; T = c.T, S = c.S, u = o.velocities.u, v = o.velocities.v, PO₄ = c.PO₄, O₂ = c.O₂, DIC1 = c.DIC1, Alk1 = c.Alk1,
                 labelled(:ΔAlk, ΔAlk)..., labelled(:ΔDIC, ΔDIC)...)

    simulation.output_writers[:surface_daily] = JLD2Writer(o, surface; dir = output_directory, filename = "surface_daily",
                                                           indices = (:, :, Nz), schedule = TimeInterval(1day), including = [],
                                                           with_halos = false)
    simulation.output_writers[:flux_daily] = JLD2Writer(o, labelled(:ΔDIC_flux, ΔDIC_flux); dir = output_directory,
                                                        filename = "surface_flux_daily", schedule = TimeInterval(1day),
                                                        including = [], with_halos = false)
    integrals = (; labelled(:ΔAlk, map(Integral, ΔAlk))..., labelled(:ΔDIC, map(Integral, ΔDIC))...,
                   labelled(:ΔDIC_flux, map(Integral, ΔDIC_flux))...)
    simulation.output_writers[:integrals] = JLD2Writer(o, integrals; dir = output_directory, filename = "integrals",
                                                       schedule = AveragedTimeInterval(1day), including = [])

    # Checkpoints only to resubmit: keep the latest and delete the older ones (the end-of-2010 state is in spinup/)
    simulation.output_writers[:checkpointer] = Checkpointer(coupled; dir = output_directory, prefix = "checkpoint",
                                                            schedule = TimeInterval(30days), cleanup = true)

    # Start from the end of 2010: restore everything the spin-up saved that this model has (the clock, physics, PO₄,
    # Fe, DOP, O₂, ...), then copy the saved DIC and Alk into every carbonate system. Output writers and diagnostics
    # start afresh.

    # The entries of a saved NamedTuple (tracers, auxiliary fields) that the release model also has: the spin-up's `DIC` and
    # `Alk` are not among the release model's `DIC1`, `DIC2`, ...
    shared(from::NamedTuple, restored) = from[Tuple(name for name in keys(from) if haskey(restored, name))]
    shared(from, restored) = from

    function restore_from_spinup!(simulation, path)
        state = load_checkpoint_state(path)
        model = simulation.model.ocean.model
        saved = state.model.ocean.model
        # The split Runge–Kutta time stepper is self-starting and saves no tendencies (`saved.timestepper` is `nothing`)
        ocean_model = merge(saved, (; tracers = shared(saved.tracers, c),
                                      auxiliary_fields = shared(saved.auxiliary_fields, model.auxiliary_fields)))
        ocean_state = merge(state.model.ocean, (; model = ocean_model, diagnostics = nothing, output_writers = nothing, callbacks = nothing))
        state = merge(state, (; model = merge(state.model, (; ocean = ocean_state)),
                                diagnostics = nothing, output_writers = nothing, callbacks = nothing))
        restore_prognostic_state!(simulation, state)

        # Every carbonate system gets the spin-up's DIC and Alk
        DIC_saved, Alk_saved = haskey(saved.tracers, :DIC) ? (:DIC, :Alk) : (:DIC1, :Alk1)
        for (names, source) in ((DIC_names, DIC_saved), (Alk_names, Alk_saved)), name in names
            restore_prognostic_state!(c[name], saved.tracers[source])
        end

        @info @sprintf("Started the releases from %s at %s (iteration %d)", path,
                       Date(first_date + Millisecond(round(Int, 1000 * simulation.model.clock.time))), simulation.model.clock.iteration)
        return nothing
    end

    pickup = isdir(output_directory) && any(startswith("checkpoint"), readdir(output_directory))
    pickup || restore_from_spinup!(simulation, spinup_checkpoint)
    run!(simulation; pickup, checkpoint_at_end = true)

    if simulation.model.clock.time >= stop_time
        touch(joinpath(output_directory, "finished"))
        @info "Releases finished"
    end
end
