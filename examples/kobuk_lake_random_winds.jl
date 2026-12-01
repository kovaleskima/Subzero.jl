"""
Wind-driven breakup of a bonded ice cover on Kobuk Lake. The lake's coastline is topography
and the ice initially fills the lake region from Kobuk.mat (see data/kobuk/export_kobuk.m),
tessellated into ~1000 Voronoi floes. Every pair of floes sharing a face is bonded along it
when the simulation starts, and floes along the shore are bonded to the coast. Bonds break
with Mohr-Coulomb bond criteria; floes themselves don't fracture. A uniform 10 m/s wind over
an ocean at rest is the only forcing. It starts out blowing east and switches to a random
direction (same speed) every 12 hours of the 48 hour simulation. The setup is in
kobuk_lake_setup.jl. The animation draws the floes and bonds over a satellite image
of the lake (data/kobuk/kobuk_satellite.jpg, made by data/kobuk/make_kobuk_satellite.py).
Expected Behavior:
    The wind pushes the ice cover downwind, but the lake is almost fully ice covered, so after
    a brief drift the cover jams against the downwind shore and barely moves. Each change in
    wind direction drives the cover toward a different shore, loading different bonds, so
    bonds break at narrow necks of ice near whichever shore the wind is pushing toward.
"""

using CairoMakie, GeoInterfaceMakie   # loads Subzero's plotting extension for plot_sim
include("kobuk_lake_setup.jl")

dir = joinpath(@__DIR__, "output", "kobuk_lake")
writers = OutputWriters(
    InitialStateOutputWriter(; dir, overwrite = true),
    FloeOutputWriter(100; dir, overwrite = true),
)
const wind_speed = 10.0                     # m/s
const wind_period = round(Int, 12 * 3600 / Δt)  # timesteps between wind direction changes (12 h)
const nsteps = 4 * wind_period              # 48 h
simulation = kobuk_lake_simulation(; u_wind = wind_speed, v_wind = 0.0, nΔt = nsteps, writers)

# Run the simulation like run! does, but every 12 hours set the (uniform) wind to blow toward a
# random direction, given as an angle counterclockwise from east
function run_changing_wind!(sim; rng = Xoshiro(2))
    Subzero.startup_sim(sim)    # bonds adjacent floes
    for tstep in 0:sim.nΔt
        if 0 < tstep < sim.nΔt && tstep % wind_period == 0
            θ = 360 * rand(rng)
            fill!(sim.model.atmos.u, wind_speed * cosd(θ))
            fill!(sim.model.atmos.v, wind_speed * sind(θ))
            println("Hour $(tstep * Δt ÷ 3600): wind now blows toward $(round(θ; digits = 1))°")
        end
        Subzero.timestep_sim!(sim, tstep)
    end
    Subzero.teardown_sim(sim)
    return
end

run_changing_wind!(simulation)

plot_sim(
    joinpath(dir, "floes.jld2"),
    joinpath(dir, "initial_state.jld2"),
    Δt,
    joinpath(dir, "kobuk_lake.mp4");
    background = Makie.FileIO.load(joinpath(kobuk_data_dir, "kobuk_satellite.jpg")),
)
