# Local build of the pitch for a new structure of the documentation. Nothing is deployed.
# julia --project=docs/pitch docs/pitch/make.jl

using Documenter, ChargeTransport

# the README and the documentation use the same logo
for logo in ("logo.png", "logo-dark.png")
    cp(joinpath(@__DIR__, "..", "src", "assets", logo), joinpath(@__DIR__, "src", "assets", logo); force = true)
end

makedocs(
    sitename = "ChargeTransport.jl",
    root = @__DIR__,
    modules = [ChargeTransport],
    format = Documenter.HTML(
        prettyurls = false, # pages can be opened directly as files
        edit_link = nothing,
        repolink = "https://github.com/WIAS-PDELib/ChargeTransport.jl",
        inventory_version = "pitch",
        size_threshold = nothing,
    ),
    remotes = nothing,
    doctest = false,
    checkdocs = :none,
    warnonly = true,
    pages = [
        "Home" => "index.md",
        "Mathematical model" => [
            "At a glance" => "model/overview.md",
            "Carriers and densities" => "model/carriers.md",
            "Mobile ions" => "model/ions.md",
            "Traps" => "model/traps.md",
            "Fluxes" => "model/fluxes.md",
            "Reactions" => "model/reactions.md",
            "Boundary and interface conditions" => "model/boundary.md",
        ],
        "Getting started: PIN diode" => "pin.md",
        "Solving and results" => [
            "Equilibrium, voltage and time stepping" => "simulation/solving.md",
            "Currents, densities and plots" => "simulation/results.md",
        ],
        "Simulate your experiment" => [
            "Overview" => "experiments/overview.md",
            "J-V curves and hysteresis" => "experiments/jv_hysteresis.md",
            "Degradation and recovery" => "experiments/degradation.md",
            "Switching of memristors" => "experiments/memristor_switching.md",
        ],
        "Applications" => [
            "Overview" => "applications/overview.md",
            "Perovskite solar cells" => "applications/perovskite_solar_cells.md",
            "Memristors" => "applications/memristors.md",
            "MOSFET" => "applications/mosfet.md",
            "Laser" => "applications/laser.md",
        ],
        "API reference" => "api.md",
        "For developers" => "developers.md",
        "Publications" => "publications.md",
        "Changelog" => "changelog.md",
    ],
)
