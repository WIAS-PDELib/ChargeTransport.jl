# Local build: julia --project=docs docs/make.jl

using Documenter, ChargeTransport

makedocs(
    sitename = "ChargeTransport.jl",
    modules = [ChargeTransport],
    doctest = true,
    authors = "D. Abdel, Z. Amer, P. Farrell, J. Fuhrmann, P. Jaap",
    repo = "https://github.com/WIAS-PDELib/ChargeTransport.jl",
    format = Documenter.HTML(
        prettyurls = get(ENV, "CI", "false") == "true", # local pages can be opened directly as files
        size_threshold_ignore = ["api.md"], # this page contains all docstrings and exceeds the default size limit
    ),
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

deploydocs(
    repo = "github.com/WIAS-PDELib/ChargeTransport.jl.git"
)
