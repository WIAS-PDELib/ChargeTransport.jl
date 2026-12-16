#=
# PSC device with photogeneration rate (1D).
([source code](@__SOURCE_URL__))

Simulating a three layer PSC device TiO2 | MAPI | Pedot with mobile ions where the
ion vacancy accumulation is limited by the Fermi-Dirac integral of order -1.

We perform a linear scan protocol and try out different photogeneration rates.
=#

module Ex104_PSC_Photogeneration

using ChargeTransport
using ExtendableGrids
using GridVisualize
using LaTeXStrings # sonst funktioniert includet() nicht

# for convenience
parametersdir = ChargeTransport.parametersdir

# supported Plotters are GLMakie and PythonPlot
# you can set verbose also to true to display some solver information
function main(;
        n = 5,
        Plotter = nothing,
        verbose = false, test = false,
        ########################
        parameter_set = Params_PSC_TiO2_MAPI_spiro, # choose the parameter set
        ########################
        userdefinedGeneration = false,              # you can choose between predefined and user-defined generation profiles
        vacancyEnergyCalculation = true,            # assume the vacancy energy level is either given or not
        poissonOnly = true
    )

    @local_unitfactors μm cm s ns V K ps Hz W m

    ################################################################################
    if test == false
        println("Define physical parameters and model")
    end
    ################################################################################

    # parameters
    p = parameter_set()

    ## contact voltage
    voltageAcceptor = 1.2 * V

    ## primary data for I-V scan protocol
    scanrate = 0.04 * V / s
    number_tsteps = 31
    endVoltage = voltageAcceptor # bias goes until the given voltage at acceptor boundary
    tend = endVoltage / scanrate

    ## Define scan protocol function
    function scanProtocol(t)

        if 0.0 <= t  && t <= tend
            biasVal = 0.0 + scanrate * t
        elseif t > tend  && t <= 2 * tend
            biasVal = scanrate * tend .+ scanrate * (tend - t)
        else
            biasVal = 0.0
        end

        return biasVal

    end

    ## Apply zero voltage on left boundary and a linear scan protocol on right boundary
    contactVoltageFunction = [zeroVoltage, scanProtocol]

    if test == false
        println("*** done\n")
    end

    ################################################################################
    if test == false
        println("Set up grid and regions")
    end
    ################################################################################

    δ = 4 * n        # the larger, the finer the mesh
    t = 0.5 * (cm) / δ # tolerance for geomspace and glue (with factor 10)
    k = 1.5        # the closer to 1, the closer to the boundary geomspace

    coord_n_u = collect(range(0.0, p.h_ndoping / 2, step = p.h_ndoping / (0.8 * δ)))
    coord_n_g = geomspace(
        p.h_ndoping / 2,
        p.h_ndoping,
        p.h_ndoping / (0.7 * δ),
        p.h_ndoping / (1.1 * δ),
        tol = t
    )
    coord_i_g1 = geomspace(
        p.h_ndoping,
        p.h_ndoping + p.h_intrinsic / k,
        p.h_intrinsic / (2.8 * δ),
        p.h_intrinsic / (2.1 * δ),
        tol = t
    )
    coord_i_g2 = geomspace(
        p.h_ndoping + p.h_intrinsic / k,
        p.h_ndoping + p.h_intrinsic,
        p.h_intrinsic / (2.1 * δ),
        p.h_intrinsic / (2.8 * δ),
        tol = t
    )
    coord_p_g = geomspace(
        p.h_ndoping + p.h_intrinsic,
        p.h_ndoping + p.h_intrinsic + p.h_pdoping / 2,
        p.h_pdoping / (1.6 * δ),
        p.h_pdoping / (1.6 * δ),
        tol = t
    )
    coord_p_u = collect(range(p.h_ndoping + p.h_intrinsic + p.h_pdoping / 2, p.h_ndoping + p.h_intrinsic + p.h_pdoping, step = p.h_pdoping / (1.3 * δ)))

    coord = glue(coord_n_u, coord_n_g, tol = 10 * t)
    coord = glue(coord, coord_i_g1, tol = 10 * t)
    coord = glue(coord, coord_i_g2, tol = 10 * t)
    coord = glue(coord, coord_p_g, tol = 10 * t)
    coord = glue(coord, coord_p_u, tol = 10 * t)
    grid = ExtendableGrids.simplexgrid(coord)

    ## set different regions in grid
    cellmask!(grid, [0.0 * μm], [p.heightLayers[1]], p.regionDonor, tol = 1.0e-18) # n-doped region   = 1
    cellmask!(grid, [p.heightLayers[1]], [p.heightLayers[2]], p.regionIntrinsic, tol = 1.0e-18) # intrinsic region = 2
    cellmask!(grid, [p.heightLayers[2]], [p.heightLayers[3]], p.regionAcceptor, tol = 1.0e-18) # p-doped region   = 3

    bfacemask!(grid, [p.heightLayers[1]], [p.heightLayers[1]], p.bregionJ1, tol = 1.0e-18)
    bfacemask!(grid, [p.heightLayers[2]], [p.heightLayers[2]], p.bregionJ2, tol = 1.0e-18)

    if Plotter !== nothing
        vis = GridVisualizer(; Plotter, layout = (4, 2), size = (1550, 800))
        gridplot!(vis[1, 1], grid; Plotter, legend = :lt, title = "Grid", xlabel = L"\text{space [m]}", show = true)
    end

    if test == false
        println("*** done\n")
    end

    ################################################################################
    if test == false
        println("Define System and fill in information about model")
    end
    ################################################################################

    ## Initialize Data instance and fill in predefined data
    if userdefinedGeneration

        subg1 = subgrid(grid, [p.regionDonor]); subg2 = subgrid(grid, [p.regionIntrinsic]); subg3 = subgrid(grid, [p.regionAcceptor])

        gen1 = zeros(length(subg1[Coordinates]) - 1); gen3 = zeros(length(subg3[Coordinates]) - 1)
        gen2 = p.incidentPhotonFlux[p.regionIntrinsic] .* p.absorption[p.regionIntrinsic] .* exp.(- p.absorption[p.regionIntrinsic] .* (subg2[Coordinates] .- p.generationPeak))

        ## we want to get agreement with the region-wise defined photogeneration
        X1 = subg1[Coordinates]; X2 = subg2[Coordinates]; X3 = subg3[Coordinates]

        h1end = X1[end] - X1[end - 1]; h2beg = X2[2] - X2[1]
        h2end = X2[end] - X2[end - 1]; h3beg = X3[2] - X3[1]

        # region reaction multiplies with h2beg/2 ( = | ω_k ∩ region2|) it visits the node only from region2
        # node reaction multiplies with (h1end+h2beg)/2 ( = | ω_k|)  as it visits the node from region 1 and region 2
        # therefore, we need the following weights
        # However, note that | ω_k ∩ region2| is not calculate explicitly but via the simplex
        # components (if we have cellwise loops)
        weight1 = h2beg / (h1end + h2beg) # ( = | ω_k ∩ region2| / | ω_k| )
        weight2 = h2end / (h2end + h3beg)

        gen2[1] = weight1 * gen2[1]; gen2[end] = weight2 * gen2[end]

        generationData = [gen1; gen2'; gen3]

        data = Data(
            grid, p.numberOfCarriers,
            contactVoltageFunction = contactVoltageFunction,
            generationData = generationData
        )
    else

        data = Data(
            grid, p.numberOfCarriers,
            contactVoltageFunction = contactVoltageFunction
        )

    end

    data.modelType = Transient

    ## The default for electrons and holes is Boltzmann. Here, we set it to a more general statistics function
    data.F[p.iphin] = FermiDiracOneHalfTeSCA
    data.F[p.iphip] = FermiDiracOneHalfTeSCA

    data.bulkRecombination = set_bulk_recombination(;
        iphin = p.iphin, iphip = p.iphip,
        bulk_recomb_Auger = false,
        bulk_recomb_radiative = true,
        bulk_recomb_SRH = true
    )
    data.boundaryType[p.bregionAcceptor] = OhmicContact
    data.boundaryType[p.bregionDonor] = OhmicContact

    ## by default the statistics function is set to FermiDiracMinusOne to limit ion depletion
    ## averageDensity is not given, so the mean ionic density is taken from the doping of this carrier (params.doping)
    enable_ionic_carrier!(data, ionicCarrier = p.iphia, regions = [p.regionIntrinsic])

    if userdefinedGeneration
        data.generationModel = GenerationUserDefined
    else
        data.generationModel = GenerationBeerLambert
    end

    if test == false
        println("*** done\n")
    end

    ################################################################################
    if test == false
        println("Define Params and fill in physical parameters")
    end
    ################################################################################

    data.params = Params(p)

    if !vacancyEnergyCalculation
        data.params.bandEdgeEnergy[p.iphia, p.regionIntrinsic] = p.Ea[p.regionIntrinsic]
    end

    ctsys = System(grid, data, unknown_storage = :sparse)

    if test == false
        println("*** done\n")
    end
    ################################################################################
    if test == false
        println("Define control parameters for Solver")
    end
    ################################################################################

    control = SolverControl()
    control.verbose = verbose
    control.maxiters = 300
    control.max_round = 5
    control.damp_initial = 0.5
    control.damp_growth = 1.21 # >= 1
    control.Δt_max = 5.0e-1

    if test == false
        println("*** done\n")
    end
    ################################################################################
    if test == false
        println("Compute solution in thermodynamic equilibrium")
    end
    ################################################################################

    ## calculate equilibrium solution and as initial guess
    ## energyDigits sets the resolution of the ionic energies (3: 1 meV, default 4: 0.1 meV).
    ## We use 3 here to stay consistent with previous versions; check the density error with verboseEnergy = true.
    ## There are two ways to calculate the equilibrium: poissonOnly = true (default) solves only the Poisson equation for vanishing quasi Fermi potentials
    ## poissonOnly = false solves the full system.
    solution = equilibrium_solve!(ctsys; control, vacancyEnergyCalculation, energyDigits = 3, poissonOnly)
    inival = solution
    solutionEQ = inival

    if Plotter !== nothing
        label_solution, label_density, label_energy, label_BEE = set_plotting_labels(data)

        ## add labels for anion vacancy
        label_energy[1, p.iphia] = "\$E_a-q\\psi\$"; label_energy[2, p.iphia] = "\$ - q \\varphi_a\$"; label_BEE[p.iphia] = "\$E_a\$"
        label_density[p.iphia] = "\$ n_a \$";      label_solution[p.iphia] = "\$ \\varphi_a\$"

        plot_densities!(vis[1, 2], ctsys, solution, "Initial condition", label_density)
        plot_solution!(vis[2, 1], ctsys, solution, "Initial condition", label_solution)
    end

    if test == false
        println("*** done\n")
    end

    ################################################################################
    if test == false
        println("IV Measurement loop")
    end
    ################################################################################

    ## put here back the homogeneous Neumann boundary conditions.
    ctsys.fvmsys.boundary_factors[p.iphia, p.bregionJ2] = 0.0
    ctsys.fvmsys.boundary_values[p.iphia, p.bregionJ2] = 0.0

    sol = solve(ctsys; inival, times = (0.0, tend), control)

    if Plotter !== nothing
        tsol = sol(tend)

        plot_densities!(vis[2, 2], ctsys, tsol, "Densities at end time", label_density)
        plot_solution!(vis[3, 1], ctsys, tsol, "Solution at end time", label_solution)
    end

    if test == false
        println("*** done\n")
    end

    ################################################################################
    if test == false
        println("Reverse scan protocol")
    end
    ################################################################################
    inivalReverse = sol(tend)
    solReverse = solve(ctsys; inival = inivalReverse, times = (tend, 2 * tend), control)

    if test == false
        println("*** done\n")
    end

    ################################################################################
    if test == false
        println("IV Curve calculation")
    end
    ################################################################################

    factory = TestFunctionFactory(ctsys)
    tf = testfunction(factory, [p.bregionDonor], [p.bregionAcceptor])

    tvalues = sol.t
    number_tsteps = length(tvalues)
    biasValues = scanProtocol.(tvalues)
    IV = zeros(0)

    for istep in 2:number_tsteps
        Δt = tvalues[istep] - tvalues[istep - 1] # Time step size
        inival = sol.u[istep - 1]
        solution = sol.u[istep]

        I = integrate(ctsys, tf, solution, inival, Δt)

        current = 0.0
        for ii in 1:(p.numberOfCarriers + 1)
            current = current + I[ii]
        end

        push!(IV, current)

    end

    tvaluesReverse = solReverse.t
    number_tstepsReverse = length(tvaluesReverse)
    biasValuesReverse = scanProtocol.(tvaluesReverse)
    IVReverse = zeros(0)

    for istep in 2:number_tstepsReverse
        Δt = tvaluesReverse[istep] - tvaluesReverse[istep - 1] # Time step size
        inival = solReverse.u[istep - 1]
        solution = solReverse.u[istep]

        I = integrate(ctsys, tf, solution, inival, Δt)

        current = 0.0
        for ii in 1:(p.numberOfCarriers + 1)
            current = current + I[ii]
        end

        push!(IVReverse, current)

    end

    if Plotter !== nothing
        scalarplot!(
            vis[3, 2],
            tvalues,
            biasValues;
            clear = false,
            markershape = :cross,
            markersize = 8,
            color = "blue",
            label = "forward",
            legend = :cc,
            xlabel = L"\text{time [s]}",
            ylabel = L"\text{voltage [V]}",
            title = "Applied bias over time"
        )

        scalarplot!(
            vis[3, 2],
            tvaluesReverse,
            biasValuesReverse;
            clear = false,
            markershape = :cross,
            markersize = 8,
            color = "orange",
            label = "reverse",
            legend = :cc
        )

        scalarplot!(
            vis[4, 1],
            biasValues[2:end],
            -IV .* (cm^2) .* 1.0e3;
            linewidth = 2,
            label = "forward",
            legend = :cc,
            color = "blue",
            xlabel = L"\text{applied bias [V]}",
            ylabel = L"current density [$\frac{\text{mA}}{\text{cm}^2}$]",
            title = "Total current",
            clear = false
        )

        scalarplot!(
            vis[4, 1],
            biasValuesReverse[2:end],
            -IVReverse .* (cm^2) .* 1.0e3;
            linewidth = 2,
            label = "reverse",
            legend = :cc,
            color = "orange",
            clear = false
        )

        if userdefinedGeneration
            scalarplot!(
                vis[4, 2],
                coord,
                data.generationData;
                xlabel = L"\text{space [m]}",
                ylabel = L"photogeneration [$\frac{1}{\text{cm}^3 s}$]",
                title = "Photogeneration"
            )
        else
            colors = ["blue", "orange", "green"]

            for ireg in 1:p.numberOfRegions
                subg = subgrid(grid, [ireg])
                scalarplot!(
                    vis[4, 2],
                    subg,
                    BeerLambert(ctsys, ireg, subg[Coordinates])';
                    clear = false,
                    color = colors[ireg],
                    label = "region $ireg",
                    legend = :cc,
                    xlabel = L"\text{space [m]}",
                    ylabel = L"photogeneration [$\frac{1}{\text{cm}^3 s}$]",
                    title = "Photogeneration"
                )
            end
        end

        reveal(vis)
    end

    if test == false
        println("*** done\n")
    end

    ################################################################################
    if test == false
        println("Compute fill factor and efficiency")
    end
    ################################################################################

    bias = biasValues[2:end]
    IV = -IV

    powerDensity = bias .* (IV)           # power density function
    MaxPD, indexPD = findmax(powerDensity)

    open_circuit = compute_open_circuit_voltage(bias, IV)

    IncidentLightPowerDensity = 1000.0 * W / m^2

    fillfactor = 100.0 .* (bias[indexPD] * IV[indexPD]) / (IV[1] * open_circuit)

    efficiency = 100.0 .* bias[indexPD] * IV[indexPD] / IncidentLightPowerDensity

    if test == false
        println(" ")
        println("The fill factor is $(round(fillfactor, digits = 3)) %.")
        println("The efficiency  is $(round(efficiency, digits = 3)) %.")
        println("The open circuit voltage  is $(round(open_circuit, digits = 3)) V.")
        println(" ")
    end

    if test == false
        println("*** done\n")
    end

    if test == false
        integral = integrated_density(ctsys, sol = solution, icc = p.iphia, ireg = p.regionIntrinsic)

        println("Calculated average vacancy density is: ", integral / data.regionVolumes[p.regionIntrinsic])
        println(" ")
        if vacancyEnergyCalculation
            vacancyEnergy = data.params.bandEdgeEnergy[p.iphia, p.regionIntrinsic] / data.constants.q
            println("Value for vacancy energy is: ", vacancyEnergy, " eV. Save this value for later use.")
            println("We recommend to calculate it on a fine grid.")
            println(" ")
        end
    end

    testval = sum(filter(!isnan, solutionEQ)) / length(solutionEQ) # when using sparse storage, we get NaN values in solution
    return testval

end #  main

function test()
    testval = -1.043650206468409; testvalvacancyEnergyCalculation = -1.046195159158462
    return main(test = true, vacancyEnergyCalculation = true) ≈ testval &&
        main(test = true, vacancyEnergyCalculation = false) ≈ testvalvacancyEnergyCalculation &&
        main(test = true, userdefinedGeneration = true) ≈ testval &&
        main(test = true, vacancyEnergyCalculation = true, poissonOnly = false) ≈ testval &&
        main(test = true, vacancyEnergyCalculation = false, poissonOnly = false) ≈ testvalvacancyEnergyCalculation &&
        main(test = true, userdefinedGeneration = true, poissonOnly = false) ≈ testval
end

end # module
