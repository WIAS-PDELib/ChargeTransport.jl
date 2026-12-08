###########################################################
###########################################################

"""
$(TYPEDSIGNATURES)

Function which calculates the equilibrium solution in case of non-present fluxes and zero bias.

"""

function equilibrium_solve!(
        ctsys::System; inival = VoronoiFVM.unknowns(ctsys.fvmsys, inival = 0.0),
        control = VoronoiFVM.NewtonControl(), nonlinear_steps = 20.0,
        vacancyEnergyCalculation::Bool = false, verbose::Bool = false,
        maxiter::Int64 = 15, energyDigits::Int64 = 4, ionDensityTol::Float64 = 0.0, verboseEnergy = false
    ) # last ones are extended-only keywords for vacancyEnergyCalculation = true

    ## by default vacancyEnergyCalculation is false as it is only needed for ionic carriers
    return _equilibrium_solve!(
        Val(vacancyEnergyCalculation), ctsys; inival = inival, control = control,
        nonlinear_steps = nonlinear_steps, verbose = verbose,
        maxiter = maxiter, energyDigits = energyDigits, ionDensityTol = ionDensityTol, verboseEnergy = verboseEnergy
    )

end


"""
$(TYPEDSIGNATURES)

Base implementation of equilibrium_solve: vacancyEnergyCalculation = false

"""
function _equilibrium_solve!(
        ::Val{false}, ctsys::System; inival, control, nonlinear_steps,
        verbose = verbose, maxiter, energyDigits, ionDensityTol, verboseEnergy
    )

    ctsys.fvmsys.physics.data.calculationType = InEquilibrium
    grid = ctsys.fvmsys.grid

    data = ctsys.fvmsys.physics.data
    params = ctsys.fvmsys.physics.data.params
    paramsnodal = ctsys.fvmsys.physics.data.paramsnodal
    bnode = grid[BFaceNodes]
    ipsi = data.index_psi
    (; k_B, q) = data.constants

    # We set zero voltage for each charge carrier at all outer boundaries for equilibrium calculations.
    for ibreg in grid[BFaceRegions]
        set_contact!(ctsys, ibreg, Δu = 0.0)
    end

    sol = inival

    # we slightly turn a linear Poisson problem to a nonlinear one with these variables.
    I = collect(nonlinear_steps:-1:0.0)
    LAMBDA = 10 .^ (-I)
    if ctsys.fvmsys.physics.data.boundaryType[1] != SchottkyBarrierLowering
        prepend!(LAMBDA, 0.0)
    end

    for i in eachindex(LAMBDA)

        if control.verbose == "n"
            println("λ1 = $(LAMBDA[i])")
        end
        ctsys.fvmsys.physics.data.λ1 = LAMBDA[i]
        try
            sol = VoronoiFVM.solve(ctsys.fvmsys, inival = inival, control = control)
        catch
            error("try to adjust nonlinear_steps, currently set to $(nonlinear_steps) or adjust Newton control parameters.")
        end

        inival = sol

    end

    for ibreg in grid[BFaceRegions]
        # here we assume that in multidimensions, we receive a constant value of the electric potential at the boundary
        # check for applications, where this is not the case
        bψVal = view(sol[ipsi, :], subgrid(grid, [ibreg], boundary = true))[1]
        params.bψEQ[ibreg] = bψVal
    end

    # calculate equilibrium densities (especially needed for Schottky boundary conditions)
    for icc in data.electricCarrierList
        for ibreg in grid[BFaceRegions]
            Ncc = params.bDensityOfStates[icc, ibreg] + paramsnodal.densityOfStates[icc, bnode[ibreg]]
            Ecc = params.bBandEdgeEnergy[icc, ibreg] + paramsnodal.bandEdgeEnergy[icc, bnode[ibreg]]

            eta = params.chargeNumbers[icc] / (k_B * params.temperature / q) * ((sol[icc, bnode[ibreg]] - sol[ipsi, bnode[ibreg]]) + Ecc / q)
            params.bDensityEQ[icc, ibreg] = Ncc * data.F[icc](eta)
        end
    end

    # set now calculationType to outOfEquilibrium for further calculations
    data.calculationType = OutOfEquilibrium

    ## Loop for generation
    if data.generationModel != GenerationNone

        ## this flag is needed, when the user e.g. defines customized contactVoltageFunctions. Set it to false at the beginning
        data.generationComplete = false

        ## since the constant which represents the constant quasi Fermi potential of anion vacancies is undetermined, we need
        ## to fix it in this loop, since we have no applied bias. Otherwise we get convergence errors
        for iicc in data.ionicCarrierList

            icc = iicc.ionicCarrier # species number chosen by user

            for ibreg in 1:grid[NumBFaceRegions]
                ctsys.fvmsys.boundary_factors[icc, ibreg] = 1.0e30
                ctsys.fvmsys.boundary_values[icc, ibreg] = 0.0
            end

        end
        for iicc in data.trapCarrierList

            icc = iicc.trapCarrier # species number chosen by user

            for ibreg in 1:grid[NumBFaceRegions]
                ctsys.fvmsys.boundary_factors[icc, ibreg] = 1.0e30
                ctsys.fvmsys.boundary_values[icc, ibreg] = 0.0
            end

        end

        # these values are needed for putting the generation slightly on
        I = collect(20:-1:0.0)
        LAMBDA = 10 .^ (-I)

        for istep in 1:(length(I) - 1)

            ## turn slowly generation on
            ctsys.data.λ2 = LAMBDA[istep + 1]

            if control.verbose == "n"
                println("increase generation with λ2 = $(ctsys.data.λ2)")
            end

            sol = VoronoiFVM.solve(ctsys.fvmsys, inival = inival, control = control)
            inival = sol

        end # generation loop

    end

    ## put here back the homogeneous Neumann boundary conditions.
    for iicc in data.ionicCarrierList

        icc = iicc.ionicCarrier # species number chosen by user

        for ibreg in 1:grid[NumBFaceRegions]
            ctsys.fvmsys.boundary_factors[icc, ibreg] = 0.0
            ctsys.fvmsys.boundary_values[icc, ibreg] = 0.0
        end

    end
    for iicc in data.trapCarrierList

        icc = iicc.trapCarrier # species number chosen by user

        for ibreg in 1:grid[NumBFaceRegions]
            ctsys.fvmsys.boundary_factors[icc, ibreg] = 0.0
            ctsys.fvmsys.boundary_values[icc, ibreg] = 0.0
        end

    end

    ## this flag is needed, when the user e.g. defines customized contactVoltageFunctions
    data.generationComplete = true

    # save changes on fvmsys of VoronoiFVM likewise in ctsys.data
    ctsys.data = ctsys.fvmsys.physics.data

    return sol

end


"""
$(TYPEDSIGNATURES)

Extended implementation of equilibrium_solve: vacancyEnergyCalculation = true.
Calculates the energy value for the vacancies via Broyden's method (the secant method for one ionic carrier).
We will use this method to calculate suitable values for vacancy energy levels and internally modify the corresponding parameter.

"""
function _equilibrium_solve!(
        ::Val{true}, ctsys::System; inival, control, nonlinear_steps,
        verbose, maxiter, energyDigits, ionDensityTol, verboseEnergy
    )

    data = ctsys.fvmsys.physics.data
    params = data.params

    # if no ionic carriers defined -> return equilibrium solution
    if isempty(data.ionicCarrierList)
        return _equilibrium_solve!(
            Val(false), ctsys; inival = inival, control = control,
            nonlinear_steps = nonlinear_steps, verbose = verbose,
            maxiter = maxiter, energyDigits = energyDigits, ionDensityTol = ionDensityTol, verboseEnergy = verboseEnergy
        )
    end

    #####################################################################################################
    ## collect all (carrier, region) pairs, i = 1, ..., npairs ##
    # each pair has one unknown energy E[i] = bandEdgeEnergy[pair_icc[i], pair_ireg[i]].
    # Newton needs all unknowns in one vector E with one index i, this is the lookup table.
    #
    # Example: two carriers icc = 3 and icc = 4, both only in region 2,
    #   enable_ionic_carrier!(data, ionicCarrier = 3, regions = [2], averageDensity = [1.0e24])
    #   enable_ionic_carrier!(data, ionicCarrier = 4, regions = [2], averageDensity = [1.0e24])
    #
    #   pair_icc  = [3, 4]
    #   pair_ireg = [2, 2]
    #   pair_nbar = [1.0e24, 1.0e24]
    # i.e. E[1] <-> bandEdgeEnergy[3, 2] and E[2] <-> bandEdgeEnergy[4, 2]
    pair_icc = Int64[]    # carrier of pair i
    pair_ireg = Int64[]   # region of pair i
    pair_nbar = Float64[] # target mean density of pair i

    for iicc in data.ionicCarrierList
        for (ii, ireg) in enumerate(iicc.regions) # ii = position of ireg in regions of this carrier

            icc = iicc.ionicCarrier

            # target mean density: given by user, otherwise the background charge
            if isnothing(iicc.averageDensity)
                nbar = params.doping[icc, ireg]
            else
                nbar = iicc.averageDensity[ii]
            end

            # a zero target density cannot be reached, since F⁻¹(0) = -∞
            if nbar <= 0.0
                error("Mean density of ionic carrier $icc in region $ireg is zero. Set averageDensity in enable_ionic_carrier! or a doping for this carrier.")
            end

            push!(pair_icc, icc)
            push!(pair_ireg, ireg)
            push!(pair_nbar, nbar)
        end
    end
    npairs = length(pair_icc)

    iphin = data.bulkRecombination.iphin # integer index of φ_n, for initial guess
    iphip = data.bulkRecombination.iphip # integer index of φ_p, for initial guess
    T = params.temperature
    (; k_B, q) = data.constants

    dE = 10.0^(-energyDigits) * q                        # grid spacing of the energies
    roundE(E) = round(E / q, digits = energyDigits) * q  # round energy to grid
    Finv(u) = log(u / (1 - u))                           # inverse of Fermi-Dirac of order -1

    # target function for all pairs at once, one entry per pair i:
    # same zero as (n̄_i - nbar_i) / nbar_i, but nearly linear in E_i
    function Target_F(sol)
        res = zeros(npairs)
        for i in 1:npairs
            icc = pair_icc[i]; ireg = pair_ireg[i]
            Na = params.densityOfStates[icc, ireg]
            Avgncc = integrated_density(ctsys, sol = sol, icc = icc, ireg = ireg) / data.regionVolumes[ireg]
            res[i] = Finv(Avgncc / Na) - Finv(pair_nbar[i] / Na)
        end
        return res
    end

    # define save function evaluation for the function, we want to find root of.
    # sets all energies at once, solves once and returns energies, target values and solution.
    # if the solve fails: halve the step from the last working energies E_last
    function safely_eval_TargetFunction!(E, E_last)

        for attempt in 1:6

            for i in 1:npairs
                params.bandEdgeEnergy[pair_icc[i], pair_ireg[i]] = E[i]
            end

            try
                sol_try = _equilibrium_solve!(
                    Val(false), ctsys; inival = inival, control = control,
                    nonlinear_steps = nonlinear_steps, verbose = verbose,
                    maxiter = maxiter, energyDigits = energyDigits, ionDensityTol = ionDensityTol, verboseEnergy = verboseEnergy
                )
                return E, Target_F(sol_try), sol_try
            catch err
                if verboseEnergy
                    println("        solve failed for Ea = $(round.(E ./ q, digits = energyDigits)) eV: ", err)
                end
                if isnothing(E_last)
                    # no working energies known yet -> shift all by one grid step
                    E = roundE.(E .- dE)
                else
                    # go halfway back to the last working energies
                    E_half = roundE.(E_last .+ 0.5 .* (E .- E_last))
                    if E_half == E || E_half == E_last
                        error("        solve fails at Ea = $(round.(E ./ q, digits = energyDigits)) eV, step cannot be reduced further.")
                    end
                    E = E_half
                end
            end
        end

        error("        Equilibrium solve failed 6 times, last Ea = $(round.(E ./ q, digits = energyDigits)) eV")
    end

    #####################################################################################################
    ## initial values for all E_i ##
    E = zeros(npairs)
    for i in 1:npairs
        icc = pair_icc[i]; ireg = pair_ireg[i]

        # psi from local charge neutrality of electrons and holes in region ireg
        Ec = params.bandEdgeEnergy[iphin, ireg]
        Ev = params.bandEdgeEnergy[iphip, ireg]
        Nc = params.densityOfStates[iphin, ireg]
        Nv = params.densityOfStates[iphip, ireg]
        C = params.doping[iphin, ireg] - params.doping[iphip, ireg]
        Nintr = sqrt(Nc * Nv * exp((Ec - Ev) / (-k_B * T)))
        psi_reg = (Ec + Ev) / (2 * q) - 0.5 * (k_B * T / q) * log(Nc / Nv) + (k_B * T / q) * asinh(C / (2 * Nintr))

        za = params.chargeNumbers[icc]
        Na = params.densityOfStates[icc, ireg]
        E[i] = roundE(k_B * T / za * Finv(pair_nbar[i] / Na) + q * psi_reg)
    end

    h = 1.0e-2 * q # finite difference step for the Jacobian, fixed 10 meV (independent of the grid)

    ## first evaluation ##
    E, y, sol = safely_eval_TargetFunction!(E, nothing)

    if verboseEnergy
        println("iter 1: Ea = $(round.(E ./ q, digits = energyDigits)) eV, y = $(round.(y, sigdigits = 5))")
    end

    # additional stopping criterion: mean densities deviate from their targets by less than ionDensityTol
    # (useful for several ionic carriers, where the rounded energies may oscillate in the last digit
    # and never satisfy E_new == E; never true for the default ionDensityTol = 0.0)
    if maximum(abs, y) < ionDensityTol
        return sol
    end

    ## Jacobian J[i, j] = ∂y_i / ∂E_j by forward differences, only once at the start ##
    ## we only do it at start as it would cost one extra PDE solve per iteration
    J = zeros(npairs, npairs)
    for j in 1:npairs
        E_pert = copy(E)
        E_pert[j] = E[j] + h # perturb only energy j
        E_pert, y_pert, _ = safely_eval_TargetFunction!(E_pert, E)
        # column j; divide by the actual step, the fallback may have reduced h
        J[:, j] = (y_pert .- y) ./ (E_pert[j] - E[j])
    end

    for k in 1:maxiter

        ## Newton update for all energies, rounded to the energy grid ##
        E_new = roundE.(E .- J \ y) # J \ y solves J x = y with an LU factorization

        # Newton step rounds to zero for all pairs -> best grid values reached
        if E_new == E
            # params may hold perturbed energies -> set back to the final ones
            for i in 1:npairs
                params.bandEdgeEnergy[pair_icc[i], pair_ireg[i]] = E[i]
            end
            return sol
        end

        ## evaluate the new energies ##
        E_new, y_new, sol = safely_eval_TargetFunction!(E_new, E)

        ## update J from the last two points instead of new finite differences (Broyden) ##
        # one carrier: J becomes the secant slope (y_new - y) / (E_new - E)
        s = E_new .- E
        J = J .+ ((y_new .- y) .- J * s) * s' ./ (s' * s)

        E = E_new
        y = y_new

        if verboseEnergy
            println("iter $(k + 1): Ea = $(round.(E ./ q, digits = energyDigits)) eV, y = $(round.(y, sigdigits = 5))")
        end

        # additional stopping criterion: mean densities deviate from their targets by less than ionDensityTol
        # (useful for several ionic carriers, where the rounded energies may oscillate in the last digit)
        if maximum(abs, y) < ionDensityTol
            return sol
        end
    end

    error("Energy calculation: max iteration exceeded")

end
###########################################################
###########################################################

"""
Calculates current for time dependent problem.
"""
function get_current_val(ctsys, U, Uold, Δt)

    ipsi = ctsys.fvmsys.physics.data.index_psi
    factory = VoronoiFVM.TestFunctionFactory(ctsys.fvmsys)

    # left outer boundary = 1; right outer boundary = 2 (caution with order)
    tf = testfunction(factory, [1], [2])

    IEdge = VoronoiFVM.integrate_∇TxFlux(ctsys.fvmsys, tf, U)
    IEdgeOld = VoronoiFVM.integrate_∇TxFlux(ctsys.fvmsys, tf, Uold)

    current = 0.0
    for ii in 1:(length(IEdge) - 1)
        current = current + IEdge[ii]
    end

    current = current + (IEdge[ipsi] - IEdgeOld[ipsi]) / Δt # last one corresponds to displacement current

    return current
end
###########################################################
###########################################################

"""
Calculates current for stationary problem.
"""
function get_current_val(ctsys, U)

    factory = VoronoiFVM.TestFunctionFactory(ctsys.fvmsys)

    # left outer boundary = 1; right outer boundary = 2 (caution with order)
    tf = testfunction(factory, [1], [2])

    IEdge = VoronoiFVM.integrate_∇TxFlux(ctsys.fvmsys, tf, U)

    current = 0.0
    # no displacement as we have steady state, this way last one is taken out as it corresponds to electric potential
    for ii in 1:(length(IEdge) - 1)
        current = current + IEdge[ii]
    end

    return current

end

"""
Method to calculate the integrated carrier densities.
"""
function integrated_density(ctsys; sol, icc, ireg)

    saveType = deepcopy(ctsys.data.modelType)
    ctsys.data.modelType = Transient

    integral = ChargeTransport.integrate(ctsys, storage!, sol)[icc, ireg] / (ctsys.data.params.chargeNumbers[icc] * ctsys.data.constants.q)

    ctsys.data.modelType = saveType

    return integral
end

###########################################################
###########################################################

"""

$(SIGNATURES)

For given bias vector and given IV vector this method calculates the open circuit voltage
for solar cells under illumination.
"""

function compute_open_circuit_voltage(bias::Array{Float64, 1}, IV::Array{Float64, 1})

    # http://juliamath.github.io/Interpolations.jl/latest/control/#Gridded-interpolation-1
    interpolated_IV = Interpolations.interpolate((bias,), IV, Gridded(Linear()))

    return find_zero(interpolated_IV, (bias[1], bias[end]))
end


"""

$(TYPEDSIGNATURES)

Compute the electro-neutral solution for the Boltzmann approximation.
It is obtained by setting the left-hand side in
the Poisson equation equal to zero and solving for ``\\psi``.
The charge carriers may obey different statistics functions.
Currently, this one is not well tested for the case of charge carriers beyond electrons and holes.
"""
function electroNeutralSolution(ctsys)

    grid = ctsys.fvmsys.grid
    data = ctsys.fvmsys.physics.data
    (; k_B, q) = data.constants


    params = data.params

    if params.numberOfCarriers > 2
        error("this method is currently only working for electrons and holes")
    end

    iphin = data.bulkRecombination.iphin # integer index of φ_n
    iphip = data.bulkRecombination.iphip # integer index of φ_p

    psi0Vector = zeros(num_nodes(grid))
    psi0Values = zeros(num_cellregions(grid))
    cellnodes = grid[CellNodes]
    cellregions = grid[CellRegions]

    for ireg in 1:num_cellregions(grid)

        Ec = params.bandEdgeEnergy[iphin, ireg]
        Ev = params.bandEdgeEnergy[iphip, ireg]
        T = params.temperature
        Nc = params.densityOfStates[iphin, ireg]
        Nv = params.densityOfStates[iphip, ireg]
        C = params.doping[iphin, ireg] - params.doping[iphip, ireg]       # N_D - N_A
        Nintr = sqrt(Nc * Nv * exp((Ec - Ev) / (-k_B * T)))

        psi0Values[ireg] = (Ec + Ev) / (2 * q) - 0.5 * (k_B * T / q) * log(Nc / Nv) + (k_B * T / q) * asinh(C / (2 * Nintr))

    end

    for icell in 1:size(cellnodes, 2)
        for inode in 1:size(cellnodes, 1)
            psi0Vector[cellnodes[inode, icell]] = psi0Values[cellregions[icell]]
        end
    end

    return psi0Vector

end

"""

$(TYPEDSIGNATURES)

Compute the charge density for each region separately.
"""
function charge_density(ctsys, sol)
    return VoronoiFVM.integrate(ctsys.fvmsys, reaction!, sol)[ctsys.data.index_psi, :]
end


"""

$(TYPEDSIGNATURES)

Compute the charge density, i.e. the right-hand side of Poisson's equation.

"""
function charge_density(psi0, phi, temperature, EVector, chargeNumbers, dopingVector, dosVector, FVector)
    # https://stackoverflow.com/questions/45667291/how-to-apply-one-argument-to-arrayfunction-1-element-wise-smartly-in-julia
    return sum(-chargeNumbers .* dopingVector) + sum(chargeNumbers .* dosVector .* (etaFunction(psi0, phi, temperature, EVector, chargeNumbers) .|> FVector))
end
