###########################################################
###########################################################

"""
$(TYPEDSIGNATURES)

Function which calculates the equilibrium solution in case of non-present fluxes and zero bias.

If `poissonOnly = true`, the equilibrium is computed from a reduced Poisson-only system
(φ_n = φ_p = 0) with the electroneutral potential as initial guess and Dirichlet value
at Ohmic contacts. `psi0Values` (one value per cell region) can be passed to skip the
bisection in [`electroNeutralSolutionBisection`](@ref).

"""
function equilibrium_solve!(
        ctsys::System; inival = VoronoiFVM.unknowns(ctsys.fvmsys, inival = 0.0),
        control = VoronoiFVM.NewtonControl(), nonlinear_steps = 20.0,
        vacancyEnergyCalculation::Bool = false,
        poissonOnly::Bool = false, psi0Vector = nothing,
        verbose::Bool = false, maxiter::Int64 = 15, energyDigits::Int64 = 4, ionDensityTol::Float64 = 0.0, verboseEnergy = false
    ) # last ones are extended-only keywords for vacancyEnergyCalculation = true

    if poissonOnly
        # without energy calculation, one Poisson-only solve is enough
        if !vacancyEnergyCalculation
            return _equilibrium_solve_poisson!(ctsys; control, psi0Vector)
        end
    end

    # by default vacancyEnergyCalculation is false
    # argument poissonOnly is provided, so that it can be used for vacancyEnergyCalculation = true
    return _equilibrium_solve!(Val(vacancyEnergyCalculation), ctsys; inival, control, nonlinear_steps, verbose, maxiter, energyDigits, ionDensityTol, verboseEnergy, poissonOnly)

end

"""
$(TYPEDSIGNATURES)

If Newton does not converge from ψ0 directly, solve the Poisson-only system via VoronoiFVM embedding (homotopy):
the space charge is scaled with p ∈ [0, 1], p = 0: linear Poisson, p = 1: full problem.
Same idea as the λ1 loop for the full system, but with adaptive step size control. Returns the solution at p = 1.

"""
function _poisson_solve_embedded(ctsys, psi0Vector, control)

    eqsys = poisson_system(ctsys; embedding = true)
    inival = _poisson_inival(eqsys, psi0Vector, ctsys.fvmsys.physics.data)

    ipsi = 1

    embed_control = deepcopy(control) # original control unchanged for full system solves
    embed_control.handle_exceptions = true # failed Newton solve -> smaller step in p
    embed_control.Δp = 0.01     # initial step in p, small enough to avoid failed first steps (e.g. Ex103)
    embed_control.Δp_grow = 10.0 # step growth after successful steps: 0.01, 0.11, 1 (if Δu_opt does not limit)
    embed_control.Δp_min = 1.0e-6
    embed_control.damp_initial = 1.0
    embed_control.Δu_opt = 0.5  # max. desired change of ψ (V) per step in p

    # default in VoronoiFVM: delta = (system, u, v, t, Δt) -> norm(system, u - v, Inf) (all species)
    # measure Δu only on ψ
    embed_control.delta = (sys, u, v, t, Δt) -> VoronoiFVM.norm(u[ipsi, :] - v[ipsi, :], Inf)

    tsol = VoronoiFVM.solve(eqsys; inival, control = embed_control, embed = [0.0, 1.0])

    # with handle_exceptions = true, the embedding may return before reaching p = 1
    if !(tsol.t[end] ≈ 1.0)
        error("poissonOnly = true: embedding stopped at p = $(tsol.t[end]) < 1. Use poissonOnly = false or adjust Newton control parameters.")
    end

    return tsol.u[end]
end

"""
$(TYPEDSIGNATURES)

Alternative base implementation of equilibrium_solve: poissonOnly = true.
Also used for each energy evaluation if vacancyEnergyCalculation = true.

"""
function _equilibrium_solve_poisson!(ctsys::System; control, psi0Vector = nothing)

    grid = ctsys.fvmsys.grid
    data = ctsys.fvmsys.physics.data
    params = ctsys.fvmsys.physics.data.params
    paramsnodal = ctsys.fvmsys.physics.data.paramsnodal
    bnode = grid[BFaceNodes]
    ipsi = data.index_psi
    (; k_B, q) = data.constants

    # we set zero voltage for each charge carrier at all outer boundaries
    for ibreg in grid[BFaceRegions]
        set_contact!(ctsys, ibreg, Δu = 0.0)
    end

    # check whether nodal parameters are given
    nodalParams = !iszero(paramsnodal.doping) || !iszero(paramsnodal.densityOfStates) || !iszero(paramsnodal.bandEdgeEnergy)

    if nodalParams && isnothing(psi0Vector)
        # nodal parameters: electroneutral solution per node
        psi0Vector = electroNeutralSolutionBisection(ctsys; nodal = true)
    else
        # no nodal parameters: electroneutral solution per region
        if isnothing(psi0Vector)
            psi0Vector = electroNeutralSolutionBisection(ctsys)
        end
    end

    # store psi0 for all boundary faces in params.bψEQ (read by poisson_breaction! for OhmicContact)
    bfaceregions = grid[BFaceRegions]
    for ibface in 1:ExtendableGrids.num_bfaces(grid)
        params.bψEQ[bfaceregions[ibface]] = psi0Vector[bnode[1, ibface]]
    end

    # we use a smaller system with N unknowns for the equilibrium solution.
    # without ionic carriers: direct solve, with embedding as fallback.
    # with ionic carriers: embedding right away, since the high ionic charge
    # typically lets the direct Newton iteration oscillate (e.g. Ex103).
    if isempty(data.ionicCarrierList)
        eqsys = poisson_system(ctsys)
        inival = _poisson_inival(eqsys, psi0Vector, data)

        eqsol = try
            VoronoiFVM.solve(eqsys; inival, control)
        catch err
            # only retry if the Newton iteration itself failed
            if !(err isa Union{VoronoiFVM.AssemblyError, VoronoiFVM.ConvergenceError})
                rethrow()
            end
            _poisson_solve_embedded(ctsys, psi0Vector, control)
        end
    else
        eqsol = _poisson_solve_embedded(ctsys, psi0Vector, control)
    end

    # extend the solution to the full 3N system
    sol = VoronoiFVM.unknowns(ctsys.fvmsys, inival = 0.0)   # φn = φp = 0
    sol[ipsi, :] .= eqsol[1, :]

    if data.barrierLoweringInfo.BarrierLoweringOn == BarrierLoweringOn
        ipsiStandard = data.barrierLoweringInfo.ipsiStandard
        ipsiGrad = data.barrierLoweringInfo.ipsiGrad
        sol[ipsiStandard, :] .= eqsol[2, :] # reduced ipsiStandard solution
        # ipsiGrad only lives on the two outer contacts (1D, see generic_operator!)
        for inode in (1, num_nodes(grid))
            sol[ipsiGrad, inode] = eqsol[3, inode] # reduced ipsiGrad solution
        end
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

    # set now calculationType to OutOfEquilibrium for further calculations
    data.calculationType = OutOfEquilibrium

    # loop for generation
    inival = sol # extended equilibrium solution as initial value for the full system
    if data.generationModel != GenerationNone

        # this flag is needed, when the user e.g. defines customized contactVoltageFunctions. Set it to false at the beginning
        data.generationComplete = false

        # since the constant which represents the constant quasi Fermi potential of anion vacancies is undetermined, we need
        # to fix it in this loop, since we have no applied bias. Otherwise we get convergence errors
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
            # turn slowly generation on
            ctsys.data.λ2 = LAMBDA[istep + 1]

            if control.verbose == "n"
                println("increase generation with λ2 = $(ctsys.data.λ2)")
            end

            sol = VoronoiFVM.solve(ctsys.fvmsys, inival = inival, control = control)
            inival = sol
        end
    end # generation loop

    # put here back the homogeneous Neumann boundary conditions.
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

    # this flag is needed, when the user e.g. defines customized contactVoltageFunctions
    data.generationComplete = true

    # save changes on fvmsys of VoronoiFVM likewise in ctsys.data
    ctsys.data = ctsys.fvmsys.physics.data

    return sol
end


"""
$(TYPEDSIGNATURES)

Base implementation of equilibrium_solve: vacancyEnergyCalculation = false

"""
function _equilibrium_solve!(
        ::Val{false}, ctsys::System; inival, control, nonlinear_steps,
        verbose, maxiter, energyDigits, ionDensityTol, verboseEnergy, poissonOnly = false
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
        verbose, maxiter, energyDigits, ionDensityTol, verboseEnergy, poissonOnly = false
    )

    data = ctsys.fvmsys.physics.data
    params = data.params

    # base equilibrium solve, used for each energy evaluation
    base_solve() = poissonOnly ?
        _equilibrium_solve_poisson!(ctsys; control) :
        _equilibrium_solve!(
            Val(false), ctsys; inival, control, nonlinear_steps, verbose,
            maxiter, energyDigits, ionDensityTol, verboseEnergy
        )

    # if no ionic carriers defined -> return equilibrium solution
    if isempty(data.ionicCarrierList)
        return base_solve()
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
                sol_try = base_solve()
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

Compute the electro-neutral solution ``\\psi_0`` with a bisection approach.
For each cell region, the root of [`rhs_poisson_equilibrium`](@ref) (space charge density as a function of ``\\psi``)
is determined by bisection. The interval starts at ``[E_{\\min}/q - 10 \\, U_T, \\, E_{\\max}/q + 10 \\, U_T]``, where ``E_{\\min}``, ``E_{\\max}``
are the smallest and largest band-edge energies in the region, and is widened until it encloses a sign change.
In contrast to [`electroNeutralSolution`](@ref), which uses an analytic expression, this works for
arbitrary statistics functions `data.F` and also includes ionic and trap carriers in the regions where they are defined.

Returns a vector with one value per region. If `nodal = true`, the root is computed in each node instead
(including nodal doping, density of states and band-edge energies) and a vector with one value per node is returned.
"""
function electroNeutralSolutionBisection(ctsys; nodal::Bool = false)

    grid = ctsys.fvmsys.grid
    data = ctsys.fvmsys.physics.data
    (; k_B, q) = data.constants
    params = data.params
    paramsnodal = data.paramsnodal

    UT = k_B * params.temperature / q
    iphin = data.bulkRecombination.iphin # integer index of φ_n
    iphip = data.bulkRecombination.iphip # integer index of φ_p

    # root of f by bisection, interval around the band edges [Emin, Emax]
    function bisection(f, Emin, Emax)
        # widen the interval until it encloses a sign change
        Δ = 10 * UT
        for _ in 1:20
            f(Emin - Δ) * f(Emax + Δ) <= 0 && break
            Δ *= 2
        end
        return find_zero(f, (Emin - Δ, Emax + Δ), Roots.Bisection())
    end

    # nodal = false: one value per region (default implementation)
    if !nodal
        psi0Values = zeros(num_cellregions(grid))

        for ireg in 1:num_cellregions(grid)
            f = ψ -> rhs_poisson_equilibrium(ctsys, ireg, ψ)
            Emin, Emax = extrema(view(params.bandEdgeEnergy, :, ireg)) ./ q

            psi0Values[ireg] = bisection(f, Emin, Emax)
        end

        # doping per region
        dopingAbs = zeros(num_cellregions(grid))
        for ireg in 1:num_cellregions(grid)
            dopingAbs[ireg] = abs(params.doping[iphin, ireg] - params.doping[iphip, ireg])
        end

        # extend electroneutral solution per region -> one value per node
        cellnodes, cellregions = grid[CellNodes], grid[CellRegions]
        psi0Vector = zeros(num_nodes(grid)) # size of \psi0
        for ireg in sortperm(dopingAbs) # ascending: the strongest doping is written last
            nodes = unique(cellnodes[:, cellregions .== ireg]) # no duplicates
            psi0Vector[nodes] .= psi0Values[ireg]
        end

        return psi0Vector
    end

    # nodal = true: one value per node
    cellnodes, cellregions = grid[CellNodes], grid[CellRegions]
    psi0Vector = zeros(num_nodes(grid))

    for ireg in 1:num_cellregions(grid)
        nodes = unique(cellnodes[:, cellregions .== ireg]) # interface nodes: the last region wins
        for inode in nodes
            f = ψ -> rhs_poisson_equilibrium(ctsys, ireg, ψ; inode = inode)
            Emin, Emax = extrema(view(params.bandEdgeEnergy, :, ireg) .+ view(paramsnodal.bandEdgeEnergy, :, inode)) ./ q

            psi0Vector[inode] = bisection(f, Emin, Emax)
        end
    end

    return psi0Vector

end

"""
$(TYPEDSIGNATURES)

Right-hand side of the Poisson equation, i.e. the space charge density, in the cell region `ireg`
as a function of the electrostatic potential `ψ` under **equilibrium conditions**, i.e. for vanishing
quasi Fermi potentials ``\\varphi_\\alpha = 0``:
```math
-q \\Big( \\sum_\\alpha z_\\alpha \\big( N_\\alpha \\, \\mathcal{F}_\\alpha(\\eta_\\alpha) - C_\\alpha \\big) - C \\Big),
\\qquad \\eta_\\alpha = \\frac{z_\\alpha}{k_B T} (E_\\alpha - q \\psi).
```
The sum runs over electrons and holes and over the ionic and trap carriers present in region `ireg`.
The statistics functions ``\\mathcal{F}_\\alpha`` are taken from `data.F`.

If a node `inode` is given, ``N_\\alpha`` and ``E_\\alpha`` include the nodal density of states and band-edge
energies, and ``C`` is the nodal doping (same as in `_poisson_reaction!`). Otherwise ``C = 0`` and only region values are used.
The root of this function in ``\\psi`` is the electro-neutral potential of the region (or node), which is
used in [`electroNeutralSolutionBisection`](@ref) and for the Dirichlet values of the equilibrium Poisson problem.
"""
function rhs_poisson_equilibrium(ctsys, ireg, ψ; inode = nothing)

    data = ctsys.fvmsys.physics.data
    (; k_B, q) = data.constants
    params = data.params
    paramsnodal = data.paramsnodal
    T = params.temperature

    # band-edge energy and density of states: region value (+ nodal value, if a node is given),
    # same as get_BEE!/get_DOS! in _poisson_reaction!
    Ecc(icc) = isnothing(inode) ? params.bandEdgeEnergy[icc, ireg] : params.bandEdgeEnergy[icc, ireg] + paramsnodal.bandEdgeEnergy[icc, inode]
    Ncc(icc) = isnothing(inode) ? params.densityOfStates[icc, ireg] : params.densityOfStates[icc, ireg] + paramsnodal.densityOfStates[icc, inode]

    # initialize rhs
    rhs = 0.0 # will be a function of ψ

    # electrons and holes
    for icc in data.electricCarrierList
        icc = data.chargeCarrierList[icc]
        eta = params.chargeNumbers[icc] / (k_B * T) * (Ecc(icc) - q * ψ)  # compute eta without quasi Fermi potentials

        rhs = rhs - params.chargeNumbers[icc] * params.doping[icc, ireg]  # subtract doping
        rhs = rhs + params.chargeNumbers[icc] * Ncc(icc) * data.F[icc](eta)  # add charge carrier
    end

    # if ionic carriers are present
    for iicc in data.ionicCarrierList # ∈ Array{IonicCarrier, 1}
        # add ionic carriers only in defined regions
        if ireg ∈ iicc.regions
            icc = iicc.ionicCarrier           # species number chosen by user
            icc = data.chargeCarrierList[icc] # find correct index within chargeCarrierList (Array{QType, 1})

            eta = params.chargeNumbers[icc] / (k_B * T) * (Ecc(icc) - q * ψ)  # compute eta without quasi Fermi potentials

            rhs = rhs - params.chargeNumbers[icc] * params.doping[icc, ireg]  # subtract doping
            rhs = rhs + params.chargeNumbers[icc] * Ncc(icc) * data.F[icc](eta)  # add charge carrier
        end
    end

    # if trap carriers are present
    for iicc in data.trapCarrierList
        # add trap carriers only in defined regions (otherwise get NaN error)
        if ireg ∈ iicc.regions
            icc = iicc.trapCarrier            # species number chosen by user
            icc = data.chargeCarrierList[icc] # find correct index within chargeCarrierList (Array{QType, 1})

            eta = params.chargeNumbers[icc] / (k_B * T) * (Ecc(icc) - q * ψ)  # compute eta without quasi Fermi potentials

            rhs = rhs - params.chargeNumbers[icc] * params.doping[icc, ireg]  # subtract doping
            rhs = rhs + params.chargeNumbers[icc] * Ncc(icc) * data.F[icc](eta)  # add charge carrier
        end
    end

    # add nodal doping
    if !isnothing(inode)
        rhs = rhs - paramsnodal.doping[inode]
    end

    # multiply everything with elementary charge
    rhs = - q * rhs

    return rhs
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
