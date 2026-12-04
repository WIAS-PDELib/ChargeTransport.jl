#=
# PSC with series and shunt resistance (1D).
([source code](@__SOURCE_URL__))

Simulating stationary I-V curves of a three layer PSC device PCBM | MAPI | PTAA under
illumination, connected to a simple external circuit: a series resistance ``R_s`` between the
voltage source ``V_{app}`` and the contact on the PTAA side, and a shunt resistance ``R_{sh}``
between this contact and the grounded contact on the PCBM side.

The voltage ``V`` at the device terminal is an additional unknown. With the conductances
``g_s = 1/R_s`` and ``g_{sh} = 1/R_{sh}`` (per unit area), Kirchhoff's current law at the
terminal reads

``G(V) = g_s (V_{app} - V) - J(V) - g_{sh} V = 0,``

where ``J(V)`` is the current density through the device with ``V`` applied at the contact.
This scalar equation is solved with a secant method around the unchanged drift-diffusion
system: every trial value of ``V`` is one stationary solve with ``V`` as the contact voltage.
``R_s = 0`` gives the usual contact (``V = V_{app}``).

As a check, the curves with resistances are compared with the lumped circuit applied to the
curve without resistances ``(V_j, J_j)``:
``V_{app} = V_j + R_s (J_j + V_j/R_{sh})`` and ``J_{ext} = J_j + V_j/R_{sh}``.
=#

module Ex113_PSC_SeriesShuntResistance

using ChargeTransport
using ExtendableGrids
using GridVisualize
using LaTeXStrings

## Terminal voltage V with G(V) = g_s (V_app - V) - J(V) - g_sh V = 0 (secant method).
## device(V) returns (solution, J); V0 is the first guess and slope0 a guess of dG/dV (or NaN).
## The first step may use slope0, but V is only accepted with a slope from the current iteration.
function circuit_solve(device, gs, gsh, Vapp, V0, slope0; tolV = 1.0e-8, maxiter = 40, ΔVmax = 0.2)
    if isinf(gs) # usual contact: V = V_app
        solution, J = device(Vapp)
        return solution, J, Vapp, slope0
    end
    G(V, J) = gs * (Vapp - V) - J - gsh * V
    solution0, J0 = device(V0)
    G0 = G(V0, J0)
    dV = (isfinite(slope0) && slope0 < 0) ? -clamp(G0 / slope0, -ΔVmax, ΔVmax) : 1.0e-4
    abs(dV) < 1.0e-7 && (dV = copysign(1.0e-7, dV))
    V1 = V0 + dV
    for _ in 2:maxiter
        solution1, J1 = device(V1)
        G1 = G(V1, J1)
        slope = (G1 - G0) / (V1 - V0)
        V2 = V1 - clamp(G1 / slope, -ΔVmax, ΔVmax)
        abs(V2 - V1) < tolV && return solution1, J1, V1, slope
        V0, G0 = V1, G1
        V1 = V2
    end
    return error("secant method did not converge for V_app = $Vapp V")
end

## short-circuit current, open-circuit voltage and fill factor of an ascending I-V curve
function iv_metrics(Vapp, J)
    Jsc = linear_interpolation(Vapp, J, 0.0)
    i = findfirst(>(0), J)
    Voc = Vapp[i - 1] - J[i - 1] * (Vapp[i] - Vapp[i - 1]) / (J[i] - J[i - 1])
    mpp = findall(v -> 0 <= v <= Voc, Vapp)
    FF = maximum(-Vapp[mpp] .* J[mpp]) / (Voc * (-Jsc))
    return Jsc, Voc, FF
end

function linear_interpolation(x, y, x0)
    i = clamp(searchsortedlast(x, x0), 1, length(x) - 1)
    return y[i] + (y[i + 1] - y[i]) * (x0 - x[i]) / (x[i + 1] - x[i])
end

## node coordinates of one layer, graded from hmin at both faces to hmax inside
function layer_coord(x0, x1, hmin, hmax)
    xm = (x0 + x1) / 2
    return glue(geomspace(x0, xm, hmin, hmax), geomspace(xm, x1, hmax, hmin))
end

# supported Plotters are GLMakie and PythonPlot
# you can set verbose also to true to display some solver information
function main(;
        Plotter = nothing, verbose = false, test = false,
        parameter_set = Params_PSC_PCBM_MAPI_PTAA, # choose the parameter set
        resistances = [(5.0, Inf), (0.0, 500.0), (5.0, 500.0)], # (R_s, R_sh) in Ohm cm^2
        ΔV = 0.02,                                  # voltage step of the I-V curves in V
    )

    @local_unitfactors nm cm V mA Ω

    p = parameter_set()

    ################################################################################
    if test == false
        println("Set up grid and regions")
    end
    ################################################################################

    hmin = 1.1 * nm
    coord = layer_coord(0.0, p.heightLayers[1], hmin, 1.1 * nm)
    coord = glue(coord, layer_coord(p.heightLayers[1], p.heightLayers[2], hmin, 4.2 * nm))
    coord = glue(coord, layer_coord(p.heightLayers[2], p.heightLayers[3], hmin, 1.1 * nm))
    grid = simplexgrid(coord)

    ## cellmask! for defining the subregions and assigning region number
    cellmask!(grid, [0.0], [p.heightLayers[1]], p.regionETL, tol = 1.0e-18)
    cellmask!(grid, [p.heightLayers[1]], [p.heightLayers[2]], p.regionPero, tol = 1.0e-18)
    cellmask!(grid, [p.heightLayers[2]], [p.heightLayers[3]], p.regionHTL, tol = 1.0e-18)

    ## bfacemask! for setting different boundary regions
    bfacemask!(grid, [0.0], [0.0], p.bregionLeft, tol = 1.0e-18)
    bfacemask!(grid, [p.h_total], [p.h_total], p.bregionRight, tol = 1.0e-18)
    bfacemask!(grid, [p.heightLayers[1]], [p.heightLayers[1]], p.bregionJ1, tol = 1.0e-18)
    bfacemask!(grid, [p.heightLayers[2]], [p.heightLayers[2]], p.bregionJ2, tol = 1.0e-18)

    if Plotter !== nothing
        vis = GridVisualizer(; Plotter, layout = (2, 1), size = (1550, 800))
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

    data = Data(grid, p.numberOfCarriers)

    data.F[p.iphin] = FermiDiracOneHalfTeSCA
    data.F[p.iphip] = FermiDiracOneHalfTeSCA

    data.bulkRecombination = set_bulk_recombination(;
        iphin = p.iphin, iphip = p.iphip,
        bulk_recomb_Auger = true,
        bulk_recomb_radiative = true,
        bulk_recomb_SRH = true
    )

    ## Schottky contacts: grounded Ag on PCBM (left), ITO on PTAA (right) connected to the circuit
    data.boundaryType[p.bregionLeft] = SchottkyContact
    data.boundaryType[p.bregionRight] = SchottkyContact

    data.generationModel = GenerationBeerLambert

    data.params = Params(p)
    ctsys = System(grid, data, unknown_storage = :dense)

    if test == false
        println("*** done\n")
    end
    ################################################################################
    if test == false
        println("Compute solution in thermodynamic equilibrium and switch on the light")
    end
    ################################################################################

    control = SolverControl()
    control.verbose = verbose
    control.maxiters = 300
    control.damp_initial = 0.1
    control.damp_growth = 1.21

    ## initial guess: electric potential linear between the two contacts
    inival = unknowns(ctsys)
    inival[data.index_psi, :] .= (-p.WFLeft .+ (p.WFLeft - p.WFRight) .* coord ./ p.h_total) ./ p.q
    inival[p.iphin, :] .= 0.0
    inival[p.iphip, :] .= 0.0

    ## equilibrium_solve! also ramps up the generation (at zero applied voltage)
    solution = equilibrium_solve!(ctsys, inival = inival, control = control)

    ## stationary solve with V at the contact on the PTAA side, returns the solution and the current
    sJ = 1.0
    function device(u, Vc)
        set_contact!(ctsys, p.bregionRight, Δu = Vc)
        u1 = solve(ctsys; inival = u, control = control)
        return u1, sJ * get_current_val(ctsys, u1)
    end

    ## sign convention: the photocurrent at short circuit is negative
    solution, J0 = device(solution, 0.0)
    sJ = -sign(J0)

    if test == false
        println("*** done\n")
    end
    ################################################################################
    if test == false
        println("I-V curve without resistances")
    end
    ################################################################################

    Vref = collect(range(-0.2, 1.3, step = ΔV)) .* V
    for Vc in range(0.0, Vref[1], step = -ΔV) # go down to the first voltage
        solution, _ = device(solution, Vc)
    end
    solutionLow = solution

    Jref = similar(Vref)
    for (j, Vc) in enumerate(Vref)
        solution, Jref[j] = device(solution, Vc)
    end

    if test == false
        println("*** done\n")
    end
    ################################################################################
    if test == false
        println("I-V curves with series and shunt resistance")
    end
    ################################################################################

    curves = [(0.0, Inf, Vref, Jref)]
    for (Rs, Rsh) in resistances
        gs, gsh = 1 / (Rs * Ω * cm^2), 1 / (Rsh * Ω * cm^2)

        ## applied voltages and currents expected from the lumped circuit
        Jext = Jref .+ gsh .* Vref
        Vapp = Vref .+ Rs * Ω * cm^2 .* Jext

        ## solve at these applied voltages; the first guesses do not use Vref
        Vterm, Jsim = similar(Vapp), similar(Vapp)
        u, Vt, slope = solutionLow, Vapp[1], NaN
        for j in eachindex(Vapp)
            V0 = j == 1 ? Vapp[1] : Vt + (Vapp[j] - Vapp[j - 1])
            u, Jdev, Vt, slope = circuit_solve(Vx -> device(u, Vx), gs, gsh, Vapp[j], V0, slope)
            Vterm[j], Jsim[j] = Vt, Jdev + gsh * Vt
        end

        if test == false
            println("  R_s = $Rs Ohm cm^2, R_sh = $Rsh Ohm cm^2:")
            println("    max |V - V_j| = ", maximum(abs.(Vterm .- Vref)), " V")
            println("    max |J_ext - J_j - V_j/R_sh| = ", maximum(abs.(Jsim .- Jext)) * (cm^2) / mA, " mA/cm^2")
        end
        push!(curves, (Rs, Rsh, Vapp, Jsim))
    end

    if test == false
        println("\n  R_s     R_sh    Jsc (mA/cm^2)   Voc (V)   FF")
        for (Rs, Rsh, Vapp, J) in curves
            Jsc, Voc, FF = iv_metrics(Vapp, J)
            println("  ", rpad(Rs, 8), rpad(Rsh, 8), rpad(round(Jsc * (cm^2) / mA, digits = 4), 16), rpad(round(Voc, digits = 5), 10), round(FF, digits = 4))
        end
        println("*** done\n")
    end

    if Plotter !== nothing
        colors = ["black", "darkblue", "darkred", "darkgreen"]
        for (k, (Rs, Rsh, Vapp, J)) in enumerate(curves)
            scalarplot!(
                vis[2, 1], Vapp, J .* (cm^2) ./ mA;
                clear = false, color = colors[mod1(k, length(colors))],
                label = "R_s = $Rs, R_sh = $Rsh",
                xlabel = L"\text{applied voltage [V]}",
                ylabel = L"\text{current density [mA cm}^{-2}]",
                title = "I-V curves with series and shunt resistance",
                legend = :lt
            )
        end
        reveal(vis)
    end

    ## test value: sum of all simulated currents in A/m^2
    return sum(sum(J) for (_, _, _, J) in curves)

end # main

function test()
    testval = -21905.30719988517
    run = main(test = true, ΔV = 0.05)
    return abs(run - testval) <= 1.0e-6 * abs(testval)
end

end # module
