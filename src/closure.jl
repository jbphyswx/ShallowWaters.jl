"""
    closure_tendencies!(closure, C, u, v, η, Diag, S)

Fill `C.Su`, `C.Sv` and `C.Sη` (`ClosureVars`) with the tendencies of the subgrid closure `closure` (the
`Parameter` field) for the state `u`, `v`, `η` (with halo, `u` and `v` multiplied by `scale`), in the units
of `du`, `dv`, `dη`: `Δ*scale*∂u/∂t`, `Δ*scale*∂v/∂t` and `Δ*∂η/∂t`. Packages providing a closure add a
method for its type. With `closure_placement = "substep"` it is evaluated in `rhs!` and the thickness
tendency of that evaluation is added in the following `continuity!`; with `"step"` it is evaluated once per
time step on the state the dissipation uses.
"""
function closure_tendencies! end

"""Every RK substep (`closure_placement = "substep"`): evaluate the closure and add its momentum tendencies to du, dv."""
function closure_substep!(  u::AbstractMatrix,
                            v::AbstractMatrix,
                            η::AbstractMatrix,
                            Diag::DiagnosticVars,
                            S::ModelSetup)

    @unpack closure,closure_placement = S.parameters
    if closure !== nothing && closure_placement == "substep"
        closure_tendencies!(closure,Diag.Closure,u,v,η,Diag,S)
        add_closure_momentum!(Diag.Tendencies.du,Diag.Tendencies.dv,Diag.Closure)
    end
end

"""Add the closure's momentum tendencies to the interior points of du, dv."""
function add_closure_momentum!( du::AbstractMatrix{Tprog},
                                dv::AbstractMatrix{Tprog},
                                C::ClosureVars) where {Tprog}

    @unpack Su,Sv = C

    @inbounds for j ∈ axes(Su,2)
        for i ∈ axes(Su,1)
            du[i+2,j+2] += Tprog(Su[i,j])
        end
    end

    @inbounds for j ∈ axes(Sv,2)
        for i ∈ axes(Sv,1)
            dv[i+2,j+2] += Tprog(Sv[i,j])
        end
    end
end

"""Add the closure's thickness tendency to the interior points of dη."""
function add_closure_thickness!(dη::AbstractMatrix{Tprog},C::ClosureVars) where {Tprog}

    @unpack Sη = C

    @inbounds for j ∈ axes(Sη,2)
        for i ∈ axes(Sη,1)
            dη[i+1,j+1] += Tprog(Sη[i,j])
        end
    end
end

"""Once per time step (`closure_placement = "step"`): update u, v, η by the closure's tendencies over the
dissipation time step `Δt_diff`."""
function add_closure_step!( u::AbstractMatrix{Tprog},
                            v::AbstractMatrix{Tprog},
                            η::AbstractMatrix{Tprog},
                            C::ClosureVars,
                            S::ModelSetup) where {Tprog}

    @unpack Su,Sv,Sη = C
    @unpack Δt_diff = S.grid

    @inbounds for j ∈ axes(Su,2)
        for i ∈ axes(Su,1)
            u[i+2,j+2] += Δt_diff*Tprog(Su[i,j])
        end
    end

    @inbounds for j ∈ axes(Sv,2)
        for i ∈ axes(Sv,1)
            v[i+2,j+2] += Δt_diff*Tprog(Sv[i,j])
        end
    end

    @inbounds for j ∈ axes(Sη,2)
        for i ∈ axes(Sη,1)
            η[i+1,j+1] += Δt_diff*Tprog(Sη[i,j])
        end
    end
end
