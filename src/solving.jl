"""
    solve_rsa(
        rg::RootGraph; optimizer, time_limit = missing, hotstart_time = 0,
        num_roots = 1, ρₐ = 0.01, ρₜ = 0.95, ρₘ_max = 0.75, ρₙₙ_max = 0.9, ρᵧ_max = 0.5, α_down = -pi/2
    )

Solve which root system architecture is represented by the graph `rg`.

The problem is formulated as a Integer Quadratic Program (IQP) written to allow Integer Linear Program (ILP) solvers.

# General keyword arguments
- `optimizer`: The JuMP.jl-compatible ILP optimizer to use.
- `time_limit`: Time limit of the solver in seconds.
- `num_roots`: The amount of root systems present in the graph.
# Solver parameters
- `ρₐ`: The probability of a root appearing without division from the main root.
- `ρₛ`: The probability of a root appearing through division from the main root.
- `ρₜ`: The probability that an edge truly contains at least one root.
- `ρₘ_max`: The maximum probability for angle differences, defined as the probability that two successive edges are the same root if they form a straight angle.
- `ρₘ_min`: The minimum probability for angle differences, defined as the probability that two successive edges are the same root if they form a a full angle.
- `ρₙₙ_max`: The maximum probability for neural network classfications, defined as the probability that a root is a primary root if the neural network predicts it to have 100% chance.
- `ρₙₙ_min`: The minimum probability for neural network classfications, defined as the probability that a root is a primary root if the neural network predicts it to have 0% chance.
- `ρᵧ_max`: The maximum probability for gravitropy, defined as the probability that a downward edge is a root.
- `ρᵧ_min`: The minimum probability for gravitropy, defined as the probability that an upward edge is a root.
- `α_down`: The angle pointing down.
- `ϵ`: The strength of the bound preventing probabilities from reaching 0 or 1 for numerical stability.
"""
function solve_rsa(
        rg::RootGraph; optimizer, time_limit = missing, max_overlapping = 3, num_roots = 1, 
        ρₐ = 0.01, ρₛ = 0.2, ρₜ = 0.97, ρₒ = 0.2, ρₙₙ_max = 0.9, ρₙₙ_min = 0.4,
        ρₘ_max = 0.7, ρₘ_min = 0, ρᵧ_max = 0.5, ρᵧ_min = 0.1, α_down = -pi / 2, ϵ = 1e-3
    )

    # prevent 0 or 1 probabilities
    @assert 0 < ϵ < 0.5 "Bounding strength must be between 0 and 0.5"
    ρs = [ρₐ, ρₛ, ρₜ, ρₒ, ρₙₙ_max, ρₙₙ_min, ρₘ_max, ρₘ_min, ρᵧ_max, ρᵧ_min]
    for i in eachindex(ρs)
        iszero(ρs[i]) && (ρs[i] += ϵ)
        isone(ρs[i]) && (ρs[i] -= ϵ)
    end
    ρₐ, ρₛ, ρₜ, ρₒ, ρₙₙ_max, ρₙₙ_min, ρₘ_max, ρₘ_min, ρᵧ_max, ρᵧ_min = ρs

    # check for NN prediction data #! remove for final version
    NN_pred = pred_primary(E₀(rg)[1]) |> !ismissing

    # name special vertices
    vₐ = V₊(rg)[1]
    vₑ = V₊(rg)[2] # extinction == disappearance
    vₛ = V₊(rg)[3]

    # define model
    model = Model(optimizer)

    # define the model variables
    connections = E₂(rg)

    n_e = length(E(rg))
    n_c = length(connections)

    @variable(model, ea[1:n_e], Bin) # does edge contain roots
    @variable(model, epa[1:n_e], Bin) # does edge contain primary roots
    @variable(model, ep[1:n_e, 1:2], Int, lower_bound = 0, upper_bound = max_overlapping) # number of primary roots in edge (one for each direction)
    @variable(model, el[1:n_e, 1:2], Int, lower_bound = 0, upper_bound = max_overlapping) # number of lateral roots in edge (one for each direction)
    @variable(model, cp[1:n_c, 1:2], Int, lower_bound = 0, upper_bound = max_overlapping) # number of edges in primary connection
    @variable(model, cl[1:n_c, 1:2], Int, lower_bound = 0, upper_bound = max_overlapping) # number of edges in lateral connection

    # connect model variables to graph's edges
    ea2f = Dict([
        [vertices(re) => ea[i] for (i, re) in enumerate(E(rg))];
        [reverse(vertices(re)) => ea[i] for (i, re) in enumerate(E(rg))]
    ])
    epa2f = Dict([
        [vertices(re) => epa[i] for (i, re) in enumerate(E(rg))];
        [reverse(vertices(re)) => epa[i] for (i, re) in enumerate(E(rg))]
    ])
    ep2f = Dict([
        [vertices(re) => ep[i, 1] for (i, re) in enumerate(E(rg))];
        [reverse(vertices(re)) => ep[i, 2] for (i, re) in enumerate(E(rg))]
    ])
    el2f = Dict([
        [vertices(re) => el[i, 1] for (i, re) in enumerate(E(rg))];
        [reverse(vertices(re)) => el[i, 2] for (i, re) in enumerate(E(rg))]
    ])
    cp2f = Dict([
        [vertex_ids(c) => cp[i, 1] for (i, c) in enumerate(connections)];
        [reverse(vertex_ids(c)) => cp[i, 2] for (i, c) in enumerate(connections)]
    ])
    cl2f = Dict([
        [vertex_ids(c) => cl[i, 1] for (i, c) in enumerate(connections)];
        [reverse(vertex_ids(c)) => cl[i, 2] for (i, c) in enumerate(connections)]
    ])
    # define objective
    @objective(
        model,
        Max,
        # appearance penalties
        sum(
            (ep2f[(id(vₐ), id(vᵢ))] + el2f[(id(vₐ), id(vᵢ))]) * logit(ρₐ)
            for vᵢ in neighbors(rg, vₐ)
        ) +
        sum(
            (ep2f[(id(vₛ), id(vᵢ))] + el2f[(id(vₛ), id(vᵢ))]) * logit(ρₛ)
            for vᵢ in neighbors(rg, vₛ)
        ) +
        # standard rootedges should be active
        sum(
            ea2f[vertices(e)] * logit(ρₜ)
            for e in E₀(rg)
        ) +
        # overlap probability
        sum(
            (
                ep2f[vertices(e)] + ep2f[reverse(vertices(e))] + 
                el2f[vertices(e)] + el2f[reverse(vertices(e))] - ea2f[vertices(e)]
            ) * logit(ρₒ)
            for e in E₀(rg)
        ) +
        # gravitropy
        sum(
            (ep2f[vertices(e)] + el2f[vertices(e)]) *
                logit(ρᵧ(rg, e, α_down, true; ρᵧ_min, ρᵧ_max))
            for e in E₀(rg)
        ) +
        sum(
            (ep2f[reverse(vertices(e))] + el2f[reverse(vertices(e))]) *
                logit(ρᵧ(rg, e, α_down, false; ρᵧ_min, ρᵧ_max))
            for e in E₀(rg)
        ) +
        # angle differences
        sum(
            (cp2f[vertex_ids(c)] + cl2f[vertex_ids(c)]) * logit(ρₘ(c, shared_vertex(c); ρₘ_min, ρₘ_max))
            for c in E₂(rg) if !any([is_augmented(e) for e in c])
        ) +
        sum(
            (cp2f[reverse(vertex_ids(c))] + cl2f[reverse(vertex_ids(c))]) * logit(ρₘ(c, shared_vertex(c); ρₘ_min, ρₘ_max))
            for c in E₂(rg) if !any([is_augmented(e) for e in c])
        )
    )

    # NN pred
    if NN_pred
        set_objective_function(
            model,
            objective_function(model) + sum(
                epa2f[vertices(e)] * logit(ρₙₙ(e; ρₙₙ_max, ρₙₙ_min))
                for e in E₀(rg)
            )
        )
    end
    
    # # define constraints

    # ## Flow formalism

    # ### For a standard vertex:
    for vᵢ in V₀(rg)
        # For all of its neighbors:
        for vⱼ in filter(!is_augmented, neighbors(rg, vᵢ))
            # each root fragment must both come from somewhere and go somewhere
            @constraint(model, ep2f[(id(vᵢ), id(vⱼ))] == sum(cp2f[(id(vₖ), id(vᵢ), id(vⱼ))] for vₖ in neighbors(rg, vᵢ) if vₖ != vⱼ))
            @constraint(model, ep2f[(id(vᵢ), id(vⱼ))] == sum(cp2f[(id(vᵢ), id(vⱼ), id(vₖ))] for vₖ in neighbors(rg, vⱼ) if vₖ != vᵢ))
            @constraint(model, el2f[(id(vᵢ), id(vⱼ))] == sum(cl2f[(id(vₖ), id(vᵢ), id(vⱼ))] for vₖ in neighbors(rg, vᵢ) if vₖ != vⱼ))
            @constraint(model, el2f[(id(vᵢ), id(vⱼ))] == sum(cl2f[(id(vᵢ), id(vⱼ), id(vₖ))] for vₖ in neighbors(rg, vⱼ) if vₖ != vᵢ))
        end
    end

    # ### For special vertices:
    # The appearance vertex has no incoming edges (edges are either inactive or follow natural polarity)
    @constraint(model, sum(ep2f[(id(vᵢ), id(vₐ))] for vᵢ in neighbors(rg, vₐ)) == 0)
    @constraint(model, sum(el2f[(id(vᵢ), id(vₐ))] for vᵢ in neighbors(rg, vₐ)) == 0)
    # The extinction vertex has no outgoing edges (edges are either inactive or opposite natural polarity)
    @constraint(model, sum(ep2f[(id(vₑ), id(vᵢ))] for vᵢ in neighbors(rg, vₑ)) == 0)
    @constraint(model, sum(el2f[(id(vₑ), id(vᵢ))] for vᵢ in neighbors(rg, vₑ)) == 0)
    # The splitting vertex has no incoming edges (edges are either inactive or follow natural polarity)
    @constraint(model, sum(ep2f[(id(vᵢ), id(vₛ))] for vᵢ in neighbors(rg, vₛ)) == 0)
    @constraint(model, sum(el2f[(id(vᵢ), id(vₛ))] for vᵢ in neighbors(rg, vₛ)) == 0)

    # ### Root numbers
    if !ismissing(num_roots)
        # The appearance vertex is connected to the primary root with one edge per root
        @constraint(model, sum(ep2f[(id(vₐ), id(vᵢ))] for vᵢ in neighbors(rg, vₐ)) == num_roots)
        # The disappearance vertex is connected to the primary root with one edge per root
        @constraint(model, sum(ep2f[(id(vᵢ), id(vₑ))] for vᵢ in neighbors(rg, vₑ)) == num_roots)
    end

    # ## Activity
    for vᵢ in V₀(rg), vⱼ in neighbors(rg, vᵢ)
        # If is classified as active if an only if it contains roots
        @constraint(model, ea2f[(id(vᵢ), id(vⱼ))] --> {ep2f[(id(vᵢ), id(vⱼ))] + el2f[(id(vᵢ), id(vⱼ))] >= 1})
        @constraint(model, !ea2f[(id(vᵢ), id(vⱼ))] --> {ep2f[(id(vᵢ), id(vⱼ))] + el2f[(id(vᵢ), id(vⱼ))] == 0})
        @constraint(model, epa2f[(id(vᵢ), id(vⱼ))] --> {ep2f[(id(vᵢ), id(vⱼ))] >= 1})
        @constraint(model, !epa2f[(id(vᵢ), id(vⱼ))] --> {ep2f[(id(vᵢ), id(vⱼ))] == 0})
        # Activity concerns both directions #! (required?)
        @constraint(model, ea2f[(id(vᵢ), id(vⱼ))] == ea2f[(id(vⱼ), id(vᵢ))])
        @constraint(model, epa2f[(id(vᵢ), id(vⱼ))] == epa2f[(id(vⱼ), id(vᵢ))])
    end

    # ## Prerequisite for division
    # Primary root segments cannot form from division
    @constraint(model, sum(ep2f[(id(vₛ), id(vᵢ))] for vᵢ in neighbors(rg, vₛ)) == 0)

    # A vertex can only split if it's connected to the primary root
    for vⱼ in inner_vertices(rg) # outer nodes can never split
        @constraint(model, el2f[(id(vₛ), id(vⱼ))] <= sum(ep2f[(id(vᵢ), id(vⱼ))] for vᵢ in neighbors(rg, vⱼ)))
    end


    # # extra solver options
    ismissing(time_limit) || set_time_limit_sec(model, time_limit)

    # # solve
    optimize!(model)
    # @assert is_solved_and_feasible(model)

    return model
end

logit(x) = log(x / (1 - x))

function solve_rsa(rgs::Vector{RootGraph{T, U}}; kwargs...) where {T, U}
    models = Vector{JuMP.Model}(undef, length(rgs))

    for (i, rg) in enumerate(rgs)
        @info "Solving graph $i/$(length(rgs))"
        models[i] = solve_rsa(rg; kwargs...)
    end

    return models
end

# # objective function probabilities
# prevent probabilities from reaching 0 or 1
bound(p, lb, ub) = lb + (ub - lb) * p

# gravitropic growth probability
ρᵧ(rg::RootGraph, e::RootEdge, α_down::Real, correct_order::Bool; ρᵧ_min, ρᵧ_max) = (
    (1 + cosine_similarity(rg, e, α_down, correct_order)) / 2 |>
    p -> bound(p, ρᵧ_min, ρᵧ_max)
)

# change in angle probability
ρₘ(c::Vector{<:RootEdge}, v::Integer; ρₘ_min, ρₘ_max) = (
    angle_dissimilarity(c..., v) |>
    p -> bound(p, ρₘ_min, ρₘ_max)
)

# NN pred primary probability
ρₙₙ(re::RootEdge; ρₙₙ_max, ρₙₙ_min) = (
    pred_primary(re) |>
    p -> bound(p, ρₙₙ_min, ρₙₙ_max)
)