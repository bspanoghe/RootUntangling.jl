"""
    solve_rsa(
        rg::RootGraph; optimizer, time_limit = missing, hotstart_time = 0,
        num_roots::Integer = 1, ρₐ = 0.01, ρₕ = 0.95, ρₘ_max = 0.75, ρₙₙ_max = 0.9, ρᵧ_max = 0.5, α_down = -pi/2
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
- `ρₕ`: The probability that an edge truly contains at least one root.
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
        ρₐ = 0.01, ρₛ = 0.2, ρₕ = 0.97, ρₒ = 0.2, ρₙₙ_max = 0.9, ρₙₙ_min = 0.4,
        ρₘ_max = 0.7, ρₘ_min = 0, ρᵧ_max = 0.5, ρᵧ_min = 0.1, α_down = -pi / 2, ϵ = 1e-3
    )

    # prevent 0 or 1 probabilities
    @assert 0 < ϵ < 0.5 "Bounding strength must be between 0 and 0.5"
    ρs = [ρₐ, ρₛ, ρₕ, ρₒ, ρₙₙ_max, ρₙₙ_min, ρₘ_max, ρₘ_min, ρᵧ_max, ρᵧ_min]
    for i in eachindex(ρs)
        iszero(ρs[i]) && (ρs[i] += ϵ)
        isone(ρs[i]) && (ρs[i] -= ϵ)
    end
    ρₐ, ρₛ, ρₕ, ρₒ, ρₙₙ_max, ρₙₙ_min, ρₘ_max, ρₘ_min, ρᵧ_max, ρᵧ_min = ρs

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

    @variable(model, ep₊[1:n_e], Int, lower_bound = 0, upper_bound = max_overlapping) # number of roots in edge following positive direction
    @variable(model, ep₋[1:n_e], Int, lower_bound = 0, upper_bound = max_overlapping) # number of primary roots in edge
    @variable(model, el₊[1:n_e], Int, lower_bound = 0, upper_bound = max_overlapping) # number of roots in edge following positive direction
    @variable(model, el₋[1:n_e], Int, lower_bound = 0, upper_bound = max_overlapping) # number of lateral roots in edge

    @variable(model, cp₊[1:n_c], Int, lower_bound = 0, upper_bound = max_overlapping) # number of edges in primary connection
    @variable(model, cp₋[1:n_c], Int, lower_bound = 0, upper_bound = max_overlapping) # number of edges in primary connection
    @variable(model, cl₊[1:n_c], Int, lower_bound = 0, upper_bound = max_overlapping) # number of edges in lateral connection
    @variable(model, cl₋[1:n_c], Int, lower_bound = 0, upper_bound = max_overlapping) # number of edges in lateral connection

    # connect model variables to graph's edges
    ea2f = Dict([E(rg)[i] => ea[i] for i in eachindex(E(rg))])
    epa2f = Dict([E(rg)[i] => epa[i] for i in eachindex(E(rg))])
    ep₊2f = Dict([E(rg)[i] => ep₊[i] for i in eachindex(E(rg))])
    ep₋2f = Dict([E(rg)[i] => ep₋[i] for i in eachindex(E(rg))])
    el₊2f = Dict([E(rg)[i] => el₊[i] for i in eachindex(E(rg))])
    el₋2f = Dict([E(rg)[i] => el₋[i] for i in eachindex(E(rg))])

    cp₊2f = Dict([connections[i] => cp₊[i] for i in eachindex(connections)])
    cp₋2f = Dict([connections[i] => cp₋[i] for i in eachindex(connections)])
    cl₊2f = Dict([connections[i] => cl₊[i] for i in eachindex(connections)])
    cl₋2f = Dict([connections[i] => cl₋[i] for i in eachindex(connections)])

    # define objective
    @objective(
        model,
        Max,
        # appearance penalties
        sum(
            (ep₊2f[e] + ep₋2f[e] + el₊2f[e] + el₋2f[e]) * log(ρₐ / (1 - ρₐ))
            for e in E(vₐ)
        ) +
        sum(
            (ep₊2f[e] + ep₋2f[e] + el₊2f[e] + el₋2f[e]) * log(ρₛ / (1 - ρₛ))
            for e in E(vₛ)
        ) +
        # standard rootedges should be active
        sum(
            ea2f[e] * log(ρₕ / (1 - ρₕ))
            for e in E₀(rg)
        ) + 
        # overlap probability
        sum(
            ((ep₊2f[e] + ep₋2f[e] + el₊2f[e] + el₋2f[e]) - ea2f[e]) * log(ρₒ / (1 - ρₒ))
            for e in E₀(rg)
        ) +
        # gravitropy (needs to be split up into two sums to remain a linear objective)
        sum(
            (ep₊2f[e] + el₊2f[e]) * log(ρᵧ(rg, e, α_down, true; ρᵧ_min, ρᵧ_max) / (1 - ρᵧ(rg, e, α_down, true; ρᵧ_min, ρᵧ_max)))
            for e in E₀(rg)
        ) +
        sum(
            (ep₋2f[e] + el₋2f[e]) * log(ρᵧ(rg, e, α_down, false; ρᵧ_min, ρᵧ_max) / (1 - ρᵧ(rg, e, α_down, false; ρᵧ_min, ρᵧ_max)))
            for e in E₀(rg)
        ) +
        # angle differences
        sum(
            (cp₊2f[c] + cp₋2f[c] + cl₊2f[c] + cl₋2f[c]) * log(ρₘ(v, c; ρₘ_min, ρₘ_max) / (1 - ρₘ(v, c; ρₘ_min, ρₘ_max)))
            for v in V₀(rg) for c in E₂(v) if !any([is_augmented(e) for e in c])
        )
    )

    # NN pred
    if NN_pred
        set_objective_function(
            model,
            objective_function(model) + sum(
                epa2f[e] * log(ρₙₙ(e; ρₙₙ_max, ρₙₙ_min) / (1 - ρₙₙ(e; ρₙₙ_max, ρₙₙ_min)))
                for e in E₀(rg)
            )
        )
    end
    
    # # define constraints

    # ## Flow formalism

    # ### For a standard vertex:
    for v in V₀(rg)
        # For all of its edges:
        for e in E(v)
            # it contains as many roots as the sum of its connections
            @constraint(model, ep₊2f[e] + ep₋2f[e] == sum(cp₊2f[c] + cp₋2f[c] for c in E₂(v, e)))
            @constraint(model, el₊2f[e] + el₋2f[e] == sum(cl₊2f[c] + cl₋2f[c] for c in E₂(v, e)))

            # it has as many roots in a given direction as the sum of its connected roots in that direction
            @constraint(
                model, 
                (ep₊2f[e] - ep₋2f[e]) * direction(v, e) == 
                    sum((cp₊2f[c] - cp₋2f[c]) * direction(c, e) for c in E₂(v, e))
            )
            @constraint(
                model,
                (el₊2f[e] - el₋2f[e]) * direction(v, e) == 
                    sum((cl₊2f[c] - cl₋2f[c]) * direction(c, e) for c in E₂(v, e))
            )
        end
    end

    # ### For any edge:
    for e in E(rg)
        # If classified as active, it contains roots
        @constraint(model, ea2f[e] --> {ep₊2f[e] + ep₋2f[e] + el₊2f[e] + el₋2f[e] >= 1})
        @constraint(model, epa2f[e] --> {ep₊2f[e] + ep₋2f[e] >= 1})
        # If not classified as active, it contains no roots
        @constraint(model, !ea2f[e] --> {ep₊2f[e] + ep₋2f[e] + el₊2f[e] + el₋2f[e] == 0})
        @constraint(model, !epa2f[e] --> {ep₊2f[e] + ep₋2f[e] == 0})
    end

    # ### For special vertices:

    # The appearance vertex has no incoming edges (edges are either inactive or follow natural polarity)
    @constraint(model, sum(ep₋2f[e] for e in E(vₐ)) == 0)
    @constraint(model, sum(el₋2f[e] for e in E(vₐ)) == 0)
    # The extinction vertex has no outgoing edges (edges are either inactive or opposite natural polarity)
    @constraint(model, sum(ep₊2f[e] for e in E(vₑ)) == 0)
    @constraint(model, sum(el₊2f[e] for e in E(vₑ)) == 0)
    # The splitting vertex has no incoming edges (edges are either inactive or follow natural polarity)
    @constraint(model, sum(ep₋2f[e] for e in E(vₛ)) == 0)
    @constraint(model, sum(el₋2f[e] for e in E(vₛ)) == 0)

    # ## Prerequisite for division

    # A vertex can only split if it's part of the primary root
    for v in inner_vertices(rg) # outer nodes can never split
        e_vₛ = edges(v)[findfirst(e -> id(vₛ) ∈ vertices(e), edges(v))] # edge between v and vₛ
        @constraint(model, el₊2f[e_vₛ] <= sum(ep₊2f[e] + ep₋2f[e] for e in E(v)))
    end

    # Primary root segments cannot form from division
    @constraint(model, sum(ep₊2f[e] for e in E(vₛ)) == 0)

    # ## Root numbers

    if !ismissing(num_roots)
        # The appearance vertex is connected to the primary root with one edge per root
        @constraint(model, sum(ep₊2f[e] for e in E(vₐ)) == num_roots)
        # The disappearance vertex is connected to the primary root with one edge per root
        @constraint(model, sum(ep₋2f[e] for e in E(vₑ)) == num_roots)
    end

    # # extra solver options
    ismissing(time_limit) || set_time_limit_sec(model, time_limit)

    # # solve
    optimize!(model)
    # @assert is_solved_and_feasible(model)

    return model
end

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

# change in angle probability
ρₘ(v::RootVertex, c::Vector{<:RootEdge}; ρₘ_min, ρₘ_max) = (
    angle_dissimilarity(c..., id(v)) |>
    p -> bound(p, ρₘ_min, ρₘ_max)
)

# gravitropic growth probability
ρᵧ(rg::RootGraph, e::RootEdge, α_down::Real, correct_order::Bool; ρᵧ_min, ρᵧ_max) = (
    (1 + cosine_similarity(rg, e, α_down, correct_order)) / 2 |>
    p -> bound(p, ρᵧ_min, ρᵧ_max)
)

# NN pred primary probability
ρₙₙ(re::RootEdge; ρₙₙ_max, ρₙₙ_min) = (
    pred_primary(re) |>
    p -> bound(p, ρₙₙ_min, ρₙₙ_max)
)