function greedy_switch(rs::RootSystem; max_tries = 100, f_obj::Function = weighted_tortuosity)

    composite_laterals = filter(r -> r isa CompositeRoot, laterals(rs))
    if isempty(composite_laterals)
        @info "Root system has no overlaps"
        return rs
    end
    composite_laterals_switched = greedy_switch(composite_laterals; max_tries, f_obj)
    simple_laterals = filter(r -> r isa SimpleRoot, laterals(rs))

    return RootSystem(
        primary(rs),
        sort([simple_laterals; composite_laterals_switched], by = r -> curve_length(r), rev = true)
    )
end

function greedy_switch(rss::Vector{RootSystem{T, U}}; max_tries = 100, f_obj::Function = weighted_tortuosity) where {T, U}
    
    composite_primaries = filter(r -> r isa CompositeRoot, primary.(rss))
    composite_laterals = reduce(vcat, [filter(r -> r isa CompositeRoot, laterals(rs)) for rs in rss])
    
    if isempty(composite_primaries) && isempty(composite_laterals)
        @debug "Root system has no overlaps"
        return rss
    end

    @debug "Primaries"
    composite_primaries_switched = isempty(composite_primaries) ?
        SimpleRoot{T, U}[] : isempty(find_overlaps(composite_primaries)) ?
        composite_primaries : greedy_switch(composite_primaries; max_tries, f_obj)

    @debug "Laterals"
    composite_laterals_switched = isempty(composite_laterals) ?
        SimpleRoot{T, U}[] : isempty(find_overlaps(composite_laterals)) ?
        composite_laterals : greedy_switch(composite_laterals; max_tries, f_obj)

    simple_primaries = filter(r -> r isa SimpleRoot, primary.(rss))
    simple_laterals = reduce(vcat, [filter(r -> r isa SimpleRoot, laterals(rs)) for rs in rss])

    return separate_root_systems([simple_primaries; composite_primaries_switched], [simple_laterals; composite_laterals_switched])
end

function greedy_switch(roots::Vector{<:AbstractRoot}; max_tries::Integer, f_obj::Function)
    roots_copy = deepcopy(roots)
    current_f = f_obj(roots)
    improving = true

    counter = 0
    while improving
        counter += 1
        @debug(counter)
        counter > max_tries && (@info "Max tries reached"; break)

        overlaps = find_overlaps(roots_copy)

        fs = [evaluate_objective(roots_copy, f_obj, overlap) for overlap in overlaps]
        best_idx = argmin(fs)
        if fs[best_idx] < current_f
            switch!(roots_copy; overlaps[best_idx]...)
            current_f = fs[best_idx]
        else
            improving = false
        end
    end

    return roots_copy
end

# find what roots overlap and at which fragments
function find_overlaps(roots::Vector{<:AbstractRoot})
    overlaps = [
        (r1 = r1, r2 = r2, f1 = f1, f2 = f2)
        for r1 in eachindex(roots) for r2 in eachindex(roots)[(r1+1):end]
        for f1 in eachindex(fragments(roots[r1])) for f2 in eachindex(fragments(roots[r2]))
        if are_overlapping(fragments(roots[r1])[f1], fragments(roots[r2])[f2])
    ]
    
    return overlaps
end

# do two root fragments overlap
are_overlapping(rf1::RootFragment, rf2::RootFragment) = (edges(rf1)[1] == edges(rf2)[1]) ||
    (edges(rf1)[end] == edges(rf2)[end])

function evaluate_objective(roots::Vector{<:AbstractRoot}, f_obj::Function, overlap::NamedTuple)
    roots_copy = deepcopy(roots)
    switch!(roots_copy; overlap...)

    return f_obj(roots_copy)
end

# perform a crossing over between two roots at specified root fragments
function switch!(ars::Vector{<:AbstractRoot}; r1::T, r2::T, f1::T, f2::T) where {T <: Integer}
    tail1 = splice!(ars[r1].fragments, f1:length(ars[r1].fragments), fragments(ars[r2])[f2:end])
    splice!(ars[r2].fragments, f2:length(ars[r2].fragments), tail1)

    return nothing
end

# all-in-one method
function get_root_clusters(rgs::Vector{RootGraph{T, U}}, pg::PreGraph{T, U}, num_roots::Vector;
        optimizer, time_limit = missing, kwargs...
    ) where {T, U}

    @assert length(rgs) == length(num_roots)
    root_clusters = Vector{Vector{RootSystem{T, U}}}(undef, length(rgs))

    for (i, rg) in enumerate(rgs)
        model = solve_rsa(
            rg; optimizer, time_limit, num_roots = num_roots[i], kwargs...
        )

        roots = get_rootsystems(rg, pg, model)
        rss = greedy_switch(roots)
        while !ismissing(num_roots[i]) && length(rss) > num_roots[i]
            @warn "Model produced additional primary roots. Removing."
            extra_idx = findfirst(rs -> isempty(duplicate_elements(segment_id, edges(rs.primary))), rss)
            isnothing(extra_idx) && (extra_idx = findmin(length, rss)[2])
            deleteat!(rss, extra_idx)
        end
        root_clusters[i] = rss
    end

    return root_clusters
end