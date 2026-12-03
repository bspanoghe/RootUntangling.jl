"""
    get_rootsystems(rg::RootGraph, model::JuMP.Model)

Extract the rootsystems from a graph `rg` and its solution contained in `model`.
"""
function get_rootsystems(rg::RootGraph{T, U}, pg::PreGraph, model::JuMP.Model) where {T, U}
    
    # get primary roots
    c_counts = Dict(E₂(rg) .=> round.(Int64, value.(model[:cp₊])) + round.(Int64, value.(model[:cp₋])))
    c₊_counts = Dict(E₂(rg) .=> round.(Int64, value.(model[:cp₊])))

    primary_fragments = fragment(rg, pg, true, c_counts, c₊_counts)
    stitch_fragments!(primary_fragments)
    primary_roots = get_roots(primary_fragments)

    # get lateral roots
    c_counts = Dict(E₂(rg) .=> round.(Int64, value.(model[:cl₊])) + round.(Int64, value.(model[:cl₋])))
    c₊_counts = Dict(E₂(rg) .=> round.(Int64, value.(model[:cl₊])))

    lateral_fragments = fragment(rg, pg, false, c_counts, c₊_counts)
    stitch_fragments!(lateral_fragments)
    lateral_roots = get_roots(lateral_fragments)

    return separate_root_systems(primary_roots, lateral_roots)
end

function fragment(rg::RootGraph{T, U}, pg::PreGraph, is_primary::Bool, c_counts::Dict, c₊_counts::Dict) where {T, U}

    fragments = RootFragment{T, U}[]

    for c in filter(c -> c_counts[c] > 0, E₂(rg))
        v_shared = shared_vertex(c)
        segments = pg.segments[[findfirst(s -> id(s) == segment_id(e), pg.segments) for e in c]]

        for i in 1:c₊_counts[c] # connection goes from edge 1 to 2
            add_fragment!(rg, fragments, segments, is_primary, c, v_shared, switch_edges = false)
        end

        for i in 1:(c_counts[c]-c₊_counts[c]) # connection goes from edge 2 to 1
            add_fragment!(rg, fragments, segments, is_primary, c, v_shared, switch_edges = true)
        end
    end

    return fragments
end

shared_vertex(c::Vector{<:AbstractEdge}) = vertices(c[1])[findfirst(v -> in(v, vertices(c[2])), vertices(c[1]))]
function add_fragment!(rg::RootGraph, fragments::Vector{<:RootFragment}, segments::Vector{<:Segment},
        is_primary::Bool, c::Vector{<:RootEdge}, v_shared; switch_edges::Bool
    )
    if !switch_edges
        push!(fragments, RootFragment(
            is_primary, 
            [
                RootArc(rg, c[1], segments[1], keep_order = (dst(c[1]) == v_shared)),
                RootArc(rg, c[2], segments[2], keep_order = (src(c[2]) == v_shared))
            ])
        )
    else
        push!(fragments, RootFragment(is_primary,
            [
                RootArc(rg, c[2], segments[2], keep_order = (dst(c[2]) == v_shared)),
                RootArc(rg, c[1], segments[1], keep_order = (src(c[1]) == v_shared))
            ])
        )
    end

    return nothing
end

function RootArc(rg::RootGraph, re::RootEdge, s::Segment; keep_order::Bool)
    source, dest = keep_order ? (src(re), dst(re)) : (dst(re), src(re))
    is_augmented(re) && return RootArc(source, dest, segment_id(re), og_segment_id(re), xs(s), ys(s))
    
    dist_source = distance(x(V(rg, source)), y(V(rg, source)), xs(s)[1], ys(s)[1])
    dist_dest = distance(x(V(rg, dest)), y(V(rg, dest)), xs(s)[1], ys(s)[1])
    xs_cor, ys_cor = (dist_source < dist_dest) ? (xs(s), ys(s)) : (reverse(xs(s)), reverse(ys(s)))
    return RootArc(source, dest, segment_id(re), og_segment_id(re), xs_cor, ys_cor)
end

function stitch_fragments!(fragments::Vector{<:RootFragment})
    growing = true
    # keep going until all root fragments cant grow anymore
    while growing
        growing = false
        for (i, fragment) in enumerate(fragments)
            
            f_end_idxs = findall(f -> connects_to_end(fragment, f), fragments)
            if are_options_unambiguous(fragments[f_end_idxs]) && fragment != fragments[f_end_idxs[1]] 
                stitch_to_end!(fragment, fragments[f_end_idxs[1]])
                deleteat!(fragments, f_end_idxs[1])
                
                growing = true
            end

            f_start_idxs = findall(f -> connects_to_start(fragment, f), fragments)
            if are_options_unambiguous(fragments[f_start_idxs]) && fragment != fragments[f_start_idxs[1]]
                stitch_to_start!(fragment, fragments[f_start_idxs[1]]) # connect one of them
                deleteat!(fragments, f_start_idxs[1])

                growing = true
            end

        end
    end

    return nothing
end

are_options_unambiguous(xs) = (
    (length(xs) == 1) || # there is only one option
        (length(xs) > 1 && allequal(xs)) # all options are equal
)

connects_to_end(rf1::RootFragment, rf2::RootFragment) = edges(rf1)[end] == edges(rf2)[1]
connects_to_start(rf1::RootFragment, rf2::RootFragment) = edges(rf1)[1] == edges(rf2)[end]

stitch_to_end!(rf1::RootFragment, rf2::RootFragment) = append!(rf1.edges, rf2.edges[2:end])
stitch_to_start!(rf1::RootFragment, rf2::RootFragment) = prepend!(rf1.edges, rf2.edges[1:end-1])

function get_roots(rfs::Vector{RootFragment{T, U}}) where {T, U}
    roots = Union{SimpleRoot{T, U}, CompositeRoot{T, U}}[]
    # roots consisting of a single root fragment
    complete_fragments = filter(is_fullgrown, rfs)
    append!(roots, RecRoot[SimpleRoot(is_primary(rf), rf) for rf in complete_fragments])

    # roots consisting of multiple root fragments
    incomplete_fragments = filter(!is_fullgrown, rfs)

    # keep going until all incomplete root fragments are used
    while !isempty(incomplete_fragments)

        # instantiate new root
        fragment = incomplete_fragments[1]
        deleteat!(incomplete_fragments, 1)
        root = CompositeRoot(is_primary(fragment), [fragment])

        growing = true # needed in case of loops :[
        # grow until complete
        while !is_fullgrown(root) && growing
            fragment = fragments(root)[end]
            rf_end_idxs = findall(rf -> connects_to_end(fragment, rf), incomplete_fragments)
            if !isempty(rf_end_idxs)
                push!(fragments(root), incomplete_fragments[rf_end_idxs[1]])
                deleteat!(incomplete_fragments, rf_end_idxs[1])
            end

            fragment = fragments(root)[1]
            rf_start_idxs = findall(rf -> connects_to_start(fragment, rf), incomplete_fragments)
            if !isempty(rf_start_idxs)
                pushfirst!(fragments(root), incomplete_fragments[rf_start_idxs[1]])
                deleteat!(incomplete_fragments, rf_start_idxs[1])
            end

            growing = !(isempty(rf_end_idxs) && isempty(rf_start_idxs))
        end
        push!(roots, root)
    end

    return roots
end

# divide roots into separate root systems
function separate_root_systems(primary_roots::Vector{<:RecRoot}, lateral_roots::Vector{<:RecRoot})
    lateral_match_dict = Dict{RecRoot, Int64}()

    for lateral_root in lateral_roots
        start_edge = edges(lateral_root)[1]
        if vertices(start_edge)[1] == -3 # lateral splits from a primary root
            lateral_match_dict[lateral_root] = findfirst(
                r -> vertices(start_edge)[2] in vertices(r), # first vertex is -3
                primary_roots
            )
        else # lateral appears straight up out of nowhere
            lateral_match_dict[lateral_root] = findmin(
                pr -> distance(pr, xs(lateral_root)[1], ys(lateral_root)[1]), 
                primary_roots
            )[2] # findmin returns (element, idx)
        end
    end

    rootsystems = [
        RootSystem(primary_root, filter(r -> lateral_match_dict[r] == i, lateral_roots)) 
        for (i, primary_root) in enumerate(primary_roots)
    ]

    for rs in rootsystems
        sort!(laterals(rs), by = r -> curve_length(r), rev = true)
    end
    
    return rootsystems
end