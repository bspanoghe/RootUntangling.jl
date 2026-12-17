function get_optimal_mappings(rss::Vector{<:RootSystem}, vrss::Vector{<:ValRootSystem}, metric::Function)
    mapping_mat = [
        get_optimal_mapping(rss[i], vrss[j], metric)
        for i in eachindex(rss), j in eachindex(vrss)
    ]
    loss_mat = [
        get_loss(rss[i], vrss[j], mapping_mat[i, j], metric)
        for i in eachindex(rss), j in eachindex(vrss)
    ]

    rs_mapping = get_optimal_mapping(loss_mat)
    return rs_mapping, [get(mapping_mat, (i, rs_mapping[i]), Int64[]) for i in eachindex(rss)]
end
function get_optimal_mappings(rss::Vector{<:RootSystem}, vrss::Vector{<:ValRootSystem}, rs_mapping::Vector{<:Integer}, metric::Function)
    return [get_optimal_mapping(rss[i], vrss[j], metric) for (i, j) in enumerate(rs_mapping)]
end
get_optimal_mapping(rs::RootSystem, vrs::ValRootSystem, metric::Function) = isempty(laterals(rs)) ? Int64[] : get_optimal_mapping(laterals(rs), laterals(vrs), metric)
get_optimal_mapping(rrs::Vector{<:RecRoot}, vrs::Vector{<:ValRoot}, metric::Function) = get_optimal_mapping(
    [get_loss(rr, vr, metric) for rr in rrs, vr in vrs]
)
get_optimal_mapping(loss_mat::Matrix{<:Number}) = hungarian(loss_mat)[1]

function get_loss(rss::Vector{<:RootSystem}, vrss::Vector{<:ValRootSystem}, rs_mapping::Vector{<:Integer},
        root_mappings::Vector{<:Vector{<:Integer}}, metric::Function
    )
    @assert length(rss) == length(rs_mapping)

    return sum([
        checkbounds(Bool, vrss, j) ?
            get_loss(rss[i], vrss[j], root_mappings[i], metric) : # rs mapped to vrs
            get_loss(rss[i], metric) # rs maps to nothing (in case of more rss than vrss)
        for (i, j) in enumerate(rs_mapping)
    ]) + sum([
        get_loss(vrss[i], metric) # vrs is not mapped to (in case of more vrss than rss)
        for i in filter(idx -> !(idx ∈ rs_mapping), eachindex(vrss))
    ])
end
function get_loss(rs::RootSystem, vrs::ValRootSystem, root_mapping::Vector{<:Integer}, metric::Function)
    @assert length(laterals(rs)) == length(root_mapping)
    
    # primary root
    primary_dist = get_loss(primary(rs), primary(vrs), metric)

    # laterals
    lateral_dist = sum([
        checkbounds(Bool, laterals(vrs), j) ? 
            get_loss(laterals(rs)[i], laterals(vrs)[j], metric) : # r mapped to vr
            get_loss(laterals(rs)[i], metric) # r maps to nothing
        for (i, j) in enumerate(root_mapping)
    ]) + sum([
        get_loss(laterals(vrs)[i], metric) # vr is not mapped to
        for i in filter(idx -> !(idx ∈ root_mapping), eachindex(laterals(vrs)))
    ])

    return primary_dist + lateral_dist
end
get_loss(rootsys::Union{RootSystem, ValRootSystem}, metric::Function) = (
    get_loss(primary(rootsys), metric) + sum([get_loss(lateral, metric) for lateral in laterals(rootsys)])
)
get_loss(ar1::AbstractRoot, ar2::AbstractRoot, metric::Function) = length(full_setdiff(metric(ar1), metric(ar2)))
get_loss(ar::AbstractRoot, metric::Function) = length(metric(ar))

full_setdiff(x1::AbstractArray, x2::AbstractArray) = [setdiff(x1, x2); setdiff(x2, x1)]

get_empty_root(::Vector{<:Union{SimpleRoot{T, U}, CompositeRoot{T, U}}}) where {T, U} = (
    SimpleRoot(false, RootFragment(false, RootArc{T, U}[]))
)
get_empty_root(::Vector{<:ValRoot{T, U}}) where {T, U} = (
    ValRoot(false, RootEdge{T, U}[], U[], U[])
)

add_dummy_roots!(rs::RootSystem, vrs::ValRootSystem) = add_dummy_roots!(laterals(rs), laterals(vrs))
function add_dummy_roots!(ars1::Vector{<:AbstractRoot}, ars2::Vector{<:AbstractRoot})
    n_diff = length(ars1) - length(ars2)
    n_diff < 0 && add_dummy_roots!(ars1, abs(n_diff))
    n_diff > 0 && add_dummy_roots!(ars2, n_diff)

    return nothing
end
add_dummy_roots!(roots::Vector{<:AbstractRoot}, n_diff::Integer) = append!(roots, fill(get_empty_root(roots), n_diff))

# mutate root systems to follow optimal matching
function match_roots(rss::Vector{<:RootSystem}, vrss::Vector{<:ValRootSystem}, rs_mapping, root_mappings)
    rss, vrss = (deepcopy(rss), deepcopy(vrss))
    # switch laterals of validation systems to be optimally mapped
    for (i, j) in enumerate(rs_mapping)
        if checkbounds(Bool, vrss, j)
            rs, vrs, root_mapping = rss[i], vrss[j], root_mappings[i]
            # add dummy roots in case root numbers differ between rs and vrs
            add_dummy_roots!(rs, vrs)
            # map roots from "no mapping" to the idx of a dummy root
            dummy_idxs = filter(x -> !(x ∈ root_mapping), eachindex(laterals(vrs)))
            dummified_root_mapping = [
                !checkbounds(Bool, root_mapping, k) || root_mapping[k] == 0 ?
                    popfirst!(dummy_idxs) : root_mapping[k]
                for k in eachindex(laterals(vrs))
            ]
            # swap laterals
            laterals(vrs) .= laterals(vrs)[dummified_root_mapping];
        end
    end

    return rss, vrss
end

standard_segments(ar::AbstractRoot) = filter(!is_augmented, og_segment_id.(edges(ar)))
pixels(ar::AbstractRoot) = [(x, y) for (x, y) in zip(xs(ar), ys(ar))]