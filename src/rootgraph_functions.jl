# get rootvertex from its id ("the vertex")
getrootvertex(rg::RootGraph{T, U}, v::T) where {T, U} = v > 0 ? V₀(rg)[v] : V₊(rg)[-v]

# get coords from edges
xs(rg::RootGraph{T, U}, ae::AbstractEdge) where {T, U} = x.(V(rg, ae))
ys(rg::RootGraph{T, U}, ae::AbstractEdge) where {T, U} = y.(V(rg, ae))

# get neighbors
neighbor(rv::RootVertex{T, U}, ae::AbstractEdge) where {T, U} = (
    vertices(ae)[findfirst(v -> v != id(rv), vertices(ae))]
)
neighbor(rg::RootGraph{T, U}, rv::RootVertex{T, U}, ae::AbstractEdge) where {T, U} = (
    getrootvertex(rg, neighbor(rv, ae))
)
neighbors(rg::RootGraph{T, U}, rv::RootVertex{T, U}) where {T, U} = [neighbor(rg, rv, re) for re in edges(rv)]

inner_vertices(rg::RootGraph) = [v for v in V₀(rg) if length([n for n in neighbors(rg, v) if !is_augmented(n)]) > 1]
outer_vertices(rg::RootGraph) = [v for v in V₀(rg) if length([n for n in neighbors(rg, v) if !is_augmented(n)]) == 1]

# connection vertices
shared_vertex(c::Vector{<:AbstractEdge}) = vertices(c[1])[findfirst(v -> in(v, vertices(c[2])), vertices(c[1]))]
vertex_ids(c::Vector{<:AbstractEdge}) = (
    (
        vertices(c[1])[findfirst(vertices(c[1]) .!= shared_vertex(c))],
        shared_vertex(c),
        vertices(c[2])[findfirst(vertices(c[2]) .!= shared_vertex(c))]
    )
)

# direction
direction(rv::RootVertex{T, U}, re::RootEdge{T}) where {T, U} = src(re) == id(rv) ? 1 : -1
direction(rv1::RootVertex{T, U}, rv2::RootVertex{T, U}) where {T, U} = id(rv1) < id(rv2) ? 1 : -1
direction(c::Vector{RootEdge{T, U}}, e::RootEdge{T, U}) where {T, U} = e == c[2] ? 1 : -1

# angles
angle(rv1::RootVertex{T, U}, rv2::RootVertex{T, U}) where {T, U} = angle(x(rv1), y(rv1), x(rv2), y(rv2))
angle(rv1::RootVertex{T, U}, rv2::RootVertex{T, U}, correct_order::Bool) where {T, U} = (
    correct_order ? angle(rv1, rv2) : angle(rv2, rv1)
)
angle(rg::RootGraph{T, U}, re::RootEdge{T, U}, correct_order::Bool = true) where {T, U} = (
    angle(V(rg, re)..., correct_order)
)
cosine_similarity(rg::RootGraph{T, U}, re::RootEdge{T, U}, α::Real, correct_order::Bool) where {T, U} = (
    cos(angle(rg, re, correct_order) - α)
)
cosine_similarity(rg::RootGraph{T, U}, re1::RootEdge{T, U}, re2::RootEdge{T, U}, v::T) where {T, U} = (
    cos(-((angle(rg, re, (v == src(re))) for re in [re1, re2])...))
)

local_angle(re::RootEdge{T, U}, correct_order::Bool) where {T, U} = (
    correct_order ? src_angle(re) : dst_angle(re)
)
local_cosine_similarity(re1::RootEdge{T, U}, re2::RootEdge{T, U}, v::T) where {T, U} = (
    cos(-((local_angle(re, (v == src(re))) for re in [re1, re2])...)) # ensure angle of edge is calculated according to same common vertex as starting point
)
angle_dissimilarity(re1::RootEdge{T, U}, re2::RootEdge{T, U}, v::T) where {T, U} = (
    (1 - local_cosine_similarity(re1, re2, v)) / 2
)