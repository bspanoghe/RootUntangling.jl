# # Types

struct RootFragment{T, U}
    is_primary::Bool
    edges::Vector{RootArc{T, U}}
end

is_primary(rf::RootFragment) = rf.is_primary
edges(rf::RootFragment) = rf.edges
is_fullgrown(rf::RootFragment) = all(is_augmented.(edges(rf)[[1, end]]))
vertices(rf::RootFragment) = vertices.(edges(rf)) |> vs -> [first.(vs); last(vs[end])]
xs(rf::RootFragment{T, U}) where {T, U} = reduce(vcat, xs.(edges(rf)), init = U[])
ys(rf::RootFragment{T, U}) where {T, U} = reduce(vcat, ys.(edges(rf)), init = U[])

"""
    AbstractRoot

Represents a single root in a root system.
"""
abstract type AbstractRoot end
is_primary(::AbstractRoot) = r.is_primary
fragments(::AbstractRoot) = error("What do you mean you didn't implement the method yet?!")
edges(::AbstractRoot) = error("What do you mean you didn't implement the method yet?!")
is_fullgrown(::AbstractRoot) =  error("What do you mean you didn't implement the method yet?!")
vertices(::AbstractRoot) =  error("What do you mean you didn't implement the method yet?!")
xs(::AbstractRoot) =  error("What do you mean you didn't implement the method yet?!")
ys(::AbstractRoot) =  error("What do you mean you didn't implement the method yet?!")

Base.length(ar::AbstractRoot) = length(edges(ar))

distance(x1::T, y1::T, x2::T, y2::T) where {T<:Number} = sqrt((y2-y1)^2 + (x2-x1)^2)
distance(ar::AbstractRoot) = distance(xs(ar)[1], ys(ar)[1], xs(ar)[end], ys(ar)[end])
distance(ar::AbstractRoot, x, y) = minimum(distance.([x], xs(ar), [y], ys(ar)))
curve_length(xs::Vector{T}, ys::Vector{T}) where {T<:Number} = sqrt.(diff(xs) .^ 2 + diff(ys) .^ 2) |> sum
curve_length(ar::AbstractRoot) = curve_length(xs(ar), ys(ar))
tortuosity(ar::AbstractRoot) = curve_length(ar) / distance(ar)
tortuosity(ars::Vector{<:AbstractRoot}) = sum(tortuosity.(ars))
weighted_tortuosity(ar::AbstractRoot) = curve_length(ar) * tortuosity(ar)
weighted_tortuosity(ars::Vector{<:AbstractRoot}) = sum(weighted_tortuosity.(ars))

# Reconstructed root
abstract type RecRoot <: AbstractRoot end

# root consisting of a single fragment
struct SimpleRoot{T, U} <: RecRoot
    is_primary::Bool
    fragment::RootFragment{T, U}
end
fragment(sr::SimpleRoot) = sr.fragment
fragments(sr::SimpleRoot) = [fragment(sr)]
edges(sr::SimpleRoot) = edges(fragment(sr))
is_fullgrown(::SimpleRoot) = true
vertices(sr::SimpleRoot) = vertices(fragment(sr))
xs(sr::SimpleRoot) = xs(fragment(sr))
ys(sr::SimpleRoot) = ys(fragment(sr))

struct CompositeRoot{T, U} <: RecRoot
    is_primary::Bool
    fragments::Vector{RootFragment{T, U}}
end
fragments(cr::CompositeRoot) = cr.fragments
edges(cr::CompositeRoot) = reduce(vcat, edges.(fragments(cr)))
is_fullgrown(cr::CompositeRoot) = all(is_augmented.( edges(cr)[[1, end]] ))
vertices(cr::CompositeRoot) = unique(reduce(vcat, vertices.(fragments(cr))))
xs(cr::CompositeRoot) = reduce(vcat, xs.([
    edges(fragments(cr)[1]);
    [edges(fragments(cr)[i])[2:end] for i in 2:length(fragments(cr))]... # first edge of subsequent fragment equals last edge of the previous
]))
ys(cr::CompositeRoot) = reduce(vcat, ys.([
    edges(fragments(cr)[1]);
    [edges(fragments(cr)[i])[2:end] for i in 2:length(fragments(cr))]... # first edge of subsequent fragment equals last edge of the previous
]))

# Validation root (read from data)
struct ValRoot{T, U} <: AbstractRoot
    is_primary::Bool
    edges::Vector{RootEdge{T, U}}
    xs::Vector{U}
    ys::Vector{U}
end
edges(vr::ValRoot) = vr.edges
is_fullgrown(::ValRoot) = true
vertices(vr::ValRoot) = vertices.(edges(vr)) |> vs -> [first.(vs); last(vs[end])]
xs(vr::ValRoot) = vr.xs
ys(vr::ValRoot) = vr.ys
fragments(::ValRoot) = error("Validation roots don't consist of fragments")



abstract type AbstractRootSystem end
primary(ars::AbstractRootSystem) = ars.primary
laterals(ars::AbstractRootSystem) = ars.laterals
roots(ars::AbstractRootSystem) = [primary(ars); laterals(ars)]
Base.length(ars::AbstractRootSystem) = length(roots(ars))
xs(ars::AbstractRootSystem) = reduce(vcat, xs.(roots(ars)))
ys(ars::AbstractRootSystem) = reduce(vcat, ys.(roots(ars)))

"""
    RootSystem

Represents a complete root system of a single plant. 
See also [`get_rootsystems`](@ref), [`examine`](@ref) and [`curve_length`](@ref).
"""
struct RootSystem{T, U} <: AbstractRootSystem
    primary::Union{SimpleRoot{T, U}, CompositeRoot{T, U}}
    laterals::Vector{Union{SimpleRoot{T, U}, CompositeRoot{T, U}}}
end

tortuosity(rs::RootSystem) = tortuosity(primary(rs)) + tortuosity(laterals(rs))
tortuosity(rss::Vector{<:RootSystem}) = sum(tortuosity.(rss))
weighted_tortuosity(rs::RootSystem) = weighted_tortuosity(primary(rs)) + weighted_tortuosity(laterals(rs))
weighted_tortuosity(rss::Vector{<:RootSystem}) = sum(weighted_tortuosity.(rss))

struct ValRootSystem{T, U} <: AbstractRootSystem
    primary::ValRoot{T, U}
    laterals::Vector{ValRoot{T, U}}
end

"""
    examine(rs)

Get functional information from root systems.
"""
function examine end

function examine(ars::AbstractRootSystem; digits = 2)
    f = x -> round(x; digits)

    println("Primary root length: $(curve_length(primary(ars)) |> f)")
    println("Number of lateral roots: $(length(laterals(ars)))")
    println("Average lateral root length: $(sum(curve_length.(laterals(ars))) / length(laterals(ars)) |> f)")
    println("Individual lateral root lengths:")
    for (i, ar) in enumerate(laterals(ars))
        println("Root $i: $(curve_length(ar) |> f)")
    end
    return
end

function examine(arss::Vector{<:AbstractRootSystem}; digits = 2)
    for (i, ars) in enumerate(arss)
        println("Root system $i")
        examine(ars; digits)
        println("")
    end
    return
end