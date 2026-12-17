using Pkg; Pkg.activate()
using Infiltrator, Revise
using Pkg; Pkg.activate("./scripts")
using RootUntangling
using JuMP, HiGHS, Gurobi
using CairoMakie
using Statistics
import .Makie: HSV
ENV["JULIA_DEBUG"] = RootUntangling

# choose boy
playground_dir = "playground"
difficulty = "intermediate"
validation_dir = "validation/$(difficulty)"
calibration_dir = "calibration"

directory = calibration_dir
roi_nr = 2

# read data

begin
    cluster_threshold = 3
    loop_threshold = 5
    reverse_y = true
    angle_correction = -

    filename_segments = "./data/$(directory)/ROI_$(roi_nr)/segment_info_with_coords.csv"
    filename_vertices = "./data/$(directory)/ROI_$(roi_nr)/bp1_segments_grouped.csv"
    pg = get_pregraph(filename_segments, filename_vertices; cluster_threshold, loop_threshold, reverse_y, angle_correction)
    rg_full = get_rootgraph(pg)

    graphplot(rg_full, augmented_alpha = 0.01)
end

begin
    min_vertices = 5
    y_min = -1000
    y_max = 4800

    rgs = get_subgraphs(rg_full) |>
        rgs -> filter(rg -> length(rg) > min_vertices, rgs) |>
        rgs -> filter(rg -> minimum(y.(V₀(rg))) >= y_min && maximum(y.(V₀(rg))) <= y_max, rgs) |>
        rgs -> sort(rgs, by = rg -> mean(x.(V₀(rg))));

    f_multi = Figure()
    ax_multi = Axis(f_multi[1, 1]; aspect = DataAspect())
    
    ls = [
        lines!(ax_multi, rg, E₀(rg), color = Makie.HSV(i / length(rgs) * 360, 1, 1))
        for (i, rg) in enumerate(rgs)
    ]
    Legend(f_multi[1, 2], ls, string.(1:length(ls)))

    f_multi
end

num_roots = ones(Int64, length(rgs))
num_roots[[2, end]] .= 2
# num_roots = fill(missing, length(rgs)) #!
root_clusters = get_root_clusters(rgs, pg, num_roots; 
    optimizer = optimizer_with_attributes(HiGHS.Optimizer, "output_flag" => false)
)
rss = reduce(vcat, root_clusters)

filename_GT = "data/$(directory)/ROI_$(roi_nr)/GT_new.txt"
vrss = get_valrootsystems(filename_GT, pg, rg_full);
rootplot(vrss)

metric = pixels
rs_mapping, root_mappings = get_optimal_mappings(rss, vrss, metric)
segmentation_errors = get_segmentation_errors(filename_GT)
f = rootplot(rg_full, rss, vrss, rs_mapping, root_mappings)
# save(homedir() * "/Downloads/validation_$(difficulty)_$(roi_nr).svg", f)

begin
    output_path = "test.txt"
    digits = 1

    🔴(x) = x isa Integer ? x : round(x; digits)

    isfile(output_path) || open(output_path, "w") do file
        write(file, "class,roi,nr,type,PR_length,LR_count,LR_lengths")
    end

    rss_matched, vrss_matched = match_roots(rss, vrss, rs_mapping, root_mappings)

    for (i, rs) in enumerate(rss_matched)
        vrs = vrss_matched[rs_mapping[i]]

        primary_length_gt = curve_length(primary(vrs)) + sum(segmentation_errors[e.og_segment_id] for e in primary(vrs).edges)
        lateral_lengths_gt = [
            curve_length(r) + (isempty(r.edges) ? 0 : sum(segmentation_errors[e.og_segment_id] for e in r.edges))
            for r in laterals(vrs)
        ]

        open(output_path, "a") do file
            write(
                file,
                """
                \n$(difficulty),$(roi_nr),$(i),GT,$(🔴(primary_length_gt)),\
                $(🔴(length(filter(r -> !isempty(edges(r)), laterals(vrs))))),\"$(string(🔴.(lateral_lengths_gt))[2:end-1])\"\
                """
            )
        end

        open(output_path, "a") do file
            write(
                file,
                """
                \n$(difficulty),$(roi_nr),$(i),predicted,$(🔴(curve_length(primary(rs)))),\
                $(🔴(length(filter(r -> !isempty(edges(r)), laterals(rs))))),\"$(string(🔴.(curve_length.(laterals(rs))))[2:end-1])\"\
                """
            )
        end
    end
end

data = read_data("test.txt")

function plot_comparison(data::Vector{<:Dict}, varname::Symbol;
        title::String = "", var_transform::Function = identity, size::Tuple = (600, 600),
        markersize::Real = 10, titlesize::Real = 20, palette = [:red, :teal], f_x = 0.8
    )

    maybe_reduce(x) = x isa Vector{<:Vector} ? reduce(vcat, x) : x
    
    bounds = getindex.(data, varname) |> 
        var_transform |>
        maybe_reduce |>
        x -> round.(
            [minimum(x), maximum(x)], [RoundDown, RoundUp],
            digits = -ceil(Int64, log10(maximum(x))) + 1
        ) .|> Integer

    f = Figure(; size);
    ax = Axis(f[1, 1]; aspect = DataAspect(), xlabel = "Ground truth", ylabel = "Predicted",
        limits = (bounds..., bounds...))
    lines!(ax, bounds, x -> x, color = :grey, linestyle = :dash)
    for (i, class) in enumerate(sort(unique(getindex.(data, :class))))
        y_gt = maybe_reduce(var_transform(getindex.(filter(x -> x[:class] == class && x[:type] == "GT", data), varname)))
        y_pred = maybe_reduce(var_transform(getindex.(filter(x -> x[:class] == class && x[:type] == "predicted", data), varname)))
        X = [ones(length(y_gt));; y_gt]
        Y = y_pred
        β = inv(transpose(X) * X) * transpose(X) * Y
        R² = 1 - sum((y_pred - X * β).^2) / sum((y_pred .- mean(y_pred)).^2)

        scatter!(ax, y_gt, y_pred; color = palette[i], label = class, markersize)
        ablines!(ax, β[1], β[2]; color = palette[i], alpha = 0.5, linewidth = 2)
        annotation!(
            ax, bounds[1] + f_x * (bounds[2] - bounds[1]),
            β[1] + (bounds[1] + f_x * (bounds[2] - bounds[1])) * β[2];
            text = "R² = $(round(R², digits = 3))", color = palette[i], shrink = (0, 0)
        )
    end

    f[1, 2] = Legend(f, f.content[end])
    Label(f[0, :], title, fontsize = titlesize, valign = :bottom, padding = (0, 0, -80, 0))

    return f
end

plot_comparison(data, :PR_length, title = "Primary root lengths")
plot_comparison(data, :LR_count, title = "Lateral root count")
plot_comparison(data, :LR_lengths, title = "Lateral root lengths")