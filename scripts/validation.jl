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
difficulty = "easy"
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

    for (i, rs) in enumerate(rss)
        vrs = vrss[rs_mapping[i]]

        primary_length_gt = curve_length(primary(vrs)) + sum(segmentation_errors[e.og_segment_id] for e in primary(vrs).edges)
        lateral_lengths_gt = [
            curve_length(r) + sum(segmentation_errors[e.og_segment_id] for e in r.edges)
            for r in laterals(vrs)
        ] |> x -> sort(x, rev = true)

        open(output_path, "a") do file
            write(
                file,
                """
                \n$(difficulty),$(roi_nr),$(i),GT,$(🔴(primary_length_gt)),\
                $(🔴(length(laterals(vrs)))),\"$(🔴.(lateral_lengths_gt))\"\
                """
            )
        end

        open(output_path, "a") do file
            write(
                file,
                """
                \n$(difficulty),$(roi_nr),$(i),predicted,$(🔴(curve_length(primary(rs)))),\
                $(🔴(length(laterals(rs)))),\"$(sort(🔴.(curve_length.(laterals(rs))), rev = true))\"\
                """
            )
        end
    end
end

data = read_data("test.txt")

function plot_comparison(data::Vector{<:Dict}, varname::Symbol;
        title::String = "", var_transform::Function = identity, size::Tuple = (600, 600),
        markersize::Real = 10, titlesize::Real = 20, palette = [:red, :teal]
    )
    
    bounds = getindex.(data, varname) |> 
        var_transform |>
        x -> round.(
            [minimum(x), maximum(x)], [RoundDown, RoundUp],
            digits = -ceil(Int64, log10(maximum(x))) + 1
        ) .|> Integer

    f = Figure(; size);
    ax = Axis(f[1, 1]; aspect = DataAspect(), xlabel = "Ground truth", ylabel = "Predicted",
        limits = (bounds..., bounds...))
    lines!(ax, bounds, x -> x, color = :grey, linestyle = :dash)
    for (i, class) in enumerate(sort(unique(getindex.(data, :class))))
        scatter!(ax, 
            var_transform(getindex.(filter(x -> x[:class] == class && x[:type] == "GT", data), varname)),
            var_transform(getindex.(filter(x -> x[:class] == class && x[:type] == "predicted", data), varname));
            color = palette[i], label = class, markersize
        )
    end

    f[1, 2] = Legend(f, f.content[end])
    Label(f[0, :], title, fontsize = titlesize, valign = :bottom, padding = (0, 0, -80, 0))

    return f
end

plot_comparison(data, :PR_length, title = "Primary root lengths")
plot_comparison(data, :LR_count, title = "Lateral root count")