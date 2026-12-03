using Pkg; Pkg.activate()
using Infiltrator, Revise
using Pkg; Pkg.activate("./scripts")
using RootUntangling
using JuMP, HiGHS, Gurobi
using Hungarian, Statistics, Optim, CairoMakie

# choose boy
directory = "calibration" #!
roi_nr = 1

# read data

begin
    cluster_threshold = 3
    loop_threshold = 5
    reverse_y = true
    angle_correction = -

    filename_segments = "./data/$(directory)/ROI_$(roi_nr)/segment_info_with_coords.csv"
    filename_vertices = "./data/$(directory)/ROI_$(roi_nr)/bp1_segments_grouped.csv"
    filename_GT = "data/$(directory)/ROI_$(roi_nr)/GT_new.txt"

    const pg = get_pregraph(filename_segments, filename_vertices; cluster_threshold, loop_threshold, reverse_y, angle_correction)
    const rg = get_rootgraph(pg)
    const vrss = get_valrootsystems(filename_GT, pg, rg);

    graphplot(rg, augmented_alpha = 0.01)
end

begin
    min_vertices = 10
    y_min = -1000
    y_max = 4800

    const rgs = get_subgraphs(rg) |>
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

cluster_root_counts = ones(Int64, length(rgs))
cluster_root_counts[[6]] .= 2
root_clusters = get_root_clusters(
    rgs, pg, cluster_root_counts; optimizer = optimizer_with_attributes(HiGHS.Optimizer, "output_flag" => false), time_limit = 60
);
rss = reduce(vcat, root_clusters)

rs_mapping = collect(1:length(rss))
metric = pixels
@time root_mappings = get_optimal_mappings(rss, vrss, rs_mapping, metric);
get_loss(rss, vrss, rs_mapping, root_mappings, metric)
f = rootplot(rg, rss, vrss, rs_mapping, root_mappings)

const env = Gurobi.Env()
function total_loss(x; cluster_root_counts, metric = pixels, optimizer = optimizer_with_attributes(() -> Gurobi.Optimizer(env), "output_flag" => false), time_limit = missing)
    root_clusters = get_root_clusters(
        rgs, pg, cluster_root_counts; optimizer, time_limit, 
        ρₐ = x[1], ρₛ = x[2], ρₕ = x[3], ρₒ = x[4], ρₙₙ_max = x[5], 
        ρₘ_max = x[6], ρₘ_min = x[7], ρᵧ_max = x[8], ρᵧ_min = x[9]
    )
    rss = reduce(vcat, root_clusters)
    rs_mapping = collect(1:length(vrss))
    root_mappings = get_optimal_mappings(rss, vrss, rs_mapping, metric);
    return get_loss(rss, vrss, rs_mapping, root_mappings, metric)
end

lower = fill(1e-9, 9)
upper = fill(1 - 1e-9, 9)
x₀ = [0.01, 0.1, 0.99, 0.2, 0.9, 0.6, 0.1, 0.5, 0.1]
res = optimize(x -> total_loss(x; cluster_root_counts), lower, upper, x₀, SAMIN(nt = 3, ns = 3), Optim.Options(iterations = 50, store_trace = true, show_trace = true))
x = Optim.minimizer(res)
Optim.minimum(res)

root_clusters = get_root_clusters(
    rgs, pg, cluster_root_counts; optimizer = optimizer_with_attributes(HiGHS.Optimizer, "output_flag" => false), time_limit = 60,
    ρₐ = x[1], ρₛ = x[2], ρₕ = x[3], ρₒ = x[4], ρₙₙ_max = x[5], ρₘ_max = x[6], ρₘ_min = x[7], ρᵧ_max = x[8], ρᵧ_min = x[9]
);
rss = reduce(vcat, root_clusters)
rs_mapping = collect(1:length(rss))
metric = pixels
@time root_mappings = get_optimal_mappings(rss, vrss, rs_mapping, metric);
f = rootplot(rg, rss, vrss, rs_mapping, root_mappings)