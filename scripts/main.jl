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

directory = playground_dir
roi_nr = 14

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
    min_vertices = 30
    y_min = -1000
    y_max = 5000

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

subidx = 3
rg = rgs[subidx]
graphplot(rg, augmented_alpha = 0.01)

# NN predictions
ismissing(pred_primary(E₀(rg)[1])) || lines(
    rgs[subidx], E₀(rgs[subidx]),
    color = [fill(HSV(0, 1, pred_primary(re)), 3) for re in E₀(rgs[subidx])] |> x -> reduce(vcat, x)
)
# savefig(homedir() * "\\Downloads\\wa.svg")

model, time = @timed solve_rsa(
    rg; optimizer = HiGHS.Optimizer, time_limit = 2*60,
    num_roots = 2, max_overlapping = 5,
    # ρₐ = 0.01, ρₛ = 0.5, ρₜ = 0.9, ρₒ = 0.2, ρₙₙ_max = 0.5, ρₙₙ_min = 0.5,
    # ρₘ_max = 0.5, ρₘ_min = 0.1, ρᵧ_max = 0.5, ρᵧ_min = 0.1
)

f_g = graphplot(rg, model, augmented_alpha = 0.3, size = (600, 800), vertex_kwargs = Dict(:markersize => 2))

rss_raw = get_rootsystems(rg, pg, model);
rss = greedy_switch(rss_raw, f_obj = weighted_tortuosity);

r1 = rootplot(rss_raw, size = (600, 600), title = "Weighted tortuosity: $(weighted_tortuosity(rss_raw))")
r2 = rootplot(rss, size = (600, 600), title = "Weighted tortuosity: $(weighted_tortuosity(rss))")