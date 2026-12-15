vertex_data_dict = Dict(
    :v1 => Dict(:x => -2, :y => 1, :segment_ids => [1], :pred_split => 0.0),
    :v2 => Dict(:x => -1, :y => 0, :segment_ids => [1, 2, 3], :pred_split => 0.0),
    :v3 => Dict(:x => -2, :y => -1, :segment_ids => [2, 4, 5], :pred_split => 0.0),
    :v4 => Dict(:x => 1, :y => 0, :segment_ids => [3, 6, 7], :pred_split => 0.0),
    :v5 => Dict(:x => -3, :y => -2, :segment_ids => [4, 8, 9], :pred_split => 0.0),
    :v6 => Dict(:x => -2, :y => -2, :segment_ids => [5, 10, 11], :pred_split => 0.0),
    :v7 => Dict(:x => 2, :y => 1, :segment_ids => [7], :pred_split => 0.0),
    :v8 => Dict(:x => 2, :y => -1, :segment_ids => [6, 12, 13], :pred_split => 0.0),
    :v9 => Dict(:x => -4, :y => -3, :segment_ids => [8], :pred_split => 0.0),
    :v10 => Dict(:x => -3, :y => -3, :segment_ids => [9], :pred_split => 0.0),
    :v11 => Dict(:x => -2, :y => -3, :segment_ids => [10], :pred_split => 0.0),
    :v12 => Dict(:x => -1, :y => -3, :segment_ids => [11], :pred_split => 0.0),
    :v13 => Dict(:x => 2, :y => -2, :segment_ids => [12], :pred_split => 0.0),
    :v14 => Dict(:x => 3, :y => -2, :segment_ids => [13], :pred_split => 0.0),
);

edge_data_dict = Dict(
    [
        i => Dict(:width => 1.0, :pred_primary => 0.5, 
            :xs => collect(range([v[:x] for (k, v) in vertex_data_dict if i in v[:segment_ids]]..., length = 10)), 
            :ys => collect(range([v[:y] for (k, v) in vertex_data_dict if i in v[:segment_ids]]..., length = 10)),
            :angle_dict => Dict(
                k => vertex_data_dict[
                    findfirst(x -> i in x[:segment_ids] && x != v, vertex_data_dict)
                    ] |>
                    v2 -> RootUntangling.angle(v[:x], v[:y], v2[:x], v2[:y])
                for (k, v) in vertex_data_dict
                if i in v[:segment_ids]
            )) 
        for i in 1:13
    ]
);

pg = get_pregraph(edge_data_dict, vertex_data_dict, cluster_threshold = 0.5);
rg = get_rootgraph(pg);
model = solve_rsa(rg; optimizer = JuMP.optimizer_with_attributes(HiGHS.Optimizer, "output_flag" => false), num_roots = 3, max_overlapping = 4, ρₒ = 0.3);

# edges correct?
appearance_idxs = src.(E(rg)) .== -1;
@test round(sum(value.(model[:ep][:, 1])[appearance_idxs])) == 3
@test round(sum(value.(model[:ep][:, 2])[appearance_idxs])) == 0

disappearance_idxs = src.(E(rg)) .== -2;
@test round(sum(value.(model[:ep][:, 1])[disappearance_idxs])) == 0
@test round(sum(value.(model[:ep][:, 2])[disappearance_idxs])) == 3

division_idxs = src.(E(rg)) .== -3;
@test round(sum(value.(model[:ep][:, 1])[division_idxs])) == 0
@test round(sum(value.(model[:ep][:, 2])[division_idxs])) == 0

# connections correct?
appearance_idxs = in.([-1], vertices.(first.(E₂(rg))));
@test round(sum(value.(model[:cp][:, 1])[appearance_idxs])) == 3
@test round(sum(value.(model[:cp][:, 2])[appearance_idxs])) == 0

disappearance_idxs = in.([-2], vertices.(first.(E₂(rg))));
@test round(sum(value.(model[:cp][:, 1])[disappearance_idxs])) == 0
@test round(sum(value.(model[:cp][:, 2])[disappearance_idxs])) == 3

division_idxs = in.([-3], vertices.(first.(E₂(rg))));
@test round(sum(value.(model[:cp][:, 1])[division_idxs])) == 0
@test round(sum(value.(model[:cp][:, 2])[division_idxs])) == 0

# roots
rootsystems = get_rootsystems(rg, pg, model);
@test length(rootsystems) == 3

rootsystems_new = greedy_switch(rootsystems);
@test length(rootsystems) == length(rootsystems_new)
@test length(reduce(vcat, laterals.(rootsystems))) == length(reduce(vcat, laterals.(rootsystems_new)))
@test sum(curve_length.(reduce(vcat, laterals.(rootsystems)))) ==
    sum(curve_length.(reduce(vcat, laterals.(rootsystems_new))))
