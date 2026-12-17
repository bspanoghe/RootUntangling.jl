module RootUntangling

export RootGraph, get_rootgraph # data to graph
export get_subgraphs # separate graphs
export solve_rsa # solving
export get_rootsystems, get_root_clusters, primary, laterals, examine, curve_length # get and examine roots
export greedy_switch, tortuosity, weighted_tortuosity # postprocess roots
export graphplot, rootplot, annotation_plot # plotting
export get_valrootsystems, read_annotation_dict, get_segmentation_errors, write_annotation # writing and reading data
export get_optimal_mappings, standard_segments, pixels, add_dummy_roots!, get_loss, plot_mistakes, match_roots # comparison with validation data

# debugging exports
export read_data, get_edge_info, get_vertex_info # data reading
export get_pregraph # data to graph
export src, dst, vertices, rootedge, segment_id, width, pred_primary, is_augmented, are_connected # edges
export id, edges, x, y, pred_split, xs, ys, rootvertex # vertices
export V₀, V₊, V, E₀, E₊, E, E₂, neighbors # graphs

using JuMP, Statistics, Makie, Makie.Colors, Hungarian

include("data_reading.jl"); # read in data to dictionaries
include("data_cleaning.jl"); # clean dictionaries to expected format for vertex and edge info
include("pregraph_types.jl"); # data types for preliminary graph (segments from scan not yet divided into multiple possible roots)
include("pregraph_construction.jl"); # construct preliminary graph from data
include("rootgraph_types.jl"); # data types for rootgraph
include("rootgraph_functions.jl"); # rootgraph functions needed for the model
include("rootgraph_construction.jl"); # construct rootgraph from preliminary graph
include("rootgraph_clustering.jl"); # cluster disconnected graphs in a rootgraph
include("solving.jl"); # solve problem based on rootgraph
include("root_types.jl"); # type to represent resulting roots
include("root_construction.jl"); # get the roots
include("root_postprocessing.jl"); # postprocessing on roots
include("validation_construction.jl"); # create validation rootsystems
include("validation_loss.jl"); # get loss between model prediction and validation data
include("validation_writing.jl"); # read and write validation data
include("plotting.jl"); # visualisation

end
