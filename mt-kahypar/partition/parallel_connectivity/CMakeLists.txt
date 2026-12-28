set(ParallelConnectivitySources
        spanning_tree_connectivity_parallel.cpp
        connected_components/compute_components_parallel.cpp)

target_sources(MtKaHyPar-Sources INTERFACE ${ParallelConnectivitySources})
target_sources(MtKaHyPar-ToolsSources INTERFACE ${ParallelConnectivitySources})
