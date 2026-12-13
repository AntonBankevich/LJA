project(debruijn)
set(CMAKE_CXX_STANDARD 17)


add_library(lja_spg STATIC abstract_decision_rule.cpp loop_resolution.cpp unique_vertex_storage.cpp read_storage.cpp list_path.cpp decision_rules.cpp multiplexer.cpp parallel_multiplexer.cpp multiplexing_stage.cpp multiplex_correction_stage.cpp
        path_spy.cpp path_tracker.cpp coverage_tracker.cpp supregraph.cpp dll_coverage_watch.cpp supregraph_state.cpp)
target_link_libraries (lja_spg lja_ag lja_ec m ${OpenMP_CXX_FLAGS} lja_sequence lja_common stdc++fs )

add_executable(spg_test multiplexing_test.cpp)
target_link_libraries (spg_test lja_spg lja_dbg lja_alignment lja_ec)
