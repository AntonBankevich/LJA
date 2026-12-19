# 'Google_test' is the subproject name
project(Tests)

# 'Google_Tests_run' is the target name
# 'test1.cpp tests2.cpp' are source files with tests
add_subdirectory(googletest)
set(gtest_SOURCE_DIR googletest-master/googletest)
include_directories(${gtest_SOURCE_DIR}/include ${gtest_SOURCE_DIR})


add_executable(tests test_repeat_resolution/test_mdbg.cpp test_repeat_resolution/test_paths.cpp test_repeat_resolution/test_mdbgseq.cpp
        test_assembly_graph/test_aligned_read_storage.cpp
        test_assembly_graph/test_suffix_tracker.cpp
        test_assembly_graph/test_graph_modification.cpp
        test_assembly_graph/test_listener_invariants.cpp
        test_assembly_graph/test_spg_listeners.cpp
        test_assembly_graph/test_graph_invariants.cpp
        test_assembly_graph/test_sample_segments.cpp
        test_assembly_graph/test_dbg_coverage.cpp
        test_assembly_graph/test_label_storage.cpp
        test_assembly_graph/test_dll_path_storage.cpp
        test_assembly_graph/test_read_correction.cpp
        test_assembly_graph/test_nucl_deck.cpp
        test_assembly_graph/random_graph_utils.cpp
        test_assembly_graph/test_dbg_aligner.cpp
        test_assembly_graph/test_common_utils.cpp
        test_assembly_graph/test_loop_resolution.cpp
        test_assembly_graph/test_self_rc_core.cpp
        test_assembly_graph/test_path_buckets.cpp
        test_assembly_graph/test_parallel_multiplexer.cpp
        test_assembly_graph/test_vertex_bucket.cpp
        test_assembly_graph/test_sequence_concat.cpp
        test_assembly_graph/test_read_loader.cpp
        test_assembly_graph/test_multiplicity_network.cpp
        test_assembly_graph/test_hanging_cut.cpp
        test_assembly_graph/test_bulge_alternatives.cpp
        test_assembly_graph/test_path_polishing.cpp
        test_assembly_graph/test_multiplicity_tracker.cpp)
target_include_directories(tests PRIVATE test_assembly_graph)
target_link_libraries(tests gtest gtest_main lja_spg lja_dbg lja_alignment lja_ec lja_homopolish)