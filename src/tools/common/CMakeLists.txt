project(common)
set(CMAKE_CXX_STANDARD 17)

include_directories(.)
add_library(lja_common STATIC cl_parser.cpp oneline_utils.hpp pipeline_tools.cpp object_id.hpp rolling_hash.cpp fire_listeners.cpp graph_coloring.cpp
        strongly_connected.cpp)
target_link_libraries(lja_common m ${OpenMP_CXX_FLAGS} stdc++fs)
