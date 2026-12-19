project(dot_viewer)

find_package(ZLIB REQUIRED)
# The operation log index, shared with scripts/operation_history.
add_library(operation_index STATIC operation_index.cpp)
target_include_directories(operation_index PUBLIC ${CMAKE_CURRENT_SOURCE_DIR})
target_link_libraries(operation_index stdc++fs ${ZLIB_LIBRARIES})

add_executable(dot_viewer main.cpp dot_graph.cpp fold.cpp http_server.cpp reference_track.cpp timeline.cpp timeline_session.cpp
        viewer_page.cpp)
target_link_libraries(dot_viewer operation_index Threads::Threads stdc++fs)
