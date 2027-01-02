list(APPEND src_headers ${CMAKE_CURRENT_SOURCE_DIR}/program_configuration.hpp)
list(APPEND src_headers ${CMAKE_CURRENT_SOURCE_DIR}/program_utilities.hpp)
list(APPEND src_headers ${CMAKE_CURRENT_SOURCE_DIR}/assembler.hpp)
list(APPEND src_headers ${CMAKE_CURRENT_SOURCE_DIR}/test_definition.hpp)

list(APPEND src_sources ${CMAKE_CURRENT_SOURCE_DIR}/assembler.cpp)
list(APPEND src_sources ${CMAKE_CURRENT_SOURCE_DIR}/program_utilities.cpp)
list(APPEND src_sources ${CMAKE_CURRENT_SOURCE_DIR}/program_utilities_split_mesh_among_processes.cpp)

list(APPEND src_includes ${CMAKE_CURRENT_SOURCE_DIR})

set(src_sources ${src_sources} PARENT_SCOPE)
set(src_headers ${src_headers} PARENT_SCOPE)
set(src_includes ${src_includes} PARENT_SCOPE)
