cmake_minimum_required(VERSION 3.10)
project(bvh VERSION 1.0.0 LANGUAGES CXX)

# Set C++ standard
set(CMAKE_CXX_STANDARD 11)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

# Create library interface
add_library(bvh INTERFACE)

# Add include directories (use relative path to avoid source directory issues)
target_include_directories(bvh INTERFACE
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}>
    $<INSTALL_INTERFACE:include>
)

# Add compiler options
target_compile_options(bvh INTERFACE
    -Wall
    -Wextra
    -Wpedantic
)

# Add pthread linking for multi-threading support
find_package(Threads REQUIRED)
target_link_libraries(bvh INTERFACE Threads::Threads)

# Create example executable if requested
option(BUILD_EXAMPLES "Build example programs" OFF)

if(BUILD_EXAMPLES)
    # Example 1: Mesh BVH
    add_executable(mesh_example examples/mesh_example.cpp)
    target_link_libraries(mesh_example bvh)
    
    # Example 2: Points BVH
    add_executable(points_example examples/points_example.cpp)
    target_link_libraries(points_example bvh)
endif()

# Install instructions
install(DIRECTORY acc math
    DESTINATION include
    FILES_MATCHING PATTERN "*.h"
)

# Package configuration
include(CMakePackageConfigHelpers)
write_basic_package_version_file(
    ${CMAKE_CURRENT_BINARY_DIR}/bvh-config-version.cmake
    VERSION ${PROJECT_VERSION}
    COMPATIBILITY AnyNewerVersion
)

configure_package_config_file(${CMAKE_CURRENT_SOURCE_DIR}/cmake/bvh-config.cmake.in
    ${CMAKE_CURRENT_BINARY_DIR}/bvh-config.cmake
    INSTALL_DESTINATION lib/cmake/bvh
)

install(FILES
    ${CMAKE_CURRENT_BINARY_DIR}/bvh-config.cmake
    ${CMAKE_CURRENT_BINARY_DIR}/bvh-config-version.cmake
    DESTINATION lib/cmake/bvh
)

# Export targets
install(TARGETS bvh
    EXPORT bvh-targets
    INCLUDES DESTINATION include
)

install(EXPORT bvh-targets
    FILE bvh-targets.cmake
    NAMESPACE bvh::
    DESTINATION lib/cmake/bvh
)
