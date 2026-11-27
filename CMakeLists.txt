cmake_minimum_required (VERSION 3.25)

project (calculisto_root_finding
    VERSION 0.0.0
    DESCRIPTION "Root finding and minimization of numerical functions"
    LANGUAGES CXX
)

include (GNUInstallDirs)

# The library: header-only.
add_library (calculisto_root_finding INTERFACE)
add_library (calculisto::root_finding ALIAS calculisto_root_finding)
set_target_properties (calculisto_root_finding PROPERTIES
    EXPORT_NAME root_finding
)
target_include_directories (calculisto_root_finding INTERFACE
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
    $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>
)
target_compile_features (calculisto_root_finding INTERFACE cxx_std_20)

# Temporary: the old auto_diff, and the array it uses, from the git
# submodules, until root_finding uses automatic_differentiation.
set (submodules "${CMAKE_CURRENT_SOURCE_DIR}/git_submodules/calculisto")
target_include_directories (calculisto_root_finding INTERFACE
    $<BUILD_INTERFACE:${submodules}/auto_diff/include>
    $<BUILD_INTERFACE:${submodules}/array/include>
)

# The tests, only when this is the main project.
if (PROJECT_IS_TOP_LEVEL)
    include (CTest)
    if (BUILD_TESTING)
        add_subdirectory (tests)
    endif ()
endif ()
