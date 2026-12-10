cmake_minimum_required (VERSION 3.25)

project (calculisto_root_finding
    VERSION 0.2.0
    DESCRIPTION "Root finding of numerical functions"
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

# Installation, for use with find_package (calculisto_root_finding): by default
# only when this is the main project, not when it is used by another one
# (add_subdirectory, FetchContent).
option (CALCULISTO_ROOT_FINDING_INSTALL
    "Generate the installation rules"
    ${PROJECT_IS_TOP_LEVEL}
)

# automatic_differentiation: the installed one if its version is compatible,
# otherwise downloaded, and then installed with root_finding, which needs it.
set (CALCULISTO_AUTOMATIC_DIFFERENTIATION_INSTALL
    ${CALCULISTO_ROOT_FINDING_INSTALL}
)
include (FetchContent)
FetchContent_Declare (calculisto_automatic_differentiation
    GIT_REPOSITORY https://github.com/calculisto/automatic_differentiation.git
    GIT_TAG        0.1.0
    GIT_SHALLOW    TRUE
    FIND_PACKAGE_ARGS 0.1
)
FetchContent_MakeAvailable (calculisto_automatic_differentiation)
target_link_libraries (calculisto_root_finding INTERFACE
    calculisto::automatic_differentiation
)

if (CALCULISTO_ROOT_FINDING_INSTALL)
    include (CMakePackageConfigHelpers)
    # Header-only, so independent of the architecture: under share/.
    set (config_directory
        "${CMAKE_INSTALL_DATADIR}/cmake/calculisto_root_finding"
    )
    install (TARGETS calculisto_root_finding
        EXPORT calculisto_root_finding_targets
    )
    install (DIRECTORY include/ DESTINATION "${CMAKE_INSTALL_INCLUDEDIR}")
    install (EXPORT calculisto_root_finding_targets
        NAMESPACE calculisto::
        FILE calculisto_root_findingTargets.cmake
        DESTINATION "${config_directory}"
    )
    configure_package_config_file (
        cmake/calculisto_root_findingConfig.cmake.in
        "${PROJECT_BINARY_DIR}/calculisto_root_findingConfig.cmake"
        INSTALL_DESTINATION "${config_directory}"
    )
    # Version 0.x: a new minor version may break the API.
    write_basic_package_version_file (
        "${PROJECT_BINARY_DIR}/calculisto_root_findingConfigVersion.cmake"
        COMPATIBILITY SameMinorVersion
        ARCH_INDEPENDENT
    )
    install (FILES
        "${PROJECT_BINARY_DIR}/calculisto_root_findingConfig.cmake"
        "${PROJECT_BINARY_DIR}/calculisto_root_findingConfigVersion.cmake"
        DESTINATION "${config_directory}"
    )
endif ()

# The tests, only when this is the main project.
if (PROJECT_IS_TOP_LEVEL)
    include (CTest)
    if (BUILD_TESTING)
        add_subdirectory (tests)
    endif ()
endif ()
