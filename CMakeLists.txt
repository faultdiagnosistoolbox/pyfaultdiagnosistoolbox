cmake_minimum_required(VERSION 3.22.0)
project(dmpermlib VERSION 0.1.0 LANGUAGES C CXX)

set(CMAKE_CXX_EXTENSIONS OFF)

# Ensure Release build type is set
if (NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "Choose the type of build." FORCE)
  set_property(CACHE CMAKE_BUILD_TYPE PROPERTY STRINGS "Debug" "Release" "MinSizeRel" "RelWithDebInfo")
endif()

# Add dependecies
add_subdirectory(src/extern/CSparse EXCLUDE_FROM_ALL)

# nanobind
# Development.SABIModule is needed for the stable ABI build (python3.lib on Windows). It is optional
# so that the configuration also works for interpreters without it (e.g. free-threaded Python).
find_package(Python 3.12 REQUIRED
  COMPONENTS Interpreter Development.Module
  OPTIONAL_COMPONENTS Development.SABIModule)
execute_process(
  COMMAND "${Python_EXECUTABLE}" -m nanobind --cmake_dir
  OUTPUT_STRIP_TRAILING_WHITESPACE OUTPUT_VARIABLE NB_DIR)
list(APPEND CMAKE_PREFIX_PATH "${NB_DIR}")
find_package(nanobind CONFIG REQUIRED)

# Add the extension module to the build
nanobind_add_module(dmpermlib STABLE_ABI
  src/src_extension/dmpermlib.cc
  src/src_extension/SparseMatrix.cc
  src/src_extension/StructuralAnalysisModel.cc
  src/src_extension/MSOAlg.cc)

target_link_libraries(dmpermlib PRIVATE csparse)
target_compile_features(dmpermlib PRIVATE cxx_std_20)
if (NOT WIN32)
  target_compile_options(dmpermlib PRIVATE -Wall -Wextra -Wno-nested-anon-types -Wno-zero-length-array)
endif()

# install the generated extension module in the toolbox directory (wheels and editable installs)
install(TARGETS dmpermlib LIBRARY DESTINATION faultdiagnosistoolbox)
