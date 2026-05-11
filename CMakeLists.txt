cmake_minimum_required(VERSION 3.16)
project(hirgc
        VERSION 0.1.0
        DESCRIPTION "HiRGC referential genome compression (C++17 reimplementation)"
        LANGUAGES CXX)

# ---------------------------------------------------------------------------
# Global C++ settings
# ---------------------------------------------------------------------------
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

add_compile_options(-Wall -Wextra -Wpedantic)
if(CMAKE_BUILD_TYPE STREQUAL "Release")
  add_compile_options(-O3)
  if(NOT CMAKE_OSX_ARCHITECTURES)
    add_compile_options(-march=native)
  endif()
endif()

# ---------------------------------------------------------------------------
# 7-zip dependency check (PPMd second stage)
# ---------------------------------------------------------------------------
find_program(SEVENZ_EXECUTABLE NAMES 7z 7zz 7za)
if(NOT SEVENZ_EXECUTABLE)
  message(WARNING
    "7z executable not found on PATH. Install p7zip-full (Linux) or p7zip (macOS) "
    "before running hirgc. Build continues without 7z; runtime will fail loudly.")
else()
  message(STATUS "Found 7z executable: ${SEVENZ_EXECUTABLE}")
endif()

# ---------------------------------------------------------------------------
# Library target — core HiRGC algorithm
# ---------------------------------------------------------------------------
add_library(hirgc_core
  src/fasta.cpp
  src/cli.cpp
  src/container.cpp
  src/kmer_index.cpp
  src/encoder.cpp
  src/decoder.cpp
  src/second_stage.cpp
)
target_include_directories(hirgc_core PUBLIC include)

# ---------------------------------------------------------------------------
# CLI executable
# ---------------------------------------------------------------------------
add_executable(hirgc src/main.cpp)
target_link_libraries(hirgc PRIVATE hirgc_core)

# ---------------------------------------------------------------------------
# Tests (separate target — never linked into main binary)
# ---------------------------------------------------------------------------
option(HIRGC_BUILD_TESTS "Build unit/integration tests" ON)
if(HIRGC_BUILD_TESTS)
  enable_testing()
  add_subdirectory(tests)
endif()
