cmake_minimum_required(VERSION 3.18)
project(iceindex VERSION 0.1.0 LANGUAGES CXX)

option(ICE_PYTHON "Build the Python extension" OFF)
option(ICE_TOOLS "Build the exact winding table generator" ON)
option(ICE_OPENMP "Use OpenMP when available" ON)

add_library(ice_headers INTERFACE)
target_compile_features(ice_headers INTERFACE cxx_std_17)
target_include_directories(ice_headers INTERFACE "${CMAKE_CURRENT_SOURCE_DIR}")
if(ICE_OPENMP)
    find_package(OpenMP QUIET)
    if(OpenMP_CXX_FOUND)
        target_link_libraries(ice_headers INTERFACE OpenMP::OpenMP_CXX)
    endif()
endif()
if(ICE_TOOLS OR MSVC)
    find_package(Boost REQUIRED)
    target_include_directories(ice_headers INTERFACE ${Boost_INCLUDE_DIRS})
endif()

if(ICE_PYTHON)
    find_package(Python COMPONENTS Interpreter Development.Module NumPy REQUIRED)
    find_package(pybind11 CONFIG REQUIRED)
    pybind11_add_module(_native NO_EXTRAS binding.cpp split_binding.cpp)
    target_include_directories(_native PRIVATE ${Python_NumPy_INCLUDE_DIRS})
    target_link_libraries(_native PRIVATE ice_headers)
    install(TARGETS _native LIBRARY DESTINATION iceindex RUNTIME DESTINATION iceindex)
    install(FILES
        src/iceindex/__init__.py src/iceindex/compat.py src/iceindex/batch.py
        src/iceindex/cli.py src/iceindex/molecules.py
        DESTINATION iceindex)
    install(FILES
        src/iceindex/data/ih1.json src/iceindex/data/ih2.json
        src/iceindex/data/map1.json src/iceindex/data/map2.json
        src/iceindex/data/population1.csv src/iceindex/data/population2.csv
        DESTINATION iceindex/data)
    install(FILES
        src/iceindex/notices/core.txt src/iceindex/notices/genice2.txt
        src/iceindex/notices/genice3.txt src/iceindex/notices/numpy.txt
        src/iceindex/notices/networkx.txt
        DESTINATION iceindex/notices)
    if(SKBUILD)
        # Include the license that accompanies the headers used in this wheel.
        execute_process(
            COMMAND "${Python_EXECUTABLE}" -c
              "from importlib.metadata import distribution; d = distribution('pybind11'); print(next(f.locate() for f in d.files if d.version == '${pybind11_VERSION}' and f.name == 'LICENSE' and '.dist-info/' in str(f)))"
            OUTPUT_VARIABLE pybind11_license OUTPUT_STRIP_TRAILING_WHITESPACE
            RESULT_VARIABLE license_status)
        if(NOT license_status EQUAL 0 OR NOT EXISTS "${pybind11_license}")
            message(FATAL_ERROR "Cannot include the installed pybind11 license")
        endif()
        install(FILES "${pybind11_license}" DESTINATION iceindex RENAME LICENSE.pybind11)
    endif()
endif()

if(ICE_TOOLS)
    add_executable(ice-sectors sectors.cpp)
    target_link_libraries(ice-sectors PRIVATE ice_headers)
    enable_testing()
    add_test(NAME small_cell COMMAND ice-sectors 1)
    set_tests_properties(small_cell PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=1"
                        PASS_REGULAR_EXPRESSION "0,0,0,380")
endif()
