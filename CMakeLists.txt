cmake_minimum_required(VERSION 3.18)
project(Reactive_PT_DFN LANGUAGES CXX)
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
option(BUILD_TESTING "Build independent chemistry validation checks" ON)
if(POLICY CMP0167)
    cmake_policy(SET CMP0167 NEW)
endif()
find_package(Boost REQUIRED)
find_package(CGAL REQUIRED)
set(SUITESPARSE_ROOT "" CACHE PATH "Optional SuiteSparse prefix")
find_path(UMFPACK_INCLUDE_DIR umfpack.h
    HINTS "${SUITESPARSE_ROOT}/include" PATH_SUFFIXES suitesparse REQUIRED)
foreach(component umfpack cholmod amd colamd)
    find_library(${component}_LIBRARY NAMES ${component}
        HINTS "${SUITESPARSE_ROOT}/lib" REQUIRED)
endforeach()
file(GLOB_RECURSE PTDFN_SOURCES CONFIGURE_DEPENDS "src/*.cpp")
list(REMOVE_ITEM PTDFN_SOURCES "${CMAKE_CURRENT_SOURCE_DIR}/src/PERFORM.cpp"
    "${CMAKE_CURRENT_SOURCE_DIR}/src/Transport/Transport.cpp")
add_library(ptdfn_core OBJECT ${PTDFN_SOURCES})
add_executable(ptdfn src/PERFORM.cpp src/Transport/Transport.cpp $<TARGET_OBJECTS:ptdfn_core>)
foreach(target ptdfn_core ptdfn)
    target_include_directories(${target} PRIVATE "${UMFPACK_INCLUDE_DIR}" "${Boost_INCLUDE_DIRS}")
    target_compile_options(${target} PRIVATE -O3 -frounding-math)
    target_link_libraries(${target} PRIVATE CGAL::CGAL
        "${umfpack_LIBRARY}" "${cholmod_LIBRARY}" "${amd_LIBRARY}" "${colamd_LIBRARY}")
endforeach()

# Independent chemistry checks.
include(CTest)
if(BUILD_TESTING)
    # Include the real transport implementation so tests exercise the actual
    # accumulation, remapping and reset helpers, not a second model of them.
    add_executable(transport_chemical_age_validation tests/transport_chemical_age_validation.cpp
        $<TARGET_OBJECTS:ptdfn_core>)
    target_include_directories(transport_chemical_age_validation PRIVATE src "${UMFPACK_INCLUDE_DIR}" "${Boost_INCLUDE_DIRS}")
    target_link_libraries(transport_chemical_age_validation PRIVATE CGAL::CGAL
        "${umfpack_LIBRARY}" "${cholmod_LIBRARY}" "${amd_LIBRARY}" "${colamd_LIBRARY}")
    add_test(NAME transport_chemical_age_validation COMMAND transport_chemical_age_validation)
    add_executable(fixed_pair_surface_age_validation tests/fixed_pair_surface_age_validation.cpp $<TARGET_OBJECTS:ptdfn_core>)
    target_include_directories(fixed_pair_surface_age_validation PRIVATE src "${UMFPACK_INCLUDE_DIR}" "${Boost_INCLUDE_DIRS}")
    target_link_libraries(fixed_pair_surface_age_validation PRIVATE CGAL::CGAL "${umfpack_LIBRARY}" "${cholmod_LIBRARY}" "${amd_LIBRARY}" "${colamd_LIBRARY}")
    add_test(NAME fixed_pair_surface_age_validation COMMAND fixed_pair_surface_age_validation)
    foreach(check chemistry_aperture_volume_conservation chemistry_scaling_validation chemistry_coscaling_validation)
        add_executable(${check} "tests/${check}.cpp" src/Chemistry/Chemistry.cpp)
        target_include_directories(${check} PRIVATE src "${Boost_INCLUDE_DIRS}")
        target_link_libraries(${check} PRIVATE CGAL::CGAL)
        add_test(NAME ${check} COMMAND ${check})
    endforeach()
endif()
