add_executable (checkulps
	        checkulps.cc
		description.cc
		refimpls.cc
		refimpls_mpfr.cc
)
set (CMAKE_INCLUDE_CURRENT_DIR on)

find_package(OpenMP REQUIRED)

find_package(PkgConfig REQUIRED)

pkg_check_modules(MPFR REQUIRED mpfr)
pkg_check_modules(GMP REQUIRED gmp)

# For aarch64/x86_64 the default system mpfr usually is built with
# -mtls-dialect=traditional (aarch64) or -mtls-dialect=gnu (x86),
# which incurs in extra overhead for TLS access compared to the
# GNUv2 abi (-mtls-dialect=desc or -mtls-dialect=gnu2).  Linking
# statically avoids the overhead since this only matter for dynamic
# linking.  The static archives are just an optimization, and plenty of
# distributions do not ship them, so fall back to the shared libraries
# reported by pkg-config when they are not installed.
option(CHECKULPS_STATIC_MPFR
       "Link mpfr/gmp statically when the archives are available" ON)

if (MPFR_LINK_LIBRARIES AND GMP_LINK_LIBRARIES)
    set(MPFR_GMP_LIBS ${MPFR_LINK_LIBRARIES} ${GMP_LINK_LIBRARIES})
else()
    set(MPFR_GMP_LIBS ${MPFR_LIBRARIES} ${GMP_LIBRARIES})
endif()
list(REMOVE_DUPLICATES MPFR_GMP_LIBS)

if (CHECKULPS_STATIC_MPFR)
    set(_saved_suffixes ${CMAKE_FIND_LIBRARY_SUFFIXES})
    set(CMAKE_FIND_LIBRARY_SUFFIXES .a ${CMAKE_FIND_LIBRARY_SUFFIXES})
    find_library(GMP_STATIC_LIB libgmp.a)
    find_library(MPFR_STATIC_LIB libmpfr.a)
    set(CMAKE_FIND_LIBRARY_SUFFIXES ${_saved_suffixes})

    if (GMP_STATIC_LIB AND MPFR_STATIC_LIB)
        set(MPFR_GMP_LIBS ${MPFR_STATIC_LIB} ${GMP_STATIC_LIB})
    else()
        message(STATUS "Static mpfr/gmp not found, linking against the "
                       "shared libraries instead")
    endif()
endif()
message(STATUS "Using mpfr/gmp: ${MPFR_GMP_LIBS}")

target_include_directories(checkulps PRIVATE "${COMMON_INCLUDE_DIR}")
target_include_directories(checkulps PUBLIC ${GMP_INCLUDE_DIRS})
target_include_directories(checkulps PUBLIC ${MPFR_INCLUDE_DIRS})

target_link_libraries(checkulps PRIVATE argparse)
target_link_libraries(checkulps PRIVATE nlohmann_json::nlohmann_json)
target_link_libraries(checkulps PRIVATE OpenMP::OpenMP_CXX)
target_link_libraries(checkulps PRIVATE ${MPFR_GMP_LIBS})
target_link_libraries(checkulps PRIVATE m)

if(APPLE)
    target_link_options(checkulps PRIVATE -undefined dynamic_lookup)
endif()
