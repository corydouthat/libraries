cmake_minimum_required(VERSION 3.19)

project(libraries LANGUAGES CXX)
set(CMAKE_CXX_STANDARD 17)

# Top-level project, or pulled into another project with add_subdirectory()?
# As a subdirectory only the library is defined - no tests.
if (CMAKE_SOURCE_DIR STREQUAL CMAKE_CURRENT_SOURCE_DIR)
	set(LIBRARIES_TOP_LEVEL ON)
else()
	set(LIBRARIES_TOP_LEVEL OFF)
endif()

# Fully guard by placing include directory inside guard
if (NOT TARGET libraries)
	add_library(libraries INTERFACE
		#including files here will force Visual Studio to show library
		src/vec.hpp
		src/quat.hpp
		src/mat.hpp
		#src/vec.cpp
		#src/quat.cpp
		#src/mat.cpp
		src/array_list.hpp
		src/array_mat.hpp
		src/linked_list.hpp
		src/math_misc.hpp
		src/file_help.hpp
		src/det_math.hpp
		src/det_types.hpp
	 )

	target_include_directories(libraries INTERFACE src)
endif()

# Headless tests - only when this is the top-level project
# det_math: C++20, no floating-point contraction (MSVC's default /fp:precise does not contract)
if (LIBRARIES_TOP_LEVEL AND NOT ANDROID)
	add_executable(test_det_math tests/test_det_math.cpp)
	target_link_libraries(test_det_math PRIVATE libraries)
	target_compile_features(test_det_math PRIVATE cxx_std_20)
	find_package(Threads REQUIRED)
	target_link_libraries(test_det_math PRIVATE Threads::Threads)
	add_executable(test_det_types tests/test_det_types.cpp)
	target_link_libraries(test_det_types PRIVATE libraries)
	target_compile_features(test_det_types PRIVATE cxx_std_20)
	add_executable(bench_det_math tests/bench_det_math.cpp)
	target_link_libraries(bench_det_math PRIVATE libraries)
	target_compile_features(bench_det_math PRIVATE cxx_std_20)
	add_executable(bench_det_types tests/bench_det_types.cpp)
	target_link_libraries(bench_det_types PRIVATE libraries)
	target_compile_features(bench_det_types PRIVATE cxx_std_20)
	if (NOT MSVC)
		target_compile_options(test_det_math PRIVATE -ffp-contract=off)
		target_compile_options(test_det_types PRIVATE -ffp-contract=off)
		target_compile_options(bench_det_math PRIVATE -ffp-contract=off)
		target_compile_options(bench_det_types PRIVATE -ffp-contract=off)
	endif()
	# GCC on Linux: the accuracy reference (__float128, libquadmath; the header is not needed)
	if (CMAKE_CXX_COMPILER_ID STREQUAL "GNU" AND CMAKE_SYSTEM_PROCESSOR MATCHES "x86_64|AMD64")
		find_library(QUADMATH_LIB NAMES quadmath libquadmath.so.0 PATHS /usr/lib64 /usr/lib/x86_64-linux-gnu)
		if (QUADMATH_LIB)
			target_compile_definitions(test_det_math PRIVATE DET_TEST_QUAD)
			target_link_libraries(test_det_math PRIVATE ${QUADMATH_LIB})
		endif()
	endif()
endif()
