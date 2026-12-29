cmake_minimum_required(VERSION 3.16)
project(BHraytracer LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

find_package(OpenMP REQUIRED)
find_package(PNG REQUIRED)

add_library(bh_core STATIC
  src/ConfigValidator.cpp
  src/math/Vec3.cpp
  src/physics/Ray.cpp
  src/physics/StandardOrbit.cpp
  src/physics/GeodesicTable.cpp
  src/physics/EvaluatedTrajectory.cpp
  src/physics/TrajectoryEvaluator.cpp
  src/render/SceneTracer.cpp
  src/io/ImageWriter.cpp
)
target_include_directories(bh_core PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/include)
target_link_libraries(bh_core PUBLIC PNG::PNG OpenMP::OpenMP_CXX)
target_compile_options(bh_core PRIVATE -Wall -Wextra $<$<CONFIG:Release>:-O3>)

add_executable(bh_raytracer
  src/main.cpp
)
target_link_libraries(bh_raytracer PRIVATE bh_core)
target_compile_options(bh_raytracer PRIVATE -Wall -Wextra $<$<CONFIG:Release>:-O3>)

include(CTest)
