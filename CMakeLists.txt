cmake_minimum_required(VERSION 3.25)
project(starship_catch_gnc LANGUAGES C CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
if(NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE Release)
endif()
set(CMAKE_CXX_FLAGS_RELEASE "-O3 -DNDEBUG")

set(GNC_WARN -Wall -Wextra -Wpedantic)
set(GNC_OPT -O3 -march=native)
if(MINGW)
    # SEH frames only guarantee 16-byte stack alignment; AVX spills must tolerate it.
    list(APPEND GNC_OPT -Wa,-muse-unaligned-vector-move)
endif()

function(gnc_flags target)
    target_compile_options(${target} PRIVATE ${GNC_WARN} ${GNC_OPT})
    target_include_directories(${target} PRIVATE ${CMAKE_SOURCE_DIR}/src)
    if(MINGW)
        target_link_options(${target} PRIVATE -static -static-libgcc -static-libstdc++)
    endif()
endfunction()

add_library(gnc_core STATIC
    src/math/geodesy.cpp
    src/math/qp_solver.cpp
    src/physics/vehicle.cpp
    src/physics/aero_thermal.cpp
    src/physics/actuators.cpp
    src/physics/dynamics.cpp
    src/sensors/sensor_suite.cpp
    src/gnc/es_ekf.cpp
    src/gnc/entry_guidance.cpp
    src/gnc/scvx_flip.cpp
    src/gnc/controller.cpp
    src/gnc/flight_computer.cpp
    src/sim/simulation.cpp
)
target_compile_options(gnc_core PRIVATE ${GNC_WARN} ${GNC_OPT})
target_include_directories(gnc_core PUBLIC ${CMAKE_SOURCE_DIR}/src)
find_package(Threads REQUIRED)
target_link_libraries(gnc_core PUBLIC Threads::Threads)

add_executable(gnc_validation src/bench/gnc_validation.cpp)
gnc_flags(gnc_validation)
target_link_libraries(gnc_validation PRIVATE gnc_core)

add_executable(monte_carlo src/bench/monte_carlo.cpp)
gnc_flags(monte_carlo)
target_link_libraries(monte_carlo PRIVATE gnc_core)

# Raylib 5.5: reuse the local source cache when present, otherwise fetch tag 5.5.
include(FetchContent)
set(CMAKE_POLICY_VERSION_MINIMUM 3.5)
set(CMAKE_WARN_DEPRECATED OFF CACHE BOOL "" FORCE)
set(BUILD_EXAMPLES OFF CACHE BOOL "" FORCE)
set(BUILD_GAMES OFF CACHE BOOL "" FORCE)
set(PLATFORM Desktop CACHE STRING "" FORCE)
set(RAYLIB_LOCAL_CACHE "C:/Users/Rishith/nbody/build/_deps/raylib-src")
if(EXISTS "${RAYLIB_LOCAL_CACHE}/CMakeLists.txt")
    set(FETCHCONTENT_SOURCE_DIR_RAYLIB "${RAYLIB_LOCAL_CACHE}" CACHE PATH "" FORCE)
endif()
FetchContent_Declare(raylib
    GIT_REPOSITORY https://github.com/raysan5/raylib.git
    GIT_TAG 5.5
    GIT_SHALLOW TRUE
    SYSTEM
)
FetchContent_MakeAvailable(raylib)
target_compile_options(raylib PRIVATE -w)
if(TARGET glfw)
    target_compile_options(glfw PRIVATE -w)
endif()
get_target_property(RAYLIB_INC raylib INTERFACE_INCLUDE_DIRECTORIES)
set_target_properties(raylib PROPERTIES INTERFACE_SYSTEM_INCLUDE_DIRECTORIES "${RAYLIB_INC}")

add_executable(starship_catch_gnc
    src/main.cpp
    src/render/renderer3d.cpp
    src/render/hud.cpp
)
gnc_flags(starship_catch_gnc)
target_link_libraries(starship_catch_gnc PRIVATE gnc_core raylib)

enable_testing()
add_test(NAME gnc_validation COMMAND gnc_validation WORKING_DIRECTORY ${CMAKE_SOURCE_DIR})
set_tests_properties(gnc_validation PROPERTIES TIMEOUT 3600)
