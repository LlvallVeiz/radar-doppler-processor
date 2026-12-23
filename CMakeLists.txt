cmake_minimum_required(VERSION 3.16)
project(radar_doppler_processor C)

set(CMAKE_C_STANDARD 11)
set(CMAKE_C_STANDARD_REQUIRED ON)
if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release)
endif()

add_library(rdp src/rng.c src/fft.c src/scene.c src/processor.c
                src/cfar.c src/io.c)
target_include_directories(rdp PUBLIC include)
target_compile_options(rdp PRIVATE -Wall -Wextra -Wpedantic)
target_link_libraries(rdp PUBLIC m)

add_executable(radar-doppler src/main.c)
target_link_libraries(radar-doppler PRIVATE rdp)

enable_testing()
add_executable(test_radar tests/test_radar.c)
target_link_libraries(test_radar PRIVATE rdp)
add_test(NAME test_radar COMMAND test_radar)
