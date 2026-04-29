cmake_minimum_required(VERSION 3.25.2)

project(park_ccmm_fideslib LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

find_package(fideslib REQUIRED CONFIG)

set(CMAKE_CXX_COMPILER ${FIDESLIB_CXX_COMPILER})
set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} ${FIDESLIB_CXX_FLAGS}")

add_executable(fides_smoke src/main.cpp)
target_link_libraries(fides_smoke PRIVATE fideslib::fideslib)
