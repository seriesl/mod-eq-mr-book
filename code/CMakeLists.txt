cmake_minimum_required(VERSION 3.16)
project(error_mra)

find_package(samurai REQUIRED)

add_executable(linear_advection linear_advection.cpp)
target_link_libraries(linear_advection PRIVATE samurai::samurai)
#target_include_directories(linear_advection PRIVATE include)

add_executable(burgers_os burgers_os.cpp)
target_link_libraries(burgers_os PRIVATE samurai::samurai)
# target_include_directories(burgers_os PRIVATE include)
