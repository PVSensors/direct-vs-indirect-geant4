cmake_minimum_required(VERSION 3.16)
project(DirectVsIndirectGeant4 LANGUAGES CXX)

find_package(Geant4 11.0 REQUIRED)
include(${Geant4_USE_FILE})

add_executable(dvi_sim src/dvi_sim.cc)
target_compile_features(dvi_sim PRIVATE cxx_std_17)
target_link_libraries(dvi_sim PRIVATE ${Geant4_LIBRARIES})
