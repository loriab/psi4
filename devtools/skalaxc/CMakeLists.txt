cmake_minimum_required(VERSION 3.25)
project(skalaxc_prototypes CXX)
set(CMAKE_CXX_STANDARD 20)
find_package(SkalaXC CONFIG REQUIRED COMPONENTS CXX)
find_package(Eigen3 REQUIRED NO_MODULE)

# linked against libskalaxc (and so libtorch) at build time
add_executable(smoke smoke.cpp)
target_link_libraries(smoke PRIVATE SkalaXC::skalaxc Eigen3::Eigen)

# only SkalaXC's C headers at build time; libskalaxc.so is dlopen'd at runtime
add_executable(dlproto dlproto.cpp)
target_include_directories(dlproto PRIVATE $<TARGET_PROPERTY:SkalaXC::skalaxc,INTERFACE_INCLUDE_DIRECTORIES>)
target_link_libraries(dlproto PRIVATE ${CMAKE_DL_LIBS})
