cmake_minimum_required(VERSION 3.16...4.0)
project(STREAMING_MOD_MINIMIZERS CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE "Release")
endif()

if(UNIX)
  set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -Wall -Wextra")
  set(CMAKE_CXX_FLAGS_RELEASE "-O3 -DNDEBUG -ggdb")
  if(NOT SMM_PORTABLE)
    set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -march=native")
  endif()
endif()

include_directories(${PROJECT_SOURCE_DIR}
                    ${PROJECT_SOURCE_DIR}/external/bits/include
                    ${PROJECT_SOURCE_DIR}/external/bits/external/essentials/include)

add_executable(test_correctness test/test_correctness.cpp)
add_executable(bench bench/bench.cpp)

enable_testing()
add_test(NAME test_correctness COMMAND test_correctness)
