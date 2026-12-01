cmake_minimum_required(VERSION 3.28)
project(LidarAlgorithm LANGUAGES CXX)
include(FetchContent)
find_package(Threads REQUIRED)
if(NOT TARGET Boost::circular_buffer)
    find_package(Boost 1.88 QUIET CONFIG COMPONENTS circular_buffer)
    if(NOT TARGET Boost::circular_buffer)
        set(BOOST_INCLUDE_LIBRARIES ${BOOST_INCLUDE_LIBRARIES} circular_buffer)
        FetchContent_Declare(boost
            URL https://github.com/boostorg/boost/releases/download/boost-1.88.0/boost-1.88.0-cmake.tar.xz
            URL_HASH SHA256=f48b48390380cfb94a629872346e3a81370dc498896f16019ade727ab72eb1ec
            EXCLUDE_FROM_ALL)
        FetchContent_MakeAvailable(boost)
    endif()
endif()

add_library(LidarAlgorithm INTERFACE)
add_library(Lidar::Algorithm ALIAS LidarAlgorithm)
target_compile_features(LidarAlgorithm INTERFACE cxx_std_20)
target_include_directories(LidarAlgorithm INTERFACE
    "${CMAKE_CURRENT_SOURCE_DIR}/include"
    "${CMAKE_CURRENT_SOURCE_DIR}/include/Math"
    "${CMAKE_CURRENT_SOURCE_DIR}/include/Fit"
    "${CMAKE_CURRENT_SOURCE_DIR}/include/Grid"
    "${CMAKE_CURRENT_SOURCE_DIR}/include/History")
target_link_libraries(LidarAlgorithm INTERFACE Boost::circular_buffer Threads::Threads)

# 作为依赖时不接管宿主的测试开关。
if(PROJECT_IS_TOP_LEVEL)
    include(CTest)
    if(BUILD_TESTING)
        add_subdirectory(tests)
    endif()
endif()
