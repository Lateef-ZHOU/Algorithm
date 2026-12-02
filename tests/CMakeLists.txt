# 基础目标的依赖检查先于平滑测试所需的 OpenMP。
foreach(dependency Qt6::Core Lidar::FamilyCore Lidar::DeviceCore OpenMP::OpenMP_CXX)
    if(TARGET ${dependency})
        message(FATAL_ERROR "Algorithm unexpectedly loaded ${dependency}")
    endif()
endforeach()

if(MSVC)
    set(test_compile_options /W4 /WX /utf-8)
else()
    set(test_compile_options -Wall -Wextra -Wpedantic -Werror)
endif()

# 同一份夹具先编译通过，再分别实例化两种应拒绝的单调表。
set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS
    "${PROJECT_SOURCE_DIR}/include/Grid/AxisMapping.h"
    "${CMAKE_CURRENT_SOURCE_DIR}/mapping_validation.cpp")
block()
    set(CMAKE_TRY_COMPILE_TARGET_TYPE STATIC_LIBRARY)
    string(JOIN " " probe_options ${test_compile_options})
    string(APPEND CMAKE_CXX_FLAGS " ${probe_options}")
    foreach(table IN ITEMS VALID FOLDBACK NONFINITE)
        try_compile(table_accepted
            SOURCES "${CMAKE_CURRENT_SOURCE_DIR}/mapping_validation.cpp"
            CMAKE_FLAGS "-DINCLUDE_DIRECTORIES:STRING=${PROJECT_SOURCE_DIR}/include"
            COMPILE_DEFINITIONS "-DPROBE_${table}"
            CXX_STANDARD 20 CXX_STANDARD_REQUIRED ON
            NO_CACHE OUTPUT_VARIABLE validation_output)
        if(table STREQUAL "VALID")
            if(NOT table_accepted)
                message(FATAL_ERROR "Mapping validation fixture did not compile:\n${validation_output}")
            endif()
        elseif(table_accepted)
            message(FATAL_ERROR "MonotonicTableMapping accepted the ${table} table")
        endif()
    endforeach()
endblock()

find_package(OpenMP REQUIRED COMPONENTS CXX)
foreach(test object_policy gauss_fit wall_clock_history grid_smoothing)
    add_executable(${test} ${test}.cpp)
    target_link_libraries(${test} PRIVATE Lidar::Algorithm)
    add_test(NAME ${test} COMMAND ${test})
    set_tests_properties(${test} PROPERTIES TIMEOUT 30)
endforeach()
target_link_libraries(grid_smoothing PRIVATE OpenMP::OpenMP_CXX)
set_tests_properties(grid_smoothing PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=4;OMP_DYNAMIC=FALSE")
add_executable(module_smoke smoke.cpp)
target_link_libraries(module_smoke PRIVATE Lidar::Algorithm)
add_test(NAME module_smoke COMMAND module_smoke)
file(GLOB_RECURSE headers CONFIGURE_DEPENDS "${PROJECT_SOURCE_DIR}/include/*.h")
set(units)
foreach(header IN LISTS headers)
    file(RELATIVE_PATH relative "${PROJECT_SOURCE_DIR}/include" "${header}")
    string(MAKE_C_IDENTIFIER "${relative}" unit)
    file(WRITE "${CMAKE_CURRENT_BINARY_DIR}/${unit}.cpp" "#include <${relative}>\n")
    list(APPEND units "${CMAKE_CURRENT_BINARY_DIR}/${unit}.cpp")
endforeach()
add_library(public_headers OBJECT ${units})
target_link_libraries(public_headers PRIVATE Lidar::Algorithm OpenMP::OpenMP_CXX)
foreach(target object_policy gauss_fit wall_clock_history grid_smoothing module_smoke public_headers)
    target_compile_options(${target} PRIVATE ${test_compile_options})
endforeach()
