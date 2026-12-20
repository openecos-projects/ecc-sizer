
# set(CMAKE_CXX_STANDARD 14)

# Please set your environment
# set(TCLLIB "-L ../module/tcl/unix/install-sp/lib -ltcl")
# set(ZLIB_HOME "__YOUR_ZLIB_HOME__/lib")
# set(CMAKE_BUILD_TYPE Debug)
# set(CMAKE_CXX_FLAGS_DEBUG "$ENV{CXXFLAGS} -O0 -g -ggdb") 

# add_subdirectory(thirdparty/OpenROAD)
# include("openroad")
# Below references submodule
# set(CMAKE_BUILD_TYPE Debug) # -O0 -Og -fstandalone-debug
# set(CMAKE_BUILD_TYPE Release) # -O0 -Og -fstandalone-debug

set(CMAKE_CXX_FLAGS_DEBUG "$ENV{CXXFLAGS} -O0 -g -Wall -Wextra") # -fsanitize=address -Wl --start-group
set(CMAKE_C_FLAGS_DEBUG  "${CMAKE_C_FLAGS} -O0 -g -Wall -Wextra")

set(CMAKE_CXX_FLAGS_RELEASE "$ENV{CXXFLAGS} -O3 -DNDEBUG") #  -DNDEBUG # -DNDEBUG
set(CMAKE_C_FLAGS_RELEASE "${CMAKE_C_FLAGS} -O3")

set(OPENROAD_HOME ${CMAKE_CURRENT_SOURCE_DIR}/../thirdparty/OpenROAD/src/)
set(OPENROAD_HEADERS ${CMAKE_CURRENT_SOURCE_DIR}/../thirdparty/OpenROAD/include/)  
set(OPENSTA_HOME ${OPENROAD_HOME}/sta)
set(OPENSTA_HDEAR_HOME "${OPENSTA_HOME}/include/")
set(OPENSTA_para_HDEAR_HOME "${OPENSTA_HOME}/parasitics/")
set(OPENDB_HDEAR_HOME "${OPENROAD_HOME}/odb/include/")
set(OPENDP_HDEAR_HOME "${OPENROAD_HOME}/dpl/include/")
set(FASTROUTE_HDEAR_HOME "${OPENROAD_HOME}/grt/include/")

list(APPEND CMAKE_MODULE_PATH "${PROJECT_SOURCE_DIR}/cmake/")

option(ENABLE_PROFILER "Enable gperftools CPU profiler support" OFF)
if(ENABLE_PROFILER)
    find_package(PROFILER QUIET)
    if(NOT LIBPROFILER_FOUND)
        message(FATAL_ERROR "ENABLE_PROFILER=ON requires gperftools profiler headers and library")
    endif()
    message(STATUS "gperftools profiler support enabled")
else()
    set(LIBPROFILER_FOUND FALSE)
    message(STATUS "gperftools profiler support disabled")
endif()

message(STATUS )
set(dbSTA_HDEAR_HOME "${OPENROAD_HOME}/dbSta/include/")
message(STATUS "OPENSTA_HDEAR_HOME: ${OPENSTA_HDEAR_HOME}")
message(STATUS "OPENSTA_para_HDEAR_HOME: ${OPENSTA_para_HDEAR_HOME}")
message(STATUS "OPENSTA_HOME: ${OPENSTA_HOME}")
# include_directories(${ZLIB_HOME}/../include)
include_directories(${OPENSTA_HDEAR_HOME}
                    ${dbSTA_HDEAR_HOME}
                    ${OPENSTA_HDEAR_HOME}/sta
                    ${OPENSTA_para_HDEAR_HOME}
                    ${TCL_INCLUDE_PATH}
                    ${OPENSTA_HOME}
                    ${OPENDB_HDEAR_HOME}
                    ${OPENDP_HDEAR_HOME}
                    ${FASTROUTE_HDEAR_HOME}
                    )
include_directories(${CMAKE_CURRENT_SOURCE_DIR}/../thirdparty/dreamplace-legalize)

file(GLOB SOURCES "*.cpp"
    "${CMAKE_CURRENT_SOURCE_DIR}/../thirdparty/dreamplace-legalize/greedy_legalize/src/*.cpp"
    "${CMAKE_CURRENT_SOURCE_DIR}/../thirdparty/dreamplace-legalize/utility/src/*.cpp")

add_executable(Sizer ${SOURCES})

if(BUILD_TESTING)
    add_executable(ecc_sizer_lef_layer_rc_test
        ${CMAKE_CURRENT_SOURCE_DIR}/../tests/lef_layer_rc_test.cpp
        ${CMAKE_CURRENT_SOURCE_DIR}/lef_layer_rc.cpp
    )
    target_include_directories(ecc_sizer_lef_layer_rc_test PRIVATE
        ${CMAKE_CURRENT_SOURCE_DIR}
    )
    add_test(NAME ecc_sizer_lef_layer_rc COMMAND ecc_sizer_lef_layer_rc_test)

    add_executable(ecc_sizer_option_line_test
        ${CMAKE_CURRENT_SOURCE_DIR}/../tests/option_line_test.cpp
    )
    target_include_directories(ecc_sizer_option_line_test PRIVATE
        ${CMAKE_CURRENT_SOURCE_DIR}
    )
    add_test(NAME ecc_sizer_option_line COMMAND ecc_sizer_option_line_test)

    add_executable(ecc_sizer_sdk_test ${CMAKE_CURRENT_SOURCE_DIR}/../tests/sdk_test.cpp)
    target_include_directories(ecc_sizer_sdk_test PRIVATE ${CMAKE_CURRENT_SOURCE_DIR})
    add_test(NAME ecc_sizer_sdk COMMAND ecc_sizer_sdk_test)

    find_package(ZLIB REQUIRED)
    add_executable(ecc_sizer_output_validation_test
        ${CMAKE_CURRENT_SOURCE_DIR}/../tests/output_validation_test.cpp
    )
    target_include_directories(ecc_sizer_output_validation_test PRIVATE ${CMAKE_CURRENT_SOURCE_DIR})
    target_link_libraries(ecc_sizer_output_validation_test PRIVATE ZLIB::ZLIB)
    add_test(NAME ecc_sizer_output_validation COMMAND ecc_sizer_output_validation_test)

    add_executable(ecc_sizer_liberty_lut_test
        ${CMAKE_CURRENT_SOURCE_DIR}/../tests/liberty_lut_test.cpp
        ${CMAKE_CURRENT_SOURCE_DIR}/liberty_lut.cpp
    )
    target_include_directories(ecc_sizer_liberty_lut_test PRIVATE
        ${CMAKE_CURRENT_SOURCE_DIR}
    )
    target_link_libraries(ecc_sizer_liberty_lut_test OpenSTA)
    add_test(NAME ecc_sizer_liberty_lut COMMAND ecc_sizer_liberty_lut_test)

    add_executable(ecc_sizer_vt_groups_test
        ${CMAKE_CURRENT_SOURCE_DIR}/../tests/vt_groups_test.cpp
        ${CMAKE_CURRENT_SOURCE_DIR}/vt_groups.cpp
    )
    target_include_directories(ecc_sizer_vt_groups_test PRIVATE
        ${CMAKE_CURRENT_SOURCE_DIR}
    )
    add_test(NAME ecc_sizer_vt_groups COMMAND ecc_sizer_vt_groups_test)

    add_executable(ecc_sizer_special_net_test
        ${CMAKE_CURRENT_SOURCE_DIR}/../tests/special_net_test.cpp
        ${CMAKE_CURRENT_SOURCE_DIR}/special_net.cpp
    )
    target_include_directories(ecc_sizer_special_net_test PRIVATE
        ${CMAKE_CURRENT_SOURCE_DIR}
        ${OPENROAD_HOME}/utl/include
    )
    target_link_libraries(ecc_sizer_special_net_test odb)
    add_test(NAME ecc_sizer_special_net COMMAND ecc_sizer_special_net_test)

    add_executable(ecc_sizer_legalize_test
        ${CMAKE_CURRENT_SOURCE_DIR}/../tests/legalize_test.cpp
        ${CMAKE_CURRENT_SOURCE_DIR}/legalize_core.cpp
        ${CMAKE_CURRENT_SOURCE_DIR}/../thirdparty/dreamplace-legalize/greedy_legalize/src/greedy_legalize_cpu.cpp
        ${CMAKE_CURRENT_SOURCE_DIR}/../thirdparty/dreamplace-legalize/greedy_legalize/src/legalize_bin_cpu.cpp
        ${CMAKE_CURRENT_SOURCE_DIR}/../thirdparty/dreamplace-legalize/greedy_legalize/src/merge_bin_cpu.cpp
        ${CMAKE_CURRENT_SOURCE_DIR}/../thirdparty/dreamplace-legalize/utility/src/msg.cpp
    )
    target_include_directories(ecc_sizer_legalize_test PRIVATE
        ${CMAKE_CURRENT_SOURCE_DIR}
        ${CMAKE_CURRENT_SOURCE_DIR}/../thirdparty/dreamplace-legalize
    )
    add_test(NAME ecc_sizer_legalize COMMAND ecc_sizer_legalize_test)
endif()

if(LIBPROFILER_FOUND)
    target_compile_definitions(Sizer PRIVATE HAVE_GPERFTOOLS_PROFILER)
    target_link_libraries(Sizer PRIVATE gperftools::profiler)
endif()

target_link_libraries(Sizer 
    openroad
    ${TCL_LIB}
    utl_lib
    utl
    odb
    OpenSTA
    dbSta
    grt
    # omp
    gui
    -L${ZLIB_HOME} -lz
    -lm -lpthread -ldl
    dbSta_lib
    grt_lib
    # openroad
    odb
    # utl
)

if(BUILD_TESTING)
    add_executable(ecc_sizer_replay_test
        ${CMAKE_CURRENT_SOURCE_DIR}/../tests/replay_test.cpp
        ${CMAKE_CURRENT_SOURCE_DIR}/replay_capture.cpp
    )
    target_include_directories(ecc_sizer_replay_test PRIVATE ${CMAKE_CURRENT_SOURCE_DIR})
    target_link_libraries(ecc_sizer_replay_test PRIVATE odb)
    find_package(Python3 COMPONENTS Interpreter REQUIRED)
    add_test(NAME ecc_sizer_sdk_parity
        COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/../tests/check_sdk_parity.py)
    set_tests_properties(ecc_sizer_sdk_parity PROPERTIES SKIP_REGULAR_EXPRESSION "^SKIP:")
    add_test(NAME ecc_sizer_replay
        COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/../tests/replay_test.py
                $<TARGET_FILE:ecc_sizer_replay_test>)
endif()
