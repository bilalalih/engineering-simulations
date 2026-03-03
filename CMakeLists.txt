cmake_minimum_required(VERSION 3.16)
project(RoboticsSim)
include(CTest)
enable_testing()

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

add_executable(robotics_sim
    src/main.cpp
    src/mat2.cpp
    src/vec2.cpp
)

add_executable(test_math
    src/test_math.cpp
    src/mat2.cpp
    src/vec2.cpp
)
add_test(NAME math COMMAND test_math)

add_executable(test_sim
    src/test_sim.cpp
    src/csv_logger.cpp
    src/msd.cpp
    src/sim_clock.cpp
)

add_executable(test_pid
    src/test_pid.cpp
    src/csv_logger.cpp
    src/sim_clock.cpp
    src/pid.cpp
    src/msd.cpp
)

add_executable(test_arm2
    src/test_arm2.cpp
    src/sim_clock.cpp
    src/csv_logger.cpp
    src/vec2.cpp
    src/mat2.cpp
    src/arm2.cpp
)

add_executable(test_taskspace
    src/test_taskspace.cpp
    src/sim_clock.cpp
    src/csv_logger.cpp
    src/vec2.cpp
    src/mat2.cpp
    src/arm2.cpp
    src/jacobian2.cpp
)

add_executable(test_taskspace_arm3
    src/test_taskspace_arm3.cpp
    src/sim_clock.cpp
    src/csv_logger.cpp
    src/vec2.cpp
    src/arm3.cpp
    src/arm2.cpp
    src/jacobian3.cpp
)
add_test(NAME taskspace_3d COMMAND test_taskspace_arm3)

add_executable(test_jacobian_arm3
    src/test_jacobian_arm3.cpp
    src/vec2.cpp
    src/arm3.cpp
    src/jacobian3.cpp
)
add_test(NAME jacobian_arm3 COMMAND test_jacobian_arm3)

add_executable(test_dls_map_arm3
    src/test_dls_map_arm3.cpp
    src/vec2.cpp
    src/arm3.cpp
    src/jacobian3.cpp
)
add_test(NAME dls_map_arm3 COMMAND test_dls_map_arm3)

add_executable(test_dls_singularity_arm3
    src/test_dls_singularity_arm3.cpp
    src/vec2.cpp
    src/arm3.cpp
    src/jacobian3.cpp
)
add_test(NAME dls_singularity_arm3 COMMAND test_dls_singularity_arm3)

add_executable(test_regression_circle_arm3
    src/test_regression_circle_arm3.cpp
    src/sim_clock.cpp
    src/vec2.cpp
    src/arm3.cpp
    src/jacobian3.cpp
)
add_test(NAME regression_circle_arm3 COMMAND test_regression_circle_arm3)

add_executable(test_regression_circle_arm3_hard
    src/test_regression_circle_arm3_hard.cpp
    src/sim_clock.cpp
    src/vec2.cpp
    src/arm3.cpp
    src/jacobian3.cpp
)
add_test(NAME regression_circle_arm3_hard COMMAND test_regression_circle_arm3_hard)

add_executable(test_regression_circle_arm3_hard_dist_fast
    src/test_regression_circle_arm3_hard_dist_fast.cpp
    src/sim_clock.cpp
    src/vec2.cpp
    src/arm3.cpp
    src/jacobian3.cpp
)
add_test(NAME regression_circle_arm3_hard_dist_fast COMMAND test_regression_circle_arm3_hard_dist_fast)
