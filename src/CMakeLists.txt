cmake_minimum_required(VERSION 3.10)

project(RigidBodySimulation)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

set(SOURCES main.cpp RigidBody.cpp Functions.cpp)
set(HEADERS RigidBody.h Functions.h)
add_executable(RigidBodySimulation ${SOURCES} ${HEADERS})

find_library(OPENGL_LIBRARY NAMES OpenGL PATHS /usr/lib/x86_64-linux-gnu)
find_library(GLU_LIBRARY NAMES GLU PATHS /usr/lib/x86_64-linux-gnu)

if (OPENGL_LIBRARY AND GLU_LIBRARY)
    message(STATUS "OpenGL found: ${OPENGL_LIBRARY}")
    message(STATUS "GLU found: ${GLU_LIBRARY}")
    target_link_libraries(RigidBodySimulation PRIVATE ${OPENGL_LIBRARY} ${GLU_LIBRARY})
else()
    message(FATAL_ERROR "OpenGL or GLU not found")
endif()

find_package(GLUT REQUIRED)
if (GLUT_FOUND)
    message(STATUS "GLUT found")
    message(STATUS "GLUT libraries: ${GLUT_LIBRARIES}")
else()
    message(FATAL_ERROR "GLUT not found")
endif()

target_link_libraries(RigidBodySimulation PRIVATE GLUT::GLUT)

target_include_directories(RigidBodySimulation PRIVATE ${SDL2_DIR}/include)
target_link_directories(RigidBodySimulation PRIVATE ${SDL2_DIR}/lib)

target_link_libraries(RigidBodySimulation PRIVATE SDL2main SDL2)