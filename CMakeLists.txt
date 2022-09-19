project(Quantization)

cmake_minimum_required(VERSION 3.5.1)

if(NOT CMAKE_BUILD_TYPE)
	set(CMAKE_BUILD_TYPE Release)
endif()

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

if(CMAKE_COMPILER_IS_GNUCXX)
	add_compile_options(
		-Wall
		-Wextra
		-Werror
		-fdiagnostics-color
	)
endif()

file(GLOB SOURCES "src/*.cpp")
include_directories(src)

add_executable(${PROJECT_NAME} ${SOURCES})