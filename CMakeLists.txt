project(Quantization)

cmake_minimum_required(VERSION 3.5.1)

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