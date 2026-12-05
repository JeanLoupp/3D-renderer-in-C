cmake_minimum_required(VERSION 3.24)

project(cpuRenderer LANGUAGES C)

set(APP_NAME main)

add_executable(${APP_NAME})

target_sources(${APP_NAME} PRIVATE
    main.c
)

include(FetchContent)
set(BUILD_SHARED_LIBS OFF)

# SLD2
set(SDL_SHARED OFF)
set(SDL_STATIC ON)
set(SDL_TESTS OFF)

FetchContent_Declare(
    sdl
    GIT_REPOSITORY https://github.com/libsdl-org/SDL.git
    GIT_TAG release-2.32.10
)

FetchContent_MakeAvailable(sdl)

# SDL Image
set(SDL2IMAGE_AVIF OFF)
set(SDL2IMAGE_SAMPLES OFF)
set(SDL2IMAGE_TESTS OFF)

FetchContent_Declare(
    sdl-image
    GIT_REPOSITORY https://github.com/libsdl-org/SDL_image.git
    GIT_TAG release-2.8.10
)

FetchContent_MakeAvailable(sdl-image)


target_link_libraries(${APP_NAME} PRIVATE 
    SDL2::SDL2main
    SDL2::SDL2-static
    SDL2_image::SDL2_image-static
)

if(MSVC)
    target_compile_options(${APP_NAME} PRIVATE
        /W4
    )
else()
    target_compile_options(${APP_NAME} PRIVATE
        -Wall
        -Wextra
    )
endif()

target_compile_definitions(${APP_NAME} PRIVATE
    PROJECT_ROOT="${PROJECT_SOURCE_DIR}/"
)
