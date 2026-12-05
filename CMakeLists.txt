cmake_minimum_required(VERSION 3.16)
project(rsvc LANGUAGES C)

option(RSVC_BUILD_CLI "Build the host PCM/packet command-line tool" OFF)

add_library(rsvc STATIC
    src/bits.c
    src/voicing.c
    src/fast_fft.c
    src/codec_core.c
    src/2400/fixed_codec.c
)
target_compile_features(rsvc PUBLIC c_std_11)
target_include_directories(rsvc PUBLIC include PRIVATE src)
target_compile_options(rsvc PRIVATE -Wall -Wextra -ffunction-sections -fdata-sections)

if(RSVC_BUILD_CLI)
    add_executable(rsvc_cli tools/rsvc_cli.c)
    set_target_properties(rsvc_cli PROPERTIES OUTPUT_NAME rsvc)
    target_link_libraries(rsvc_cli PRIVATE rsvc)
endif()
