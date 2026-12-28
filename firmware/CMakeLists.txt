cmake_minimum_required(VERSION 3.16)
set(EXTRA_COMPONENT_DIRS "${CMAKE_CURRENT_LIST_DIR}/components")
include($ENV{IDF_PATH}/tools/cmake/project.cmake)
set(PROJECT_VER "1.1.0")
project(novsa_fw)

add_custom_command(
    TARGET ${project_elf} POST_BUILD
    COMMAND ${CMAKE_COMMAND}
        -DNM=${CMAKE_NM}
        -DELF=$<TARGET_FILE:${project_elf}>
        -P ${CMAKE_CURRENT_LIST_DIR}/no_tx.cmake
    COMMENT "Verifying receive-only ELF (no_tx.cmake)"
)
