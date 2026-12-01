# ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
# +                                                                      +
# + This file is part of enGrid.                                         +
# +                                                                      +
# + Copyright 2008-2014 enGits GmbH                                      +
# +                                                                      +
# + enGrid is free software: you can redistribute it and/or modify       +
# + it under the terms of the GNU General Public License as published by +
# + the Free Software Foundation, either version 3 of the License, or    +
# + (at your option) any later version.                                  +
# +                                                                      +
# + enGrid is distributed in the hope that it will be useful,            +
# + but WITHOUT ANY WARRANTY; without even the implied warranty of       +
# + MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the        +
# + GNU General Public License for more details.                         +
# +                                                                      +
# + You should have received a copy of the GNU General Public License    +
# + along with enGrid. If not, see <http://www.gnu.org/licenses/>.       +
# +                                                                      +
# ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++


cmake_minimum_required(VERSION 3.24)
# Manifest features must be selected before the vcpkg toolchain loads.
option(ENGRID_USE_OPENVDB "Enable level-set offset/shell meshing" ON)
option(ENGRID_USE_CGNS "Enable optional CGNS export" OFF)
list(REMOVE_ITEM VCPKG_MANIFEST_FEATURES openvdb cgns)
if(ENGRID_USE_OPENVDB)
  list(APPEND VCPKG_MANIFEST_FEATURES openvdb)
endif()
if(ENGRID_USE_CGNS)
  list(APPEND VCPKG_MANIFEST_FEATURES cgns)
endif()

project(ENGRID VERSION 2.0.0 LANGUAGES C CXX)
include(CTest)
include(GNUInstallDirs)
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)
if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "Build configuration" FORCE)
endif()
if(POLICY CMP0207)
  cmake_policy(SET CMP0207 NEW)
endif()

set(ENGRID_VERSION ${PROJECT_VERSION})
set(ENGRID_MAJOR_VERSION ${PROJECT_VERSION_MAJOR})
set(ENGRID_MINOR_VERSION ${PROJECT_VERSION_MINOR})
set(ENGRID_PATCH_VERSION ${PROJECT_VERSION_PATCH})
set(GIT_SHA1 unknown)
set(GIT_BRANCH unknown)
find_package(Git QUIET)
if(Git_FOUND)
  execute_process(COMMAND "${CMAKE_COMMAND}" -E env GIT_OPTIONAL_LOCKS=0
    "${GIT_EXECUTABLE}" rev-parse --short=12 HEAD
    WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}" OUTPUT_VARIABLE _sha
    OUTPUT_STRIP_TRAILING_WHITESPACE RESULT_VARIABLE _git_result ERROR_QUIET)
  if(_git_result EQUAL 0)
    set(GIT_SHA1 "${_sha}")
  endif()
  execute_process(COMMAND "${CMAKE_COMMAND}" -E env GIT_OPTIONAL_LOCKS=0
    "${GIT_EXECUTABLE}" symbolic-ref --short HEAD
    WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}" OUTPUT_VARIABLE _branch
    OUTPUT_STRIP_TRAILING_WHITESPACE RESULT_VARIABLE _git_result ERROR_QUIET)
  if(_git_result EQUAL 0)
    set(GIT_BRANCH "${_branch}")
  endif()
endif()
add_compile_definitions(GIT_SHA1="${GIT_SHA1}" GIT_BRANCH="${GIT_BRANCH}")
if(MSVC)
  add_compile_definitions(NOMINMAX _USE_MATH_DEFINES)
endif()

find_package(Qt6 6.8 CONFIG REQUIRED COMPONENTS Core Gui Widgets Network Xml OpenGLWidgets)
find_package(CGAL 6 CONFIG REQUIRED)
find_package(VTK 9 CONFIG REQUIRED COMPONENTS
  CommonCore CommonDataModel CommonExecutionModel CommonMath CommonTransforms CommonColor
  FiltersCore FiltersGeneral FiltersGeometry FiltersSources FiltersModeling FiltersExtraction
  IOCore IOGeometry IOLegacy IOPLY IOXML
  RenderingCore RenderingAnnotation RenderingFreeType RenderingOpenGL2
  InteractionStyle InteractionWidgets ChartsCore GUISupportQt
  hdf5)   # VTK's bundled HDF5 (vtk_hdf5.h) for the DrNUM mesh writer
if(ENGRID_USE_OPENVDB)
  # Current vcpkg exports a config package, not the old /opt/... Find module.
  find_package(OpenVDB CONFIG REQUIRED)
endif()
if(ENGRID_USE_CGNS)
  find_package(cgns CONFIG REQUIRED)
endif()
option(PROFILING "Add debugging information to Release for profiling" OFF)
option(ENGRID_TETGEN_CGAL_PREDICATES "Use CGAL predicates in bundled TetGen (matches the former Linux build)" ON)

add_subdirectory(tetgen)
add_subdirectory(libengrid)
add_executable(engrid main.cpp)
target_link_libraries(engrid PRIVATE libengrid)
if(APPLE)
  set_target_properties(engrid PROPERTIES MACOSX_BUNDLE TRUE)
endif()
vtk_module_autoinit(TARGETS engrid libengrid MODULES ${VTK_LIBRARIES})
if(UNIX AND NOT APPLE)
  set_target_properties(engrid libengrid PROPERTIES INSTALL_RPATH "$ORIGIN;$ORIGIN/../${CMAKE_INSTALL_LIBDIR}")
endif()

install(TARGETS engrid libengrid RUNTIME_DEPENDENCY_SET engrid_runtime
  RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
  LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
  ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR}
  BUNDLE DESTINATION .)
# Batch entry points select offscreen even when Qt's default platform is xcb.
# Qt 6.10+ deploys only selected platform plugins unless explicitly included.
set(_qt_batch_plugins)
if(Qt6_VERSION VERSION_GREATER_EQUAL 6.10 AND TARGET Qt6::QOffscreenIntegrationPlugin)
  list(APPEND _qt_batch_plugins INCLUDE_PLUGINS qoffscreen)
endif()
if(WIN32)
  get_filename_component(_msvc_bin "${CMAKE_LINKER}" DIRECTORY)
  if(MSVC)
    install(CODE "set(CMAKE_GET_RUNTIME_DEPENDENCIES_TOOL dumpbin)\nset(CMAKE_GET_RUNTIME_DEPENDENCIES_COMMAND \"${_msvc_bin}/dumpbin.exe\")")
  endif()
  install(RUNTIME_DEPENDENCY_SET engrid_runtime
    DIRECTORIES "${VCPKG_INSTALLED_DIR}/${VCPKG_TARGET_TRIPLET}/bin" "$<TARGET_FILE_DIR:libengrid>"
    PRE_EXCLUDE_REGEXES "[Aa][Pp][Ii]-[Mm][Ss]-.*" "[Ee][Xx][Tt]-[Mm][Ss]-.*"
      "[Mm][Ss][Vv][Cc].*" "[Vv][Cc][Rr][Uu][Nn][Tt][Ii][Mm][Ee].*" "[Cc][Oo][Nn][Cc][Rr][Tt].*"
    POST_EXCLUDE_REGEXES [[.*[\\/][Ww][Ii][Nn][Dd][Oo][Ww][Ss][\\/].*]]
    RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR})
  qt_generate_deploy_app_script(TARGET engrid OUTPUT_SCRIPT _qt_deploy
    NO_UNSUPPORTED_PLATFORM_ERROR ${_qt_batch_plugins} DEPLOY_TOOL_OPTIONS --no-compiler-runtime)
else()
  qt_generate_deploy_app_script(TARGET engrid OUTPUT_SCRIPT _qt_deploy
    NO_UNSUPPORTED_PLATFORM_ERROR ${_qt_batch_plugins})
endif()
install(SCRIPT ${_qt_deploy})
install(FILES "${CMAKE_CURRENT_SOURCE_DIR}/../licence.txt"
  "${CMAKE_CURRENT_SOURCE_DIR}/../gpl.txt"
  "${CMAKE_CURRENT_SOURCE_DIR}/../fdl-1.3.txt"
  DESTINATION ${CMAKE_INSTALL_DATADIR}/engrid/licenses)
install(FILES tetgen/LICENSE DESTINATION ${CMAKE_INSTALL_DATADIR}/engrid/licenses/tetgen)

# Python is a stdlib-only developer reporting tool, never an enGrid runtime.
find_package(Python3 QUIET COMPONENTS Interpreter)
if(Python3_Interpreter_FOUND AND VCPKG_INSTALLED_DIR)
  get_filename_component(_engrid_vcpkg_scripts "${CMAKE_TOOLCHAIN_FILE}" DIRECTORY)
  get_filename_component(_engrid_vcpkg_root "${_engrid_vcpkg_scripts}/../.." ABSOLUTE)
  add_custom_target(engrid_notices
    COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/scripts/collect_dependency_notices.py"
      --installed-dir "${VCPKG_INSTALLED_DIR}" --triplet "${VCPKG_TARGET_TRIPLET}"
      --vcpkg-root "${_engrid_vcpkg_root}"
      --output "${CMAKE_CURRENT_BINARY_DIR}/release-evidence"
    VERBATIM)
  install(DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/release-evidence/licenses/"
    DESTINATION ${CMAKE_INSTALL_DATADIR}/engrid/licenses/third-party OPTIONAL)
endif()

if(BUILD_TESTING)
  if(Python3_Interpreter_FOUND)
    add_test(NAME engrid_notice_collection
      COMMAND "${Python3_EXECUTABLE}" -B "${CMAKE_CURRENT_SOURCE_DIR}/../tests/test_dependency_notices.py")
  endif()
  add_test(NAME engrid_usage COMMAND engrid -h)
  add_test(NAME engrid_batch_usage COMMAND engrid --batch --help)
  set_tests_properties(engrid_usage engrid_batch_usage PROPERTIES TIMEOUT 30)
endif()
