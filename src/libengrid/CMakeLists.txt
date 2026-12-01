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

# TETLIBRARY is propagated by the bundled tet target.

SET(libengrid_HEADERS
  batchdriver.h
  dualiser.h
  volumemesher.h
  facemesh.h
  facemeshgrid.h
  dnmwriter.h
  createdualmesh.h
  egcontainers.h
  blenderreader.h
  objreader.h
  blenderwriter.h
  boundarycondition.h
  boundarylayeroperation.h
  boxselect.h
  cadinterface.h
  celllayeriterator.h
  cellneighbouriterator.h
  cgaltricadinterface.h
  cgnswriter.h
  checkerboardgraphiterator.h
  checkforoverlap.h
  checksurfaceintegrity.h
  surfacehealthreport.h
  fillholes.h
  surfacerepair.h
  farfieldbox.h
  containertricks.h
  correctsurfaceorientation.h
  createboundarylayer.h
  createboundarylayershell.h
  createoffsetsurface.h
  vdboffsetsurface.h
  shelllayer.h
  divideshelllayer.h
  terminateshelllayer.h
  createvolumemesh.h
  createcadtesselation.h
  curve.h
  deletecells.h
  deletepickedcell.h
  deletepickedpoint.h
  deletestraynodes.h
  deletetetras.h
  deletevolumegrid.h
  dialoglineedit.h
  dialogoperation.h
  dolfynwriter.h
  edgelengthsource.h
  edgelengthsourcemanager.h
  eghashset.h
  egvtkinteractorstyle.h
  egvtkobject.h
  elements.h
  eliminatesmallbranches.h
  engrid.h
  engrid_version.h
  error.h
  facefinder.h
  featuretree.h
  filetemplate.h
  fixcadgeometry.h
  fixstl.h
  solverobject.h
  foamreader.h
  foamwriter.h
  geometrysmoother.h
  geometrytools.h
  globalnodegraphinterface.h
  gmshiooperation.h
  gmshreader.h
  gmshwriter.h
  gridsmoother.h
  gridundostack.h
  guicreatesurfacemesh.h
  guideletebadaspecttris.h
  guidivideboundarylayer.h
  guiedgelengthsourcebox.h
  guiedgelengthsourcecone.h
  guiedgelengthsourcegeometry.h
  guiedgelengthsourcepipe.h
  guiedgelengthsourcesphere.h
  guieditboundaryconditions.h
  guiimproveaspectratio.h
  guimainwindow.h
  guimirrormesh.h
  guinormalextrusion.h
  guipick.h
  guiselectboundarycodes.h
  guisetboundarycode.h
  guisettingstab.h
  guisettingsviewer.h
  guisurfacemesher.h
  guitransform.h
  guivolumedelegate.h
  guiflowconditions.h
  insertpoints.h
  iooperation.h
  layerrules.h
  iterator.h
  laplacesmoother.h
  layeriterator.h
  localnodegraphinterface.h
  ../math/linsolve.h
  ../math/mathvector.h
  ../math/mathvector_methods.h
  ../math/mathvector_operators.h
  ../math/mathvector_structs.h
  ../math/smallsquarematrix.h
  mergenodes.h
  meshpartition.h
  meshqualityfaceorientation.h
  meshquality.h
  multipagewidget.h
  multipagewidgetpage.h
  multisolidasciistlreader.h
  neutralwriter.h
  nodelayeriterator.h
  octree.h
  solvertools.h
  operation.h
  optimisation.h
  optimisenormalvector.h
  padsurface.h
  physicalboundarycondition.h
  plywriter.h
  pointfinder.h
  polydatareader.h
  polyline.h
  polymesh.h
  polymolecule.h
  reducedpolydatareader.h
  reducesurfacetriangulation.h
  removepoints.h
  ruleedgelengthsource.h
  seedsimpleprismaticlayer.h
  seligairfoilreader.h
  setboundarycode.h
  showinfo.h
  simplefoamwriter.h
  smoothandswapsurface.h
  smoothingutilities.h
  snaptofeatures.h
  sortablevector.h
  statistics.h
  std_connections.h
  std_includes.h
  stitchholes.h
  stlreader.h
  stlwriter.h
  su2writer.h
  surfacealgorithm.h
  surfacemesher.h
  surfacemeshsmoother.h
  surfacenodemovementcheck.h
  surfaceoperation.h
  swaptriangles.h
  teestreambuf.h
  tetgenoperation.h
  text3d.h
  timer.h
  triangle.h
  triangularcadinterface.h
  tricoord.h
  tvtkoperation.h
  uniquevector.h
  updatedesiredmeshdensity.h
  updatesurfproj.h
  utilities.h
  vertexdelegate.h
  vertexmeshdensity.h
  volumedefinition.h
  vtkEgBoundaryCodesFilter.h
  vtkEgEliminateShortEdges.h
  vtkEgExtractVolumeCells.h
  vtkEgGridFilter.h
  vtkEgNormalExtrusion.h
  vtkEgPolyDataToUnstructuredGridFilter.h
  vtkreader.h
  xmlhandler.h
  guifillplane.h
  guirepairsurface.h
  fillplane.h
  drnumwriter.h
  computemeshdensity.h
)

SET(libengrid_FORMS
  guibooleangeometryoperation.ui
  guicreatesurfacemesh.ui
  guideletebadaspecttris.ui
  guidivideboundarylayer.ui
  guiedgelengthsourcebox.ui
  guiedgelengthsourcecone.ui
  guiedgelengthsourcegeometry.ui
  guiedgelengthsourcepipe.ui
  guiedgelengthsourcesphere.ui
  guieditboundaryconditions.ui
  guiimproveaspectratio.ui
  guimainwindow.ui
  guimirrormesh.ui
  guinormalextrusion.ui
  guipick.ui
  guiselectboundarycodes.ui
  guisetboundarycode.ui
  guisurfacemesher.ui
  guitransform.ui
  guifillplane.ui
  guirepairsurface.ui
  guiflowconditions.ui
)

# Qt's target-aware generators inherit include paths and compile definitions.

SET(libengrid_SOURCES
  ${libengrid_HEADERS}
  batchdriver.cpp
  dualiser.cpp
  facemeshgrid.cpp
  dnmwriter.cpp
  createdualmesh.cpp
  blenderreader.cpp
  objreader.cpp
  surfacehealthreport.cpp
  fillholes.cpp
  surfacerepair.cpp
  farfieldbox.cpp
  blenderwriter.cpp
  boundarycondition.cpp
  boundarylayeroperation.cpp
  boxselect.cpp
  cadinterface.cpp
  celllayeriterator.cpp
  cellneighbouriterator.cpp
  cgaltricadinterface.cpp
  cgnswriter.cpp
  checkforoverlap.cpp
  checksurfaceintegrity.cpp
  correctsurfaceorientation.cpp
  createboundarylayer.cpp
  createboundarylayershell.cpp
  createoffsetsurface.cpp
  vdboffsetsurface.cpp
  shelllayer.cpp
  divideshelllayer.cpp
  terminateshelllayer.cpp
  createvolumemesh.cpp
  createcadtesselation.cpp
  curve.cpp
  deletecells.cpp
  deletepickedcell.cpp
  deletepickedpoint.cpp
  deletestraynodes.cpp
  deletetetras.cpp
  deletevolumegrid.cpp
  dialoglineedit.cpp
  dolfynwriter.cpp
  edgelengthsource.cpp
  edgelengthsourcemanager.cpp
  egvtkinteractorstyle.cpp
  egvtkobject.cpp
  elements.cpp
  eliminatesmallbranches.cpp
  error.cpp
  facefinder.cpp
  featuretree.cpp
  filetemplate.cpp
  fixcadgeometry.cpp
  fixstl.cpp
  solverobject.cpp
  foamreader.cpp
  foamwriter.cpp
  geometrysmoother.cpp
  geometrytools.cpp
  gmshiooperation.cpp
  gmshreader.cpp
  gmshwriter.cpp
  gridsmoother.cpp
  gridundostack.cpp
  volumemesher.cpp
  guicreatesurfacemesh.cpp
  guideletebadaspecttris.cpp
  guidivideboundarylayer.cpp
  guiedgelengthsourcebox.cpp
  guiedgelengthsourcecone.cpp
  guiedgelengthsourcegeometry.cpp
  guiedgelengthsourcepipe.cpp
  guiedgelengthsourcesphere.cpp
  guieditboundaryconditions.cpp
  guiimproveaspectratio.cpp
  guimainwindow.cpp
  guimirrormesh.cpp
  guinormalextrusion.cpp
  guipick.cpp
  guiselectboundarycodes.cpp
  guisetboundarycode.cpp
  guisettingstab.cpp
  guisettingsviewer.cpp
  guisurfacemesher.cpp
  guitransform.cpp
  guivolumedelegate.cpp
  guiflowconditions.cpp
  flowconditions.cpp
  insertpoints.cpp
  iooperation.cpp
  layerrules.cpp
  iterator.cpp
  laplacesmoother.cpp
  layeriterator.cpp
  mergenodes.cpp
  meshpartition.cpp
  meshquality.cpp
  meshqualityfaceorientation.cpp
  multipagewidget.cpp
  multipagewidgetpage.cpp
  multisolidasciistlreader.cpp
  neutralwriter.cpp
  nodelayeriterator.cpp
  octree.cpp
  solvertools.cpp
  operation.cpp
  optimisation.cpp
  optimisenormalvector.cpp
  padsurface.cpp
  physicalboundarycondition.cpp
  plywriter.cpp
  pointfinder.cpp
  polydatareader.cpp
  polyline.cpp
  polymesh.cpp
  polymolecule.cpp
  reducedpolydatareader.cpp
  reducesurfacetriangulation.cpp
  removepoints.cpp
  ruleedgelengthsource.cpp
  seedsimpleprismaticlayer.cpp
  seligairfoilreader.cpp
  setboundarycode.cpp
  showinfo.cpp
  simplefoamwriter.cpp
  smoothandswapsurface.cpp
  smoothingutilities.cpp
  snaptofeatures.cpp
  stitchholes.cpp
  stlreader.cpp
  stlwriter.cpp
  su2writer.cpp
  surfacealgorithm.cpp
  surfacemesher.cpp
  surfacemeshsmoother.cpp
  surfacenodemovementcheck.cpp
  surfaceoperation.cpp
  swaptriangles.cpp
  tetgenoperation.cpp
  text3d.cpp
  timer.cpp
  triangle.cpp
  triangularcadinterface.cpp
  tricoord.cpp
  updatedesiredmeshdensity.cpp
  updatesurfproj.cpp
  utilities.cpp
  vertexdelegate.cpp
  vertexmeshdensity.cpp
  volumedefinition.cpp
  vtkEgBoundaryCodesFilter.cxx
  vtkEgEliminateShortEdges.cxx
  vtkEgExtractVolumeCells.cxx
  vtkEgGridFilter.cxx
  vtkEgNormalExtrusion.cxx
  vtkEgPolyDataToUnstructuredGridFilter.cxx
  vtkreader.cpp
  xmlhandler.cpp
  guifillplane.cpp
  guirepairsurface.cpp
  fillplane.cpp
  drnumwriter.cpp
  computemeshdensity.cpp
)


ADD_LIBRARY(libengrid SHARED ${libengrid_SOURCES} ${libengrid_FORMS} engrid.qrc)
set_target_properties(libengrid PROPERTIES AUTOMOC ON AUTOUIC ON AUTORCC ON)
# vcpkg host rcc may support zstd while the target Qt does not. Use the
# zlib resource format supported by both, independent of host-tool defaults.
set_property(TARGET libengrid PROPERTY AUTORCC_OPTIONS --compress-algo=zlib)

if(${CMAKE_SYSTEM_NAME} MATCHES "Darwin")
  SET_TARGET_PROPERTIES(libengrid PROPERTIES MACOSX_RPATH 1)
endif()

SET_TARGET_PROPERTIES(libengrid PROPERTIES VERSION ${ENGRID_VERSION})
set_target_properties(libengrid PROPERTIES WINDOWS_EXPORT_ALL_SYMBOLS ON)
# Public GUI headers include AUTOUIC output, so consumers need its build path.
# Multi-config generators (Visual Studio/Xcode) use include_<configuration>.
set(_engrid_autogen_dir "${CMAKE_CURRENT_BINARY_DIR}/libengrid_autogen")
set_target_properties(libengrid PROPERTIES AUTOGEN_BUILD_DIR "${_engrid_autogen_dir}")
get_property(_engrid_multi_config GLOBAL PROPERTY GENERATOR_IS_MULTI_CONFIG)
if(_engrid_multi_config)
  set(_engrid_ui_include "${_engrid_autogen_dir}/include_$<CONFIG>")
else()
  set(_engrid_ui_include "${_engrid_autogen_dir}/include")
endif()
target_include_directories(libengrid PUBLIC
  "$<BUILD_INTERFACE:${_engrid_ui_include}>"
  "${CMAKE_CURRENT_SOURCE_DIR}" "${CMAKE_CURRENT_BINARY_DIR}"
  "${PROJECT_SOURCE_DIR}" "${PROJECT_BINARY_DIR}")
target_link_libraries(libengrid PUBLIC tet CGAL::CGAL
  Qt6::Core Qt6::Gui Qt6::Widgets Qt6::Network Qt6::Xml Qt6::OpenGLWidgets)
target_compile_definitions(libengrid PUBLIC
  $<$<CONFIG:Debug>:QT_DEBUG> $<$<NOT:$<CONFIG:Debug>>:QT_NO_DEBUG>)
if(WIN32)
  # Keep our runtime DLL beside engrid.exe for direct build-tree execution.
  set_target_properties(libengrid PROPERTIES
    RUNTIME_OUTPUT_DIRECTORY "${PROJECT_BINARY_DIR}/$<CONFIG>")
  target_compile_definitions(libengrid PUBLIC DLL_EXPORT)
  target_link_libraries(libengrid PRIVATE Psapi)
endif()
if(PROFILING)
  target_compile_options(libengrid PRIVATE $<$<CXX_COMPILER_ID:MSVC>:/Zi> $<$<NOT:$<CXX_COMPILER_ID:MSVC>>:-g>)
endif()

target_link_libraries(libengrid PUBLIC ${VTK_LIBRARIES})
if(ENGRID_USE_OPENVDB AND OpenVDB_FOUND)
  target_link_libraries(libengrid PRIVATE OpenVDB::openvdb)
  target_compile_definitions(libengrid PUBLIC ENGRID_USE_OPENVDB)
endif()
if(ENGRID_USE_CGNS)
  target_compile_definitions(libengrid PUBLIC CGNS_SUPPORT)
  target_link_libraries(libengrid PRIVATE $<IF:$<TARGET_EXISTS:CGNS::cgns_shared>,CGNS::cgns_shared,CGNS::cgns_static>)
endif()
INSTALL(FILES ${libengrid_HEADERS} DESTINATION include/engrid)

