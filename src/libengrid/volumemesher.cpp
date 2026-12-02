// ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// +                                                                      +
// + This file is part of enGrid.                                         +
// +                                                                      +
// + Copyright 2008-2014 enGits GmbH                                      +
// +                                                                      +
// + enGrid is free software: you can redistribute it and/or modify       +
// + it under the terms of the GNU General Public License as published by +
// + the Free Software Foundation, either version 3 of the License, or    +
// + (at your option) any later version.                                  +
// +                                                                      +
// + enGrid is distributed in the hope that it will be useful,            +
// + but WITHOUT ANY WARRANTY; without even the implied warranty of       +
// + MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the        +
// + GNU General Public License for more details.                         +
// +                                                                      +
// + You should have received a copy of the GNU General Public License    +
// + along with enGrid. If not, see <http://www.gnu.org/licenses/>.       +
// +                                                                      +
// ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
#include "volumemesher.h"
#include "layerrules.h"

#include "guimainwindow.h"
#include "createboundarylayer.h"
#include "createvolumemesh.h"
#include "meshpartition.h"
#include "volumedefinition.h"
#include "shelllayer.h"
#include "divideshelllayer.h"
#include "terminateshelllayer.h"
#include "featuretree.h"
#include "geometrytools.h"

#include <QMap>
#include <vtkDoubleArray.h>
#include <vtkIntArray.h>
#include <vtkPointData.h>
#include "vdboffsetsurface.h"

#include <QElapsedTimer>
#include <QTextStream>
#include <cstring>
#include <unordered_map>

VolumeMesher::VolumeMesher()
{
  EG_TYPENAME;
  m_CreateLayer      = true;
  m_CreateTets       = true;
  m_DirectionSet     = false;
  m_Direction        = DIRECTION_AUTO;
  m_MethodSet        = false;
  m_Method           = METHOD_SHELL;
  m_TetPasses        = 2;
  m_TetRefineInPlace = true;
  m_TetRefineQuality = 1.6;
  m_InterfaceCode    = -1;
}

QString VolumeMesher::directionName(Direction d)
{
  if (d == DIRECTION_A) return "A";
  if (d == DIRECTION_B) return "B";
  return "auto";
}

VolumeMesher::Direction VolumeMesher::directionFromName(QString name)
{
  name = name.trimmed().toLower();
  if (name == "a" || name == "green"  || name == "reverse") return DIRECTION_A;
  if (name == "b" || name == "yellow" || name == "normal")  return DIRECTION_B;
  return DIRECTION_AUTO;
}

QString VolumeMesher::methodName(Method m)
{
  return (m == METHOD_CLASSICAL) ? "classical" : "shell";
}

VolumeMesher::Method VolumeMesher::methodFromName(QString name)
{
  name = name.trimmed().toLower();
  if (name == "classical" || name == "marching") return METHOD_CLASSICAL;
  return METHOD_SHELL;
}

bool VolumeMesher::readShellSettings(ShellLayer::Parameters &layer, DivideShellLayer::Parameters &division, bool *stop_after_layer)
{
  // the defaults: the layer's are the measured values; the shell's band and mesh smoothing are those of the
  // regression cases (the shell's own defaults mean "off")
  layer    = ShellLayer::Parameters();
  division = DivideShellLayer::Parameters();
  layer.shell.bandLo     = 0.5;
  layer.shell.bandHi     = 2.0;
  layer.shell.meshSmooth = 5;
  bool stop = false;
  if (stop_after_layer) *stop_after_layer = stop;
  QString buffer = GuiMainWindow::pointer()->getXmlSection("engrid/shelllayer/settings");
  if (buffer.trimmed().isEmpty()) {
    return false;
  }
  // "v1", then one "key value" per line; unknown keys are ignored, missing keys keep the fallback
  QMap<QString, QString> kv;
  foreach (QString line, buffer.split("\n")) {
    line = line.trimmed();
    int sep = line.indexOf(' ');
    if (sep > 0) {
      kv[line.left(sep)] = line.mid(sep + 1).trimmed();
    }
  }
  auto d = [&](const char *key, double &v)  { if (kv.contains(key)) v = kv[key].toDouble(); };
  auto n = [&](const char *key, int &v)     { if (kv.contains(key)) v = kv[key].toInt(); };
  auto b = [&](const char *key, bool &v)    { if (kv.contains(key)) v = (kv[key] == "1" || kv[key] == "true"); };
  auto t = [&](const char *key, QString &v) { if (kv.contains(key)) v = kv[key]; };
  d("voxel", layer.shell.voxel);           d("band_lo", layer.shell.bandLo);         d("band_hi", layer.shell.bandHi);
  n("smooth", layer.shell.smooth);         d("adaptivity", layer.shell.adaptivity);  d("max_slope", layer.shell.maxSlope);
  n("mesh_smooth", layer.shell.meshSmooth); d("mesh_relax", layer.shell.meshRelax);  b("exact_distance", layer.shell.exactSnap);
  t("shell_patch", layer.shellName);
  n("vector_relax", layer.vectorRelax);   d("vector_margin", layer.vectorMargin);  d("vector_floor", layer.vectorFloor);
  n("top_smooth", layer.topSmooth);        n("top_rings", layer.topRings);           n("top_passes", layer.topPasses);
  d("top_min_angle", layer.topMinAngle);   d("top_pyramid", layer.topPyramidMin);    d("top_knife_angle", layer.topKnifeAngle);
  d("vector_knife_angle", layer.vectorKnifeAngle);
  d("ray_limit", layer.rayLimit);          d("area_ratio", layer.maxAreaRatio);      d("max_angle", layer.maxAngle);      d("height_ratio", layer.minHeightRatio);
  d("gap_fraction", layer.gapFraction);    d("gap_angle", layer.gapMeetingAngle);   d("split_margin", layer.splitMargin);
  b("keep_failed", layer.keepFailed);
  // the division: the recipe's keys; a case saved before the recipe (h0, ratio) is read as y0 = h0, s = ratio
  if (kv.contains("h0") && !kv.contains("y0"))    division.y0 = kv["h0"].toDouble();
  if (kv.contains("ratio") && !kv.contains("s"))  division.s  = kv["ratio"].toDouble();
  d("y0", division.y0);                    d("s", division.s);                       n("n", division.N);
  b("dual_spacing", division.dualSpacing); d("last_layer", division.lastLayer);       n("max_layers", division.maxLayers);
  d("max_height", division.maxHeight);
  b("stop_after_layer", stop);
  if (stop_after_layer) *stop_after_layer = stop;
  return true;
}

void VolumeMesher::writeShellSettings(const ShellLayer::Parameters &layer, const DivideShellLayer::Parameters &division, bool stop_after_layer)
{
  QString buffer;
  QTextStream out(&buffer, QIODevice::WriteOnly);
  out.setRealNumberPrecision(12);
  out << "v1\n";
  out << "voxel " << layer.shell.voxel << "\n" << "band_lo " << layer.shell.bandLo << "\n" << "band_hi " << layer.shell.bandHi << "\n";
  out << "smooth " << layer.shell.smooth << "\n" << "adaptivity " << layer.shell.adaptivity << "\n" << "max_slope " << layer.shell.maxSlope << "\n";
  out << "mesh_smooth " << layer.shell.meshSmooth << "\n" << "mesh_relax " << layer.shell.meshRelax << "\n" << "exact_distance " << int(layer.shell.exactSnap) << "\n";
  out << "shell_patch " << layer.shellName << "\n";
  out << "vector_relax " << layer.vectorRelax << "\n" << "vector_margin " << layer.vectorMargin << "\n" << "vector_floor " << layer.vectorFloor << "\n";
  out << "top_smooth " << layer.topSmooth << "\n" << "top_rings " << layer.topRings << "\n" << "top_passes " << layer.topPasses << "\n";
  out << "top_min_angle " << layer.topMinAngle << "\n" << "top_pyramid " << layer.topPyramidMin << "\n" << "top_knife_angle " << layer.topKnifeAngle << "\n";
  out << "vector_knife_angle " << layer.vectorKnifeAngle << "\n";
  out << "ray_limit " << layer.rayLimit << "\n" << "area_ratio " << layer.maxAreaRatio << "\n" << "max_angle " << layer.maxAngle << "\n" << "height_ratio " << layer.minHeightRatio << "\n";
  out << "gap_fraction " << layer.gapFraction << "\n" << "gap_angle " << layer.gapMeetingAngle << "\n" << "split_margin " << layer.splitMargin << "\n";
  out << "keep_failed " << int(layer.keepFailed) << "\n";
  out << "y0 " << division.y0 << "\n" << "s " << division.s << "\n" << "n " << division.N << "\n" << "dual_spacing " << int(division.dualSpacing) << "\n";
  out << "last_layer " << division.lastLayer << "\n" << "max_layers " << division.maxLayers << "\n" << "max_height " << division.maxHeight << "\n";
  out << "stop_after_layer " << int(stop_after_layer) << "\n";
  GuiMainWindow::pointer()->setXmlSection("engrid/shelllayer/settings", buffer);
}

QSet<int> VolumeMesher::wallCodes()
{
  // the codes ticked on the boundary layer tab: "v2 N (code state)*" or the old "N state*" in the order of all codes
  QSet<int> codes;
  QString buffer = GuiMainWindow::pointer()->getXmlSection("engrid/blayer/settings").replace("\n", " ");
  QTextStream in(&buffer, QIODevice::ReadOnly);
  QString first;
  in >> first;
  if (first == "v2") {
    int num_bcs;
    in >> num_bcs;
    for (int i = 0; i < num_bcs; ++i) {
      int code, state;
      in >> code >> state;
      if (state) {
        codes.insert(code);
      }
    }
  } else {
    int num_bcs = first.toInt();
    QVector<int> all;
    GuiMainWindow::pointer()->getAllBoundaryCodes(all);
    for (int i = 0; i < num_bcs; ++i) {
      int state;
      in >> state;
      if (state && i < all.size()) {
        codes.insert(all[i]);
      }
    }
  }
  return codes;
}

void VolumeMesher::layerFields(const QSet<int> &wall, const DivideShellLayer::Parameters &division, QString &report)
{
  // the spacing per wall node from the layer rules (boundary layer tab, the grammar of the surface rules): y0, s, N,
  // the last-layer fraction and the ceiling per patch, the tab's fields where no rule sets them (LayerRules). The
  // layer height per node is where the recipe's cell size reaches last_layer x the desired surface edge length (the
  // isotropic top of the stack), at most max_height x that length; the shell takes it as its height field and caps
  // it in gaps. y0, s and N go to the division as point fields.
  QTextStream out(&report, QIODevice::WriteOnly);
  QList<LayerRules::Rule> rules;
  {
    QString error;
    if (!LayerRules::parse(GuiMainWindow::pointer()->getXmlSection("engrid/shelllayer/rules"), LayerRules::boundaryNames(), rules, error)) {
      EG_ERR_RETURN("layer rules: " + error);
    }
  }
  const vtkIdType n_nodes = m_Grid->GetNumberOfPoints();
  vtkSmartPointer<vtkDoubleArray> y0_field = vtkSmartPointer<vtkDoubleArray>::New();
  vtkSmartPointer<vtkDoubleArray> s_field  = vtkSmartPointer<vtkDoubleArray>::New();
  vtkSmartPointer<vtkIntArray>    n_field  = vtkSmartPointer<vtkIntArray>::New();
  vtkSmartPointer<vtkDoubleArray> h_field  = vtkSmartPointer<vtkDoubleArray>::New();
  y0_field->SetName("layer_y0");
  s_field->SetName("layer_s");
  n_field->SetName("layer_n");
  h_field->SetName("layer_height");
  y0_field->SetNumberOfValues(n_nodes);
  s_field->SetNumberOfValues(n_nodes);
  n_field->SetNumberOfValues(n_nodes);
  h_field->SetNumberOfValues(n_nodes);
  MeshPartition part(m_Grid, true);
  QVector<int> matched(rules.size(), 0);
  double y0_min = division.y0, y0_max = division.y0, s_min = division.s, s_max = division.s, h_min = 0, h_max = 0, ratio_min = 0, ratio_max = 0;
  int n_min = division.N, n_max = division.N, n_wall = 0, n_req_min = 0, n_req_max = 0, n_capped = 0, n_no_length = 0;
  vtkDataArray *density = m_Grid->GetPointData()->GetArray("node_meshdensity_desired");
  if (!density) EG_ERR_RETURN("the surface mesh has no point field node_meshdensity_desired (the layer height is where the recipe's cell size reaches last_layer x the desired edge length)");
  if (division.lastLayer <= 0) EG_ERR_RETURN("the last layer fraction must be positive (mesh parameters, tab boundary layer)");
  for (vtkIdType id_node = 0; id_node < n_nodes; ++id_node) {
    QSet<int> node_bcs;
    bool on_wall = false;
    for (int i = 0; i < part.n2bcGSize(id_node); ++i) {
      int bc = part.n2bcG(id_node, i);
      node_bcs.insert(bc);
      if (wall.contains(bc)) on_wall = true;
    }
    DivideShellLayer::Parameters pn = division;
    if (on_wall) {
      LayerRules::apply(rules, node_bcs, pn, &matched);
    }
    double L = density->GetComponent(id_node, 0);
    int n_req = 0;
    double h;
    if (L > 0) {
      h = DivideShellLayer::heightToSize(pn.y0, pn.s, pn.dualSpacing, pn.lastLayer*L, pn.maxLayers, &n_req);
    } else {
      // no desired edge length at this node (a surface not meshed by the surface mesher): ten layers of the recipe
      n_req = 10;
      h = DivideShellLayer::height(pn.y0, pn.s, n_req + 1, pn.dualSpacing);
      if (on_wall) ++n_no_length;
    }
    if (pn.maxHeight > 0 && L > 0 && h > pn.maxHeight*L) {
      // the ceiling the shell layer can take: the stack ends before the last-layer fraction is reached
      h = pn.maxHeight*L;
      if (on_wall) ++n_capped;
    }
    y0_field->SetValue(id_node, pn.y0);
    s_field->SetValue(id_node, pn.s);
    n_field->SetValue(id_node, pn.N);
    h_field->SetValue(id_node, h);
    if (on_wall) {
      double ratio = L > 0 ? h/L : 0;
      if (n_wall == 0) { y0_min = y0_max = pn.y0; s_min = s_max = pn.s; n_min = n_max = pn.N; h_min = h_max = h; n_req_min = n_req_max = n_req; ratio_min = ratio_max = ratio; }
      y0_min = std::min(y0_min, pn.y0); y0_max = std::max(y0_max, pn.y0);
      s_min  = std::min(s_min, pn.s);   s_max  = std::max(s_max, pn.s);
      n_min  = std::min(n_min, pn.N);   n_max  = std::max(n_max, pn.N);
      h_min  = std::min(h_min, h);      h_max  = std::max(h_max, h);
      n_req_min = std::min(n_req_min, n_req); n_req_max = std::max(n_req_max, n_req);
      ratio_min = std::min(ratio_min, ratio); ratio_max = std::max(ratio_max, ratio);
      ++n_wall;
    }
  }
  m_Grid->GetPointData()->AddArray(y0_field);
  m_Grid->GetPointData()->AddArray(s_field);
  m_Grid->GetPointData()->AddArray(n_field);
  m_Grid->GetPointData()->AddArray(h_field);
  auto count = [](int n) { return n == 0 ? QString("as many layers as the column takes") : QString("N %1 (%2 layers in every column, s re-fitted)").arg(n).arg(n - 1); };
  out << "[volume] layer spacing: y0 " << division.y0 << ", s " << division.s << ", " << count(division.N) << ", "
      << (division.dualSpacing ? "dual spacing (dual cells y0, y0 s, y0 s^2, ..)" : "direct spacing (first layer y0, every next layer x s)")
      << "; the stack ends where its cell size reaches " << division.lastLayer << " x the desired edge length"
      << (division.maxHeight > 0 ? QString(", at most %1 x the edge length").arg(division.maxHeight) : QString(""))
      << (rules.isEmpty() ? "" : "; per patch by the rules:") << "\n";
  for (int r = 0; r < rules.size(); ++r) out << "[volume] layer rule \"" << rules[r].text << "\": " << matched[r] << " wall nodes\n";
  out << "[volume] layer fields on " << n_wall << " wall nodes: layer_y0 " << y0_min << " .. " << y0_max << ", layer_s " << s_min << " .. " << s_max
      << ", layer_n " << (n_min == n_max ? count(n_min) : QString("%1 .. %2 (0 = as many layers as the column takes)").arg(n_min).arg(n_max))
      << ", layer_height " << h_min << " .. " << h_max
      << " = " << ratio_min << " .. " << ratio_max << " x the desired edge length, " << n_req_min << " .. " << n_req_max << " layers by the recipe"
      << (n_capped > 0 ? QString(", %1 nodes held at the ceiling of max_height x the edge length").arg(n_capped) : QString(""))
      << (n_no_length > 0 ? QString("; WARNING: %1 wall nodes have no desired edge length (the surface was not meshed by the surface mesher?) and got ten layers of the recipe").arg(n_no_length) : QString("")) << "\n";
}

void VolumeMesher::createLayer()
{
  for (vtkIdType id_cell = 0; id_cell < m_Grid->GetNumberOfCells(); ++id_cell) {
    if (isVolume(id_cell, m_Grid)) {
      EG_ERR_RETURN("the grid already holds volume cells; the volume mesh starts from the surface mesh");
    }
  }
  if (m_Method == METHOD_SHELL) {
    createShellLayer();
  } else {
    createClassicalLayer(m_Direction);
  }
}

void VolumeMesher::createShellLayer()
{
  if (!VdbOffsetSurface::available()) {
    EG_ERR_RETURN("the level-set shell needs enGrid built with OpenVDB (the batch driver still offers --layer classical)");
  }
  QSet<int> wall = wallCodes();
  if (wall.isEmpty()) {
    EG_ERR_RETURN("no wall patches are selected for the boundary layer (mesh parameters, tab boundary layer)");
  }
  // the one thick prism layer on the offset shell and its division, with the parameters of the boundary layer tab
  ShellLayer::Parameters        p;
  DivideShellLayer::Parameters  division;
  if (!readShellSettings(p, division)) {
    cout << "[volume] the case has no shell layer settings; the defaults are used (the mesh parameters store them with the case)" << endl;
  }
  {
    // the layer thickness per wall node is the recipe's: y0 from the rules, H(y0, s, N) as the shell's height field
    QString report;
    layerFields(wall, division, report);
    cout << qPrintable(report);
    p.shell.variable = true;
    p.shell.offset   = 1.0;
    p.heightArray    = "layer_height";
    p.topName        = "layer_top";   // the outer surface of the layer: the interface the fill is bounded by, named as the classical layer names it
  }
  {
    ShellLayer layer;
    layer.setGrid(m_Grid);
    layer.setBoundaryCodes(wall);
    p.typesOnly = m_TypesOnly;
    layer.setParameters(p);
    layer();
  }
  if (m_TypesOnly) return;   // batch --node-types: the classification only
  // divided into layers along its columns, with the spacing recipe of the boundary layer tab
  {
    DivideShellLayer divide;
    divide.setGrid(m_Grid);
    divide.setParameters(division);
    divide();
  }
  //
  // the layer ends on the patches without a layer: side faces on their planes, their footprint re-triangulated
  // (TerminateShellLayer, 2026-11-03); nothing happens where no such patch touches the layer
  //
  {
    TerminateShellLayer terminate;
    terminate.setGrid(m_Grid);
    terminate.setWallCodes(wall);
    terminate.setTopCode(GuiMainWindow::pointer()->getBC(BoundaryCondition(p.topName, "patch")).getCode());
    FeatureTree *tree = GuiMainWindow::pointer()->getFeatureTree();
    terminate.setFeatureAngle(tree ? tree->featureAngle() : GeometryTools::deg2rad(20.0));
    terminate();
  }
  cout << "[volume] shell layer on the height field " << qPrintable(p.heightArray) << ", top patch '" << qPrintable(p.topName) << "'" << endl;
  m_InterfaceCode = -1;
  m_PrismaticGrid = NULL;
  if (m_CreateTets) {
    int top_code   = GuiMainWindow::pointer()->getBC(BoundaryCondition(p.topName, "patch")).getCode();
    int shell_code = p.shellName.isEmpty() ? -1 : GuiMainWindow::pointer()->getBC(BoundaryCondition(p.shellName, "patch")).getCode();
    splitLayerFromGrid(wall, top_code, shell_code);
  }
}

void VolumeMesher::splitLayerFromGrid(const QSet<int> &wall_codes, int top_code, int shell_code)
{
  // the prisms and the wall faces go aside; the grid keeps the layer top (the interface) and the rest of
  // the surface, which is what TetGen fills; a shell patch, if the layer added one, is dropped (it would
  // be a closed surface inside the volume)
  EG_VTKDCC(vtkIntArray, cell_code, m_Grid, "cell_code");
  vtkDataArray *rim = m_Grid->GetCellData()->GetArray("cell_layer_rim");   // the side faces of the termination: boundary faces of the prisms, not of the fill
  QVector<vtkIdType> prism_cells, fill_cells;
  int num_shell = 0, num_rim = 0;
  for (vtkIdType id_cell = 0; id_cell < m_Grid->GetNumberOfCells(); ++id_cell) {
    if (isVolume(id_cell, m_Grid)) {
      prism_cells.append(id_cell);
    } else {
      int bc = cell_code->GetValue(id_cell);
      if (rim && rim->GetComponent(id_cell, 0) > 0) {
        prism_cells.append(id_cell);
        ++num_rim;
      } else if (wall_codes.contains(bc)) {
        prism_cells.append(id_cell);
      } else if (bc == shell_code) {
        ++num_shell;
      } else {
        fill_cells.append(id_cell);
      }
    }
  }
  m_PrismaticGrid = vtkSmartPointer<vtkUnstructuredGrid>::New();
  makeCopy(m_Grid, m_PrismaticGrid, prism_cells);
  EG_VTKSP(vtkUnstructuredGrid, fill);
  makeCopy(m_Grid, fill, fill_cells);
  makeCopy(fill, m_Grid);
  m_InterfaceCode = top_code;
  GuiMainWindow::pointer()->updateBoundaryCodes(true);
  cout << "[volume] prism layer kept aside: " << m_PrismaticGrid->GetNumberOfCells() << " cells (prisms and wall faces"
       << (num_rim > 0 ? qPrintable(QString(" and %1 side faces of the termination").arg(num_rim)) : "") << "); "
       << fill_cells.size() << " faces to fill against; interface patch code " << top_code;
  if (num_shell > 0) {
    cout << "; " << num_shell << " faces of the shell patch dropped";
  }
  cout << endl;
}

void VolumeMesher::createClassicalLayer(Direction direction)
{
  CreateBoundaryLayer blayer;
  blayer.setGrid(m_Grid);
  if (direction == DIRECTION_AUTO) {
    blayer.setMarchingDirection(CreateBoundaryLayer::MARCH_AUTO);
  } else {
    // the convention of the former layer dialog: "march in A/green direction" reversed the faces
    blayer.setReverseBoundaryFaces(direction == DIRECTION_A);
  }
  blayer.setForcePrimalLayer(true);
  blayer.setKeepFarfield(m_CreateTets);
  blayer();
  m_InterfaceCode = -1;
  m_PrismaticGrid = NULL;
  if (m_CreateTets) {
    m_InterfaceCode = blayer.getInterfaceCode();
    m_PrismaticGrid = vtkSmartPointer<vtkUnstructuredGrid>::New();
    makeCopy(blayer.getPrismaticGrid(), m_PrismaticGrid);
    cout << "[volume] layer direction " << qPrintable(directionName(direction)) << "; prism layer kept aside: "
         << m_PrismaticGrid->GetNumberOfCells() << " cells; interface patch code " << m_InterfaceCode << endl;
  }
}

void VolumeMesher::createTets()
{
  GuiMainWindow *mw = GuiMainWindow::pointer();

  // TetGen takes a closed triangulated surface
  for (vtkIdType id_cell = 0; id_cell < m_Grid->GetNumberOfCells(); ++id_cell) {
    if (m_Grid->GetCellType(id_cell) != VTK_TRIANGLE) {
      EG_ERR_RETURN("the surface handed to TetGen must consist of triangles only (a prism layer already in the grid cannot be filled; start from the surface mesh)");
    }
  }

  QElapsedTimer step_timer;
  step_timer.start();
  auto step = [&](const char *name) {
    cout << "[volume] step '" << name << "': " << step_timer.restart() << " ms" << endl;
  };

  // the whole grid is the one volume
  mw->createDefaultVol();
  QList<VolumeDefinition> vols = mw->getAllVols();
  if (vols.size() != 1) {
    EG_ERR_RETURN(QString("expected exactly one volume definition, found %1").arg(vols.size()));
  }
  VolumeDefinition V = vols.first();
  {
    MeshPartition volume(V.getName());
    volume.setVolumeOrientation();
  }
  step("volume definition and orientation");

  CreateVolumeMesh mesh_volume;
  mesh_volume.setGrid(m_Grid);
  mesh_volume.setMaxNumPasses(m_TetPasses);
  mesh_volume.setRefineInPlace(m_TetRefineInPlace);
  mesh_volume.setRefineQuality(m_TetRefineQuality);
  mesh_volume();
  step("TetGen (all passes incl. read-back)");
  {
    EG_VTKDCC(vtkIntArray, cell_code, m_Grid, "cell_code");
    for (vtkIdType id_cell = 0; id_cell < m_Grid->GetNumberOfCells(); ++id_cell) {
      if (isVolume(id_cell, m_Grid)) {
        cell_code->SetValue(id_cell, V.getVC());
      }
    }
  }
  mw->updateBoundaryCodes(true);
  step("volume codes and boundary codes");
  resetOrientation(m_Grid);
  step("reset orientation");
  createIndices(m_Grid);
  step("indices");

  if (m_PrismaticGrid && m_InterfaceCode >= 0) {
    // put the prism layer back and open the interface between prisms and tets
    mergePrismLayer();
    step("merge of the prism layer");
    mw->updateBoundaryCodes(true);
    resetOrientation(m_Grid);
    createIndices(m_Grid);
    step("boundary codes, orientation and indices after the merge");
  }
}

void VolumeMesher::mergePrismLayer()
{
  vtkUnstructuredGrid *grid = m_Grid;
  // The layer top nodes exist in both grids with bit-identical coordinates (both were extracted from the same
  // surface), so an exact coordinate hash maps them; so do the nodes the termination shares between the layer and
  // the fill (the tops of the rim columns, and the columns themselves where two unlayered planes meet), which lie
  // on other boundary faces of the fill -- every boundary node of the fill is in the hash, and every interface node
  // must be matched. Everything else of the prism grid is appended. The interface triangles of the tet grid are
  // left out, which opens the interface.
  EG_VTKDCC(vtkIntArray, cell_code, grid, "cell_code");
  QVector<vtkIdType> interface_cells;
  getSurfaceCells(m_InterfaceCode, interface_cells, grid);
  if (interface_cells.size() == 0) {
    EG_ERR_RETURN("no interface faces found between the prism layer and the tetrahedral fill");
  }
  struct key_t { double x[3]; bool operator==(const key_t &k) const { return x[0]==k.x[0] && x[1]==k.x[1] && x[2]==k.x[2]; } };
  struct hash_t { size_t operator()(const key_t &k) const { size_t h = 0; for (int i = 0; i < 3; ++i) { uint64_t b; memcpy(&b, &k.x[i], 8); h ^= std::hash<uint64_t>()(b) + 0x9e3779b9 + (h << 6) + (h >> 2); } return h; } };
  vtkIdType N_tet_nodes = grid->GetNumberOfPoints();
  std::unordered_map<key_t, vtkIdType, hash_t> boundary_node;
  QVector<char> is_interface(N_tet_nodes, 0);
  vtkIdType num_interface = 0;
  for (vtkIdType id_cell = 0; id_cell < grid->GetNumberOfCells(); ++id_cell) {
    if (!isSurface(id_cell, grid)) continue;
    bool interface = (cell_code->GetValue(id_cell) == m_InterfaceCode);
    EG_GET_CELL(id_cell, grid);
    for (int i = 0; i < num_pts; ++i) {
      key_t k;
      grid->GetPoint(pts[i], k.x);
      boundary_node[k] = pts[i];
      if (interface && !is_interface[pts[i]]) {
        is_interface[pts[i]] = 1;
        ++num_interface;
      }
    }
  }
  vtkIdType N_prism_nodes = m_PrismaticGrid->GetNumberOfPoints();
  QVector<vtkIdType> node_map(N_prism_nodes, -1);
  vtkIdType num_new_nodes = 0, num_shared = 0, num_shared_interface = 0;
  for (vtkIdType id_node = 0; id_node < N_prism_nodes; ++id_node) {
    key_t k;
    m_PrismaticGrid->GetPoint(id_node, k.x);
    std::unordered_map<key_t, vtkIdType, hash_t>::const_iterator it = boundary_node.find(k);
    if (it != boundary_node.end()) {
      node_map[id_node] = it->second;
      ++num_shared;
      if (is_interface[it->second]) ++num_shared_interface;
    } else {
      node_map[id_node] = N_tet_nodes + num_new_nodes;
      ++num_new_nodes;
    }
  }
  if (num_shared_interface != num_interface) {
    EG_ERR_RETURN(QString("prism layer merge: %1 interface nodes in the tet grid, %2 matched by the prism grid").arg(num_interface).arg(num_shared_interface));
  }
  EG_VTKSP(vtkUnstructuredGrid, new_grid);
  allocateGrid(new_grid, grid->GetNumberOfCells() - interface_cells.size() + m_PrismaticGrid->GetNumberOfCells(), N_tet_nodes + num_new_nodes);
  for (vtkIdType id_node = 0; id_node < N_tet_nodes; ++id_node) {
    vec3_t x;
    grid->GetPoint(id_node, x.data());
    new_grid->GetPoints()->SetPoint(id_node, x.data());
    copyNodeData(grid, id_node, new_grid, id_node);
  }
  for (vtkIdType id_node = 0; id_node < N_prism_nodes; ++id_node) {
    if (node_map[id_node] >= N_tet_nodes) {
      vec3_t x;
      m_PrismaticGrid->GetPoint(id_node, x.data());
      new_grid->GetPoints()->SetPoint(node_map[id_node], x.data());
      copyNodeData(m_PrismaticGrid, id_node, new_grid, node_map[id_node]);
    }
  }
  for (vtkIdType id_cell = 0; id_cell < grid->GetNumberOfCells(); ++id_cell) {
    if (isSurface(id_cell, grid) && cell_code->GetValue(id_cell) == m_InterfaceCode) {
      continue;
    }
    EG_GET_CELL(id_cell, grid);
    QVector<vtkIdType> new_pts(num_pts);
    for (int i = 0; i < num_pts; ++i) {
      new_pts[i] = pts[i];
    }
    vtkIdType id_new = new_grid->InsertNextCell(type_cell, num_pts, new_pts.data());
    copyCellData(grid, id_cell, new_grid, id_new);
  }
  for (vtkIdType id_cell = 0; id_cell < m_PrismaticGrid->GetNumberOfCells(); ++id_cell) {
    EG_GET_CELL(id_cell, m_PrismaticGrid);
    QVector<vtkIdType> new_pts(num_pts);
    for (int i = 0; i < num_pts; ++i) {
      new_pts[i] = node_map[pts[i]];
    }
    vtkIdType id_new = new_grid->InsertNextCell(type_cell, num_pts, new_pts.data());
    copyCellData(m_PrismaticGrid, id_cell, new_grid, id_new);
  }
  makeCopy(new_grid, grid);
  cout << "[volume] prism layer merged: " << num_shared_interface << " interface nodes shared"
       << (num_shared > num_shared_interface ? qPrintable(QString(" (and %1 nodes of the termination on other patches)").arg(num_shared - num_shared_interface)) : "")
       << ", " << num_new_nodes << " layer nodes added, " << interface_cells.size() << " interface faces left out" << endl;
  m_PrismaticGrid = NULL;
  m_InterfaceCode = -1;
}

void VolumeMesher::operate()
{
  // the GUI's "Create volume mesh": the case says whether to stop after the prism layer (the batch driver runs
  // the two stages itself and ignores the flag)
  {
    ShellLayer::Parameters       p;
    DivideShellLayer::Parameters division;
    bool                         stop_after_layer = false;
    readShellSettings(p, division, &stop_after_layer);
    if (stop_after_layer) {
      cout << "[volume] stop after the prism layer (mesh parameters, tab boundary layer): no tetrahedral fill" << endl;
      m_CreateTets = false;
    }
  }
  if (m_CreateLayer) {
    createLayer();
  }
  if (m_CreateTets) {
    createTets();
  }
}
