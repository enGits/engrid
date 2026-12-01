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
// OpenVDB first: its headers do not survive the macros of the Qt and VTK headers (as in vdboffsetsurface.cpp)
#ifdef ENGRID_USE_OPENVDB
#include <openvdb/openvdb.h>
#include <openvdb/tools/MeshToVolume.h>
#include <openvdb/tools/VolumeToMesh.h>
#endif

#include "guiedgelengthsourcegeometry.h"
#include "guimainwindow.h"

#include <vtkSTLReader.h>
#include <vtkPLYReader.h>
#include <vtkOBJReader.h>
#include <vtkXMLPolyDataReader.h>
#include <vtkPolyDataReader.h>
#include <vtkTriangleFilter.h>
#include <vtkCleanPolyData.h>
#include <vtkCellArray.h>

#include <QFileInfo>
#include <QDir>
#include <QFileDialog>
#include <QMessageBox>
#include <QElapsedTimer>

#include <memory>
#include <vector>
#include <utility>
#include <algorithm>
#include <cmath>
#include <iostream>


struct GuiEdgeLengthSourceGeometry::Impl
{
  vtkSmartPointer<vtkPolyData> surface;       ///< triangles with merged points
  QString                      loaded_from;   ///< the absolute file name the surface was read from
  double                       bbox[6];       ///< of the surface
  double                       voxel;         ///< the level set's voxel; 0 = no level set yet
  int                          half_width;    ///< the band of the level set in voxels (wide enough for the source's offset)
  double                       display_offset;///< the offset of the surface in "display" (volumeToMesh of the level set)
  vtkSmartPointer<vtkPolyData> display;
  long                         num_triangles;
  double                       seconds_read;  ///< reading, merging and checking the surface
#ifdef ENGRID_USE_OPENVDB
  openvdb::FloatGrid::Ptr                            grid;
  std::unique_ptr<openvdb::FloatGrid::ConstAccessor> acc;
#endif
  Impl() : voxel(0), half_width(0), display_offset(0), num_triangles(0), seconds_read(0) { for (int i = 0; i < 6; ++i) bbox[i] = 0; }
};

namespace {

  /// the loaded surfaces and level sets, shared by every source object of the same file and voxel: the operations
  /// create their source objects anew on every read of engrid/sources (the mesher once per iteration), and a level
  /// set of a large surface costs seconds
  QHash<QString, QSharedPointer<GuiEdgeLengthSourceGeometry::Impl> >& implCache()
  {
    static QHash<QString, QSharedPointer<GuiEdgeLengthSourceGeometry::Impl> > cache;
    return cache;
  }

  QString cacheKey(const QString &file, double voxel, int half_width)
  {
    QFileInfo info(file);
    return file + "|" + QString::number(info.lastModified().toMSecsSinceEpoch()) + "|" + QString::number(info.size()) + "|" + QString::number(voxel) + "|" + QString::number(half_width);
  }

}

GuiEdgeLengthSourceGeometry::GuiEdgeLengthSourceGeometry()
{
  m_FileName = "";
  m_Length   = 1;
  m_Voxel    = 0;
  m_Offset   = 0;
}

int GuiEdgeLengthSourceGeometry::halfWidth(double voxel) const
{
  // the band holds the signed distance up to half_width voxels and the background beyond it; the inside test
  // compares with the offset, so the band must reach past it on both sides (one voxel for the cell-centred lookup)
  return std::max(3, int(std::ceil(std::fabs(m_Offset)/voxel)) + 2);
}

QString GuiEdgeLengthSourceGeometry::write()
{
  QString txt = "geometry: " + name() + "; " + m_FileName + "; ";
  QString num;
  num.setNum(m_Length); txt += num + "; ";
  num.setNum(m_Voxel);  txt += num + "; ";
  num.setNum(m_Offset); txt += num + "; ";
  return txt;
}

bool GuiEdgeLengthSourceGeometry::read(QString txt)
{
  int colon = txt.indexOf(":");   // the file name may hold a colon itself: split at the first one only
  if (colon < 0) {
    return false;
  }
  if (txt.left(colon).trimmed() != "geometry") {
    return false;
  }
  QStringList words = txt.mid(colon + 1).split(";");
  if (words.size() < 4) {
    return false;
  }
  m_Name     = words[0].trimmed();
  m_FileName = words[1].trimmed();
  m_Length   = words[2].trimmed().toDouble();
  m_Voxel    = words[3].trimmed().toDouble();
  m_Offset   = 0;   // older lines have four fields
  if (words.size() > 4 && !words[4].trimmed().isEmpty()) {
    m_Offset = words[4].trimmed().toDouble();
  }
  m_Impl.clear();
  return true;
}

QString GuiEdgeLengthSourceGeometry::caseDirectory()
{
  QString file = GuiMainWindow::pointer()->getFilename();
  if (!file.isEmpty()) {
    QFileInfo info(file);
    if (info.dir().exists()) {
      return info.dir().absolutePath();
    }
  }
  QString cwd = GuiMainWindow::getCwd();
  if (!cwd.isEmpty() && QDir(cwd).exists()) {
    return QDir(cwd).absolutePath();
  }
  return QDir::current().absolutePath();
}

QString GuiEdgeLengthSourceGeometry::absoluteFileName() const
{
  QFileInfo info(m_FileName);
  if (info.isAbsolute()) {
    return info.absoluteFilePath();
  }
  // the case directory first (the GUI), then the directory of the settings file of a batch run, then where enGrid runs
  QStringList dirs;
  dirs << caseDirectory() << GuiMainWindow::pointer()->settingsDirectory() << QDir::current().absolutePath();
  foreach (QString dir, dirs) {
    if (dir.isEmpty()) {
      continue;
    }
    QFileInfo candidate(QDir(dir), m_FileName);
    if (candidate.exists()) {
      return candidate.absoluteFilePath();
    }
  }
  return QFileInfo(QDir(caseDirectory()), m_FileName).absoluteFilePath();   // does not exist: the message names this one
}

bool GuiEdgeLengthSourceGeometry::loadSurface(QString &message)
{
  QString file  = absoluteFileName();
  double  voxel = m_Voxel > 0 ? m_Voxel : 0.5*m_Length;
  QString key   = cacheKey(file, voxel, halfWidth(voxel));
  if (m_Impl && m_Impl->surface && m_Impl->loaded_from == file && m_Impl->voxel == voxel && m_Impl->half_width == halfWidth(voxel)) {
    return true;
  }
  if (implCache().contains(key)) {
    m_Impl = implCache()[key];
    return true;
  }
  QElapsedTimer timer;
  timer.start();
  QFileInfo info(file);
  if (!info.exists()) {
    message = "geometry source \"" + name() + "\": the file " + file + " does not exist";
    return false;
  }
  QString ext = info.suffix().toLower();
  vtkSmartPointer<vtkPolyData> raw;
  if (ext == "stl") {
    vtkSmartPointer<vtkSTLReader> reader = vtkSmartPointer<vtkSTLReader>::New();
    reader->SetFileName(qPrintable(file)); reader->Update(); raw = reader->GetOutput();
  } else if (ext == "ply") {
    vtkSmartPointer<vtkPLYReader> reader = vtkSmartPointer<vtkPLYReader>::New();
    reader->SetFileName(qPrintable(file)); reader->Update(); raw = reader->GetOutput();
  } else if (ext == "obj") {
    vtkSmartPointer<vtkOBJReader> reader = vtkSmartPointer<vtkOBJReader>::New();
    reader->SetFileName(qPrintable(file)); reader->Update(); raw = reader->GetOutput();
  } else if (ext == "vtp") {
    vtkSmartPointer<vtkXMLPolyDataReader> reader = vtkSmartPointer<vtkXMLPolyDataReader>::New();
    reader->SetFileName(qPrintable(file)); reader->Update(); raw = reader->GetOutput();
  } else if (ext == "vtk") {
    vtkSmartPointer<vtkPolyDataReader> reader = vtkSmartPointer<vtkPolyDataReader>::New();
    reader->SetFileName(qPrintable(file)); reader->Update(); raw = reader->GetOutput();
  } else {
    message = "geometry source \"" + name() + "\": " + file + " -- the format is not known (STL, PLY, OBJ, VTP or VTK polydata)";
    return false;
  }
  if (!raw || raw->GetNumberOfPolys() == 0) {
    message = "geometry source \"" + name() + "\": " + file + " holds no polygons";
    return false;
  }
  //
  // triangles with merged points: an STL repeats every vertex per facet, and the closedness is judged on the edges
  //
  vtkSmartPointer<vtkTriangleFilter> triangles = vtkSmartPointer<vtkTriangleFilter>::New();
  triangles->SetInputData(raw);
  triangles->PassLinesOff();
  triangles->PassVertsOff();
  vtkSmartPointer<vtkCleanPolyData> clean = vtkSmartPointer<vtkCleanPolyData>::New();
  clean->SetInputConnection(triangles->GetOutputPort());
  clean->PointMergingOn();
  clean->SetTolerance(0.0);
  clean->Update();
  vtkSmartPointer<vtkPolyData> surface = vtkSmartPointer<vtkPolyData>::New();
  surface->DeepCopy(clean->GetOutput());
  // the edges sorted, then counted in runs: a QHash on the node pair took 3.9 s for the 300k edges of a 100k-triangle
  // sphere (measured 2026-10-22), the sort takes milliseconds
  std::vector<std::pair<vtkIdType,vtkIdType> > edges;
  vtkCellArray *polys = surface->GetPolys();
  vtkIdType npts;
  const vtkIdType *pts;
  long num_triangles = 0;
  polys->InitTraversal();
  while (polys->GetNextCell(npts, pts)) {
    if (npts != 3) {
      continue;
    }
    ++num_triangles;
    for (int i = 0; i < 3; ++i) {
      vtkIdType a = pts[i], b = pts[(i + 1) % 3];
      edges.push_back(std::make_pair(std::min(a, b), std::max(a, b)));
    }
  }
  std::sort(edges.begin(), edges.end());
  long num_edges = 0, num_open = 0, num_nonmanifold = 0;
  for (size_t i = 0; i < edges.size(); ) {
    size_t j = i;
    while (j < edges.size() && edges[j] == edges[i]) ++j;
    ++num_edges;
    if (j - i == 1) ++num_open;
    if (j - i > 2)  ++num_nonmanifold;
    i = j;
  }
  if (num_triangles == 0) {
    message = "geometry source \"" + name() + "\": " + file + " holds no triangles";
    return false;
  }
  if (num_open > 0) {
    message = QString("geometry source \"%1\": the surface %2 is not closed (%3 of %4 edges belong to one triangle only); inside is undefined")
              .arg(name()).arg(file).arg(num_open).arg(num_edges);
    return false;
  }
  if (num_nonmanifold > 0) {
    cout << "warning: geometry source \"" << qPrintable(name()) << "\": " << num_nonmanifold << " edge(s) of " << qPrintable(file)
         << " belong to more than two triangles (the surface touches itself)" << endl;
  }
  QSharedPointer<Impl> impl(new Impl);
  impl->surface       = surface;
  impl->loaded_from   = file;
  impl->num_triangles = num_triangles;
  impl->voxel         = 0;
  impl->seconds_read  = timer.elapsed()/1000.0;
  surface->GetBounds(impl->bbox);
  if (implCache().size() >= 8) {
    implCache().clear();
  }
  implCache()[key] = impl;
  m_Impl = impl;
  return true;
}

bool GuiEdgeLengthSourceGeometry::buildLevelSet(QString &message)
{
#ifdef ENGRID_USE_OPENVDB
  double voxel = m_Voxel > 0 ? m_Voxel : 0.5*m_Length;
  if (voxel <= 0) {
    message = "geometry source \"" + name() + "\": the edge length (and the voxel) must be positive";
    return false;
  }
  int half_width = halfWidth(voxel);
  if (m_Impl->grid && m_Impl->voxel == voxel && m_Impl->half_width == half_width) {
    return true;
  }
  QElapsedTimer timer;
  timer.start();
  openvdb::initialize();
  std::vector<openvdb::Vec3s> points;
  std::vector<openvdb::Vec3I> tris;
  vtkPolyData *surface = m_Impl->surface;
  points.reserve(surface->GetNumberOfPoints());
  for (vtkIdType i = 0; i < surface->GetNumberOfPoints(); ++i) {
    double x[3];
    surface->GetPoint(i, x);
    points.push_back(openvdb::Vec3s(float(x[0]), float(x[1]), float(x[2])));
  }
  vtkCellArray *polys = surface->GetPolys();
  vtkIdType npts;
  const vtkIdType *pts;
  polys->InitTraversal();
  while (polys->GetNextCell(npts, pts)) {
    if (npts == 3) {
      tris.push_back(openvdb::Vec3I(unsigned(pts[0]), unsigned(pts[1]), unsigned(pts[2])));
    }
  }
  //
  // a narrow band of three voxels is all the inside test needs without an offset: the sign flood fill marks
  // everything inside the band's inner side with the negative background, and every lookup is one accessor call;
  // with an offset the band is as wide as the offset needs (halfWidth)
  //
  openvdb::math::Transform::Ptr xform = openvdb::math::Transform::createLinearTransform(voxel);
  m_Impl->grid  = openvdb::tools::meshToLevelSet<openvdb::FloatGrid>(*xform, points, tris, float(half_width));
  m_Impl->acc.reset(new openvdb::FloatGrid::ConstAccessor(m_Impl->grid->getConstAccessor()));
  m_Impl->voxel = voxel;
  m_Impl->half_width = half_width;
  m_Impl->display = NULL;
  cout << "geometry source \"" << qPrintable(name()) << "\": " << qPrintable(m_Impl->loaded_from) << ", " << m_Impl->num_triangles
       << " triangles, edge length " << m_Length << " inside, offset " << m_Offset << "; level set at voxel " << voxel
       << " with a band of " << half_width << " voxels: " << m_Impl->grid->activeVoxelCount()
       << " active voxels, " << m_Impl->grid->memUsage()/1048576.0 << " MB, " << timer.elapsed()/1000.0 << " s (reading and checking the surface "
       << m_Impl->seconds_read << " s)" << endl;
  return true;
#else
  message = "geometry source \"" + name() + "\": this enGrid was built without OpenVDB, the inside test needs it";
  return false;
#endif
}

double GuiEdgeLengthSourceGeometry::edgeLength(vec3_t x)
{
#ifdef ENGRID_USE_OPENVDB
  if (!m_Impl || !m_Impl->grid) {
    QString message;
    if (!loadSurface(message) || !buildLevelSet(message)) {
      EG_ERR_RETURN(message);
    }
  }
  const double *b = m_Impl->bbox;
  double        m = std::max(m_Offset, 0.0);   // a positive offset reaches beyond the surface's box
  if (x[0] < b[0] - m || x[0] > b[1] + m || x[1] < b[2] - m || x[1] > b[3] + m || x[2] < b[4] - m || x[2] > b[5] + m) {
    return -1;
  }
  openvdb::Coord ijk = m_Impl->grid->transform().worldToIndexCellCentered(openvdb::Vec3d(x[0], x[1], x[2]));
  if (m_Impl->acc->getValue(ijk) < m_Offset) {   // the signed distance: negative inside
    return m_Length;
  }
  return -1;
#else
  QString message;
  buildLevelSet(message);
  EG_ERR_RETURN(message);
  return -1;
#endif
}

vtkSmartPointer<vtkPolyData> GuiEdgeLengthSourceGeometry::displaySurface()
{
  QString message;
  if (!loadSurface(message)) {
    cout << "warning: " << qPrintable(message) << endl;
    return vtkSmartPointer<vtkPolyData>();
  }
  if (m_Offset == 0) {
    return m_Impl->surface;
  }
#ifdef ENGRID_USE_OPENVDB
  // with an offset the region's boundary is the level set's isosurface at the offset: that is what is shown
  if (!buildLevelSet(message)) {
    cout << "warning: " << qPrintable(message) << endl;
    return m_Impl->surface;
  }
  if (!m_Impl->display || m_Impl->display_offset != m_Offset) {
    std::vector<openvdb::Vec3s> points;
    std::vector<openvdb::Vec4I> quads;
    openvdb::tools::volumeToMesh(*m_Impl->grid, points, quads, m_Offset);
    vtkSmartPointer<vtkPolyData>  poly  = vtkSmartPointer<vtkPolyData>::New();
    vtkSmartPointer<vtkPoints>    pts   = vtkSmartPointer<vtkPoints>::New();
    vtkSmartPointer<vtkCellArray> polys = vtkSmartPointer<vtkCellArray>::New();
    pts->SetNumberOfPoints(points.size());
    for (size_t i = 0; i < points.size(); ++i) {
      pts->SetPoint(i, points[i].x(), points[i].y(), points[i].z());
    }
    for (size_t i = 0; i < quads.size(); ++i) {
      vtkIdType ids[4] = { quads[i][0], quads[i][1], quads[i][2], quads[i][3] };
      polys->InsertNextCell(4, ids);
    }
    poly->SetPoints(pts);
    poly->SetPolys(polys);
    m_Impl->display        = poly;
    m_Impl->display_offset = m_Offset;
  }
  return m_Impl->display;
#else
  return m_Impl->surface;
#endif
}

void GuiEdgeLengthSourceGeometry::setDlgFields()
{
  ui().lineEditName->setText(name());
  ui().lineEditFile->setText(m_FileName);
  QString num;
  num.setNum(m_Length); ui().lineEditEL->setText(num);
  num.setNum(m_Voxel);  ui().lineEditVoxel->setText(num);
  num.setNum(m_Offset); ui().lineEditOffset->setText(num);
  QObject::connect(ui().pushButtonBrowse, &QPushButton::clicked, [this]() { browse(); });
}

void GuiEdgeLengthSourceGeometry::browse()
{
  QString start = caseDirectory();
  QString current = ui().lineEditFile->text().trimmed();
  if (!current.isEmpty()) {
    start = QFileInfo(QDir(caseDirectory()), current).absolutePath();
  }
  QString file = QFileDialog::getOpenFileName(m_Dlg, "geometry of the edge length source", start,
                                              "surfaces (*.stl *.ply *.obj *.vtp *.vtk);;all files (*)");
  if (file.isEmpty()) {
    return;
  }
  // stored relative to the case directory when the file lies below it: the case stays portable
  QString relative = QDir(caseDirectory()).relativeFilePath(file);
  ui().lineEditFile->setText(relative.startsWith("..") ? file : relative);
}

void GuiEdgeLengthSourceGeometry::readDlgFields()
{
  setName(ui().lineEditName->text());
  m_FileName = ui().lineEditFile->text().trimmed();
  m_Length   = ui().lineEditEL->text().toDouble();
  m_Voxel    = ui().lineEditVoxel->text().toDouble();
  m_Offset   = ui().lineEditOffset->text().toDouble();
  m_Impl.clear();
  QString message;
  if (!loadSurface(message)) {
    QMessageBox::warning(m_Dlg, "geometry source", message);   // the values are kept; the mesher stops with the same message
  }
}
