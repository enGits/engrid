//
// This file is part of enGrid.
//
// Copyright 2008-2014 enGits GmbH
//
// enGrid is free software: you can redistribute it and/or modify
// it under the terms of the GNU General Public License as published by
// the Free Software Foundation, either version 3 of the License, or
// (at your option) any later version.
//
// enGrid is distributed in the hope that it will be useful,
// but WITHOUT ANY WARRANTY; without even the implied warranty of
// MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
// GNU General Public License for more details.
//
// You should have received a copy of the GNU General Public License
// along with enGrid. If not, see <http://www.gnu.org/licenses/>.
//
#include "dnmwriter.h"
#include "facemeshgrid.h"
#include "guimainwindow.h"

#include <vtk_hdf5.h>

#include <QFileInfo>
#include <QMessageBox>
#include <QApplication>

#include <algorithm>
#include <iostream>
#include <map>
#include <vector>

namespace {

struct H5
{
  hid_t file;

  explicit H5(const QString &file_name)
  {
    file = H5Fcreate(qPrintable(file_name), H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT);
    if (file < 0) {
      EG_ERR_RETURN("cannot create " + file_name);
    }
  }

  ~H5()
  {
    if (file >= 0) {
      H5Fclose(file);
    }
  }

  /// create the groups of an absolute path ("/mesh/faces/codes/3"), those that exist are kept
  void ensureGroup(const QString &path)
  {
    QStringList parts = path.split('/', Qt::SkipEmptyParts);
    QString current;
    for (const QString &p : parts) {
      current += "/" + p;
      if (H5Lexists(file, qPrintable(current), H5P_DEFAULT) <= 0) {
        hid_t g = H5Gcreate2(file, qPrintable(current), H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
        if (g < 0) {
          EG_ERR_RETURN("cannot create group " + current);
        }
        H5Gclose(g);
      }
    }
  }

  template <typename T>
  void writeDataset(const QString &path, const std::vector<T> &values, hid_t file_type, hid_t mem_type)
  {
    QString parent = path.left(path.lastIndexOf('/'));
    ensureGroup(parent);
    hsize_t dims[1] = { hsize_t(values.size()) };
    hid_t space = H5Screate_simple(1, dims, NULL);
    hid_t ds = H5Dcreate2(file, qPrintable(path), file_type, space, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    if (ds < 0) {
      H5Sclose(space);
      EG_ERR_RETURN("cannot create dataset " + path);
    }
    if (!values.empty()) {
      if (H5Dwrite(ds, mem_type, H5S_ALL, H5S_ALL, H5P_DEFAULT, values.data()) < 0) {
        H5Dclose(ds);
        H5Sclose(space);
        EG_ERR_RETURN("cannot write dataset " + path);
      }
    }
    H5Dclose(ds);
    H5Sclose(space);
  }

  void writeInt(const QString &path, const std::vector<int> &v)      { writeDataset<int>(path, v, H5T_STD_I32LE, H5T_NATIVE_INT); }
  void writeInt8(const QString &path, const std::vector<signed char> &v) { writeDataset<signed char>(path, v, H5T_STD_I8LE, H5T_NATIVE_SCHAR); }
  void writeDouble(const QString &path, const std::vector<double> &v) { writeDataset<double>(path, v, H5T_IEEE_F64LE, H5T_NATIVE_DOUBLE); }

  void writeIntAttribute(const QString &group_path, const QString &name, int value)
  {
    ensureGroup(group_path);
    hid_t g = H5Gopen2(file, qPrintable(group_path), H5P_DEFAULT);
    hid_t space = H5Screate(H5S_SCALAR);
    hid_t attr = H5Acreate2(g, qPrintable(name), H5T_STD_I32LE, space, H5P_DEFAULT, H5P_DEFAULT);
    if (attr < 0 || H5Awrite(attr, H5T_NATIVE_INT, &value) < 0) {
      H5Sclose(space);
      H5Gclose(g);
      EG_ERR_RETURN("cannot write attribute " + group_path + "/" + name);
    }
    H5Aclose(attr);
    H5Sclose(space);
    H5Gclose(g);
  }

  void writeStringAttribute(const QString &group_path, const QString &name, const QString &value)
  {
    ensureGroup(group_path);
    hid_t g = H5Gopen2(file, qPrintable(group_path), H5P_DEFAULT);
    hid_t space = H5Screate(H5S_SCALAR);
    hid_t vlen = H5Tcopy(H5T_C_S1);
    H5Tset_size(vlen, H5T_VARIABLE);
    hid_t attr = H5Acreate2(g, qPrintable(name), vlen, space, H5P_DEFAULT, H5P_DEFAULT);
    QByteArray bytes = value.toUtf8();
    const char *cstr = bytes.constData();
    if (attr < 0 || H5Awrite(attr, vlen, &cstr) < 0) {
      H5Tclose(vlen);
      H5Sclose(space);
      H5Gclose(g);
      EG_ERR_RETURN("cannot write attribute " + group_path + "/" + name);
    }
    H5Aclose(attr);
    H5Tclose(vlen);
    H5Sclose(space);
    H5Gclose(g);
  }
};

} // namespace

DnmWriter::DnmWriter()
{
  EG_TYPENAME;
  setFormat("DrNUM mesh files(*.dnm)");
  setExtension(".dnm");
}

void DnmWriter::writeFaceMesh(const FaceMesh &mesh, const QString &file_name, const QMap<int, QString> &bc_names)
{
  using namespace std;
  const int num_faces = mesh.numFaces();
  const int num_cells = mesh.numCells();
  const int num_nodes = mesh.totalNumNodes();
  //
  // the solver's face order: interior faces first with from < to, sorted by from then to; boundary faces grouped
  // by code, sorted by from within the code. A face whose owner is the larger cell is turned (from/to swapped,
  // the node list reversed) so that the stored winding stays outward from "from".
  //
  vector<int> interior, boundary;
  interior.reserve(num_faces);
  for (int f = 0; f < num_faces; ++f) {
    if (mesh.boundaryCode(f) == 0) {
      if (mesh.neighbour(f) < 0) {
        EG_ERR_RETURN(QString("DNM writer: face %1 has code 0 but no neighbour").arg(f));
      }
      interior.push_back(f);
    } else {
      boundary.push_back(f);
    }
  }
  auto from_of = [&mesh](int f) { return std::min(mesh.owner(f), mesh.neighbour(f)); };
  auto to_of   = [&mesh](int f) { return std::max(mesh.owner(f), mesh.neighbour(f)); };
  std::sort(interior.begin(), interior.end(), [&](int a, int b) {
    if (from_of(a) != from_of(b)) return from_of(a) < from_of(b);
    return to_of(a) < to_of(b);
  });
  std::sort(boundary.begin(), boundary.end(), [&](int a, int b) {
    if (mesh.boundaryCode(a) != mesh.boundaryCode(b)) return mesh.boundaryCode(a) < mesh.boundaryCode(b);
    return mesh.owner(a) < mesh.owner(b);
  });
  const int num_interior = int(interior.size());
  const int num_boundary = int(boundary.size());
  //
  // the datasets
  //
  vector<double> x(num_nodes), y(num_nodes), z(num_nodes);
  for (int i = 0; i < num_nodes; ++i) {
    vec3_t p = mesh.nodeVector(i);
    x[i] = p[0];
    y[i] = p[1];
    z[i] = p[2];
  }
  vector<int> face_nodes;
  vector<int> from(num_faces), to(num_interior), code(num_boundary);
  size_t num_ids = 0;
  for (int f = 0; f < num_faces; ++f) {
    num_ids += 1 + mesh.numNodes(f);
  }
  face_nodes.reserve(num_ids);
  int k = 0;
  for (int f : interior) {
    const int n = mesh.numNodes(f);
    face_nodes.push_back(n);
    if (mesh.owner(f) < mesh.neighbour(f)) {
      for (int j = 0; j < n; ++j) face_nodes.push_back(mesh.nodeIndex(f, j));
    } else {
      for (int j = n - 1; j >= 0; --j) face_nodes.push_back(mesh.nodeIndex(f, j));
    }
    from[k] = from_of(f);
    to[k]   = to_of(f);
    ++k;
  }
  map<int, pair<int, int>> ranges;   // code -> [first, end)
  ranges[0] = make_pair(0, num_interior);
  for (int i = 0; i < num_boundary; ++i) {
    const int f = boundary[i];
    const int n = mesh.numNodes(f);
    face_nodes.push_back(n);
    for (int j = 0; j < n; ++j) face_nodes.push_back(mesh.nodeIndex(f, j));
    from[k] = mesh.owner(f);
    code[i] = mesh.boundaryCode(f);
    map<int, pair<int, int>>::iterator it = ranges.find(code[i]);
    if (it == ranges.end()) {
      ranges[code[i]] = make_pair(k, k + 1);
    } else {
      it->second.second = k + 1;
    }
    ++k;
  }
  vector<int> boundary_codes;
  for (map<int, pair<int, int>>::const_iterator it = ranges.begin(); it != ranges.end(); ++it) {
    if (it->first != 0) {
      boundary_codes.push_back(it->first);
    }
  }
  //
  // the file
  //
  H5 h5(file_name);
  h5.writeDouble("/mesh/nodes/x", x);
  h5.writeDouble("/mesh/nodes/y", y);
  h5.writeDouble("/mesh/nodes/z", z);
  h5.writeInt("/mesh/faces/nodes", face_nodes);
  h5.writeInt("/mesh/faces/from", from);
  h5.writeInt("/mesh/faces/to", to);
  h5.writeInt("/mesh/faces/code", code);
  h5.writeInt("/mesh/faces/boundary_codes", boundary_codes);
  for (map<int, pair<int, int>>::const_iterator it = ranges.begin(); it != ranges.end(); ++it) {
    QString group = QString("/mesh/faces/codes/%1").arg(it->first);
    vector<int> r = { it->second.first, it->second.second };
    h5.writeInt(group + "/ranges", r);
    QString name = "internal";
    if (it->first != 0) {
      name = bc_names.value(it->first, QString("BC_%1").arg(it->first, 4, 10, QChar('0')));
    }
    h5.writeStringAttribute(group, "name", name);
  }
  h5.writeInt8("/mesh/cells/msrk_group", vector<signed char>(num_cells, 0));
  h5.writeInt("/mesh/cells/msrk_group_sizes", vector<int>(1, num_cells));
  h5.writeIntAttribute("/mesh", "num_msrk_groups", 1);
  h5.writeIntAttribute("/mesh", "num_cells", num_cells);
  h5.writeIntAttribute("/mesh", "num_nodes", num_nodes);
  h5.writeIntAttribute("/mesh", "num_faces", num_faces);
  h5.writeIntAttribute("/mesh", "num_boundary_faces", num_boundary);
  //
  cout << "[dnm] " << qPrintable(file_name) << ": " << num_cells << " cells, " << num_faces << " faces (" << num_interior << " interior, "
       << num_boundary << " boundary), " << num_nodes << " nodes; patches:";
  for (int c : boundary_codes) {
    cout << " " << c << "=" << qPrintable(bc_names.value(c, QString("BC_%1").arg(c, 4, 10, QChar('0'))))
         << " (" << ranges[c].second - ranges[c].first << ")";
  }
  cout << endl;
}

void DnmWriter::writeGrid(vtkUnstructuredGrid *grid, const QString &file_name)
{
  GridFaceMesh face_mesh(grid);
  if (face_mesh.numCells() == 0) {
    EG_ERR_RETURN("the grid has no volume cells");
  }
  QMap<int, QString> names;
  for (int f = 0; f < face_mesh.numFaces(); ++f) {
    const int bc = face_mesh.boundaryCode(f);
    if (bc != 0 && !names.contains(bc)) {
      if (bc == face_mesh.unassignedCode() && face_mesh.numUnassignedBoundaryFaces() > 0) {
        names[bc] = "unassigned";
      } else {
        QString name = GuiMainWindow::pointer()->getBC(bc).getName();
        if (name.isEmpty() || name == "unknown") {
          name = QString("BC_%1").arg(bc, 4, 10, QChar('0'));
        }
        names[bc] = name;
      }
    }
  }
  if (face_mesh.numUnassignedBoundaryFaces() > 0) {
    std::cout << "[dnm] WARNING: " << face_mesh.numUnassignedBoundaryFaces() << " boundary faces have no surface cell with a boundary code; they are written as patch "
              << face_mesh.unassignedCode() << " (\"unassigned\")" << std::endl;
  }
  writeFaceMesh(face_mesh, file_name, names);
}

void DnmWriter::operate()
{
  try {
    QFileInfo file_info(GuiMainWindow::pointer()->getFilename());
    readOutputFileName(file_info.completeBaseName() + ".dnm");
    if (isValid()) {
      writeGrid(m_Grid, getFileName());
      QApplication::restoreOverrideCursor();
      QMessageBox::information(NULL, "DrNUM mesh export", "DrNUM mesh written to " + getFileName() + "\n\n(the summary is in the output window)");
      QApplication::setOverrideCursor(QCursor(Qt::WaitCursor));
    }
  } catch (Error err) {
    err.display();
  }
}
