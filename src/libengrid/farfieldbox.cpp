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

#include "farfieldbox.h"
#include "guimainwindow.h"

FarFieldBox::FarFieldBox() : SurfaceOperation()
{
  EG_TYPENAME;
  m_Factor       = 10.0;
  m_Explicit     = false;
  m_Subdivisions = 4;
  m_Name         = "farfield";
  m_Code         = -1;
}

void FarFieldBox::operate()
{
  QVector<vtkIdType> faces;
  getAllSurfaceCells(faces, m_Grid);
  if (faces.isEmpty()) {
    EG_ERR_RETURN("far-field box: there is no surface to put a box around");
  }
  EG_VTKDCC(vtkIntArray, cell_code, m_Grid, "cell_code");

  // the body's bounding box and the next free boundary code
  vec3_t b_min( 1e99,  1e99,  1e99);
  vec3_t b_max(-1e99, -1e99, -1e99);
  int code_max = 0;
  foreach (vtkIdType id_face, faces) {
    code_max = max(code_max, cell_code->GetValue(id_face));
    EG_GET_CELL(id_face, m_Grid);
    for (int i = 0; i < num_pts; ++i) {
      vec3_t x;
      m_Grid->GetPoint(pts[i], x.data());
      for (int d = 0; d < 3; ++d) {
        b_min[d] = min(b_min[d], x[d]);
        b_max[d] = max(b_max[d], x[d]);
      }
    }
  }
  m_Code = code_max + 1;
  if (!m_Explicit) {
    vec3_t centre = 0.5*(b_min + b_max);
    vec3_t extent = b_max - b_min;
    double L = max(extent[0], max(extent[1], extent[2]));
    double h = m_Factor*L;
    m_XMin = centre - vec3_t(h, h, h);
    m_XMax = centre + vec3_t(h, h, h);
  } else {
    for (int d = 0; d < 3; ++d) {
      if (m_XMin[d] >= b_min[d] || m_XMax[d] <= b_max[d]) {
        EG_ERR_RETURN(QString("far-field box: the box (%1 .. %2 in direction %3) does not enclose the body (%4 .. %5)")
                      .arg(m_XMin[d]).arg(m_XMax[d]).arg(d).arg(b_min[d]).arg(b_max[d]));
      }
    }
  }

  // six faces, N x N quads each as two triangles, normals outward; the nodes are not shared between the faces
  // (the reader's merge is behind us) -- the box edges are shared through the PointFinder below
  int N = m_Subdivisions;
  QList<vec3_t> nodes;
  QList<QVector<int> > tris;
  auto add_face = [&](vec3_t o, vec3_t u, vec3_t v) {
    int base = nodes.size();
    for (int i = 0; i <= N; ++i) {
      for (int j = 0; j <= N; ++j) {
        nodes.append(o + (double(i)/N)*u + (double(j)/N)*v);
      }
    }
    for (int i = 0; i < N; ++i) {
      for (int j = 0; j < N; ++j) {
        int p00 = base + i*(N + 1) + j;
        int p01 = p00 + 1;
        int p10 = p00 + (N + 1);
        int p11 = p10 + 1;
        QVector<int> t1(3), t2(3);
        t1[0] = p00; t1[1] = p10; t1[2] = p11;   // u x v is the outward normal of each face below
        t2[0] = p00; t2[1] = p11; t2[2] = p01;
        tris.append(t1);
        tris.append(t2);
      }
    }
  };
  vec3_t ex(1, 0, 0), ey(0, 1, 0), ez(0, 0, 1);
  vec3_t d = m_XMax - m_XMin;
  add_face(m_XMin,                      d[2]*ez, d[1]*ey);   // x min: ez x ey = -ex
  add_face(m_XMin + d[0]*ex,            d[1]*ey, d[2]*ez);   // x max: ey x ez = +ex
  add_face(m_XMin,                      d[0]*ex, d[2]*ez);   // y min: ex x ez = -ey
  add_face(m_XMin + d[1]*ey,            d[2]*ez, d[0]*ex);   // y max: ez x ex = +ey
  add_face(m_XMin,                      d[1]*ey, d[0]*ex);   // z min: ey x ex = -ez
  add_face(m_XMin + d[2]*ez,            d[0]*ex, d[1]*ey);   // z max: ex x ey = +ez

  // merge the box's own duplicate nodes along its edges
  QVector<int> o2n(nodes.size(), -1);
  QList<vec3_t> unique_nodes;
  double tol = 1e-9*d.abs();
  for (int i = 0; i < nodes.size(); ++i) {
    for (int j = 0; j < unique_nodes.size(); ++j) {
      if ((unique_nodes[j] - nodes[i]).abs() < tol) {
        o2n[i] = j;
        break;
      }
    }
    if (o2n[i] < 0) {
      o2n[i] = unique_nodes.size();
      unique_nodes.append(nodes[i]);
    }
  }

  // the new grid: the old one plus the box
  vtkIdType num_old_nodes = m_Grid->GetNumberOfPoints();
  EG_VTKSP(vtkUnstructuredGrid, new_grid);
  allocateGrid(new_grid, m_Grid->GetNumberOfCells() + tris.size(), num_old_nodes + unique_nodes.size());
  makeCopyNoAlloc(m_Grid, new_grid);
  for (int i = 0; i < unique_nodes.size(); ++i) {
    new_grid->GetPoints()->SetPoint(num_old_nodes + i, unique_nodes[i].data());
  }
  EG_VTKDCC(vtkIntArray, new_code, new_grid, "cell_code");
  EG_VTKDCC(vtkIntArray, orgdir, new_grid, "cell_orgdir");
  EG_VTKDCC(vtkIntArray, voldir, new_grid, "cell_voldir");
  EG_VTKDCC(vtkIntArray, curdir, new_grid, "cell_curdir");
  foreach (QVector<int> t, tris) {
    vtkIdType pts[3] = { num_old_nodes + o2n[t[0]], num_old_nodes + o2n[t[1]], num_old_nodes + o2n[t[2]] };
    vtkIdType id_cell = new_grid->InsertNextCell(VTK_TRIANGLE, 3, pts);
    new_code->SetValue(id_cell, m_Code);
    orgdir->SetValue(id_cell, 0);
    voldir->SetValue(id_cell, 0);
    curdir->SetValue(id_cell, 0);
  }
  makeCopy(new_grid, m_Grid);
  GuiMainWindow::pointer()->setBC(m_Code, BoundaryCondition(m_Name, "patch", m_Code));
  GuiMainWindow::pointer()->updateBoundaryCodes(true);
  cout << "far-field box: '" << qPrintable(m_Name) << "' (code " << m_Code << ") from (" << m_XMin[0] << ", " << m_XMin[1] << ", " << m_XMin[2]
       << ") to (" << m_XMax[0] << ", " << m_XMax[1] << ", " << m_XMax[2] << ") around the body's box (" << b_min[0] << ", " << b_min[1] << ", " << b_min[2]
       << ") .. (" << b_max[0] << ", " << b_max[1] << ", " << b_max[2] << "); " << tris.size() << " triangles, " << unique_nodes.size() << " nodes" << endl;
}
