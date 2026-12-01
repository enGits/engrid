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
// 
#include "tetgenoperation.h"

#include <QElapsedTimer>
#include <QSet>
#include <algorithm>
#include "engrid.h"
#include "guimainwindow.h"
#include "optimisenormalvector.h"

#include <QDir>

TetGenOperation::TetGenOperation()
{
  m_NumHolePoints = 0;
  m_SurfaceClosed = false;
  // The following code will be used once the option to start TetGen in a
  // separate process has been implemented

  /*
  QDir cwd(GuiMainWindow::pointer()->getCwd());
  m_TetGenPath = GuiMainWindow::pointer()->getCwd() + "tetgen";
  QDir tetgen_dir(m_TetGenPath);
  if (!tetgen_dir.exists()) {
    cwd.mkdir("tetgen");
  }
  */
}

void TetGenOperation::copyToTetGen(tetgenio &tgio, vtkUnstructuredGrid *alt_grid)
{
  vtkUnstructuredGrid *grid = alt_grid;
  if (!grid) {
    grid = m_Grid;
  }
  MeshPartition part(grid, true);
  EG_VTKDCC(vtkIntArray, cell_code, grid, "cell_code");
  EG_VTKDCC(vtkIntArray, cell_orgdir, grid, "cell_orgdir");
  EG_VTKDCC(vtkIntArray, cell_curdir, grid, "cell_curdir");
  EG_VTKDCC(vtkIntArray, cell_voldir, grid, "cell_voldir");
  tgio.initialize();
  tgio.numberofpoints = grid->GetNumberOfPoints();
  tgio.pointlist = new REAL [3*tgio.numberofpoints];
  for (vtkIdType id_node = 0; id_node < grid->GetNumberOfPoints(); ++id_node) {
    vec3_t x;
    grid->GetPoint(id_node, x.data());
    for (int i = 0; i < 3; ++i) {
      tgio.pointlist[3*id_node + i] = x[i];
    }
  }
  QList<vtkIdType> triangles, tetrahedra;
  for (vtkIdType id_cell = 0; id_cell < grid->GetNumberOfCells(); ++id_cell) {
    if      (grid->GetCellType(id_cell) == VTK_TRIANGLE) triangles.append(id_cell);
    else if (grid->GetCellType(id_cell) == VTK_TETRA)    tetrahedra.append(id_cell);
    else {
      EG_BUG;
    }
  }
  tgio.numberoffacets = triangles.size();
  tgio.facetmarkerlist = new int [triangles.size()];
  tgio.facetlist = new tetgenio::facet [triangles.size()];
  {
    int i = 0;
    foreach (vtkIdType id_cell, triangles) {
      m_OrgDir = cell_orgdir->GetValue(id_cell);
      m_CurDir = cell_curdir->GetValue(id_cell);
      m_VolDir = cell_voldir->GetValue(id_cell);
      EG_GET_CELL(id_cell, grid);
      tgio.facetlist[i].numberofpolygons = 1;
      tgio.facetlist[i].polygonlist = new tetgenio::polygon[1];
      tgio.facetlist[i].numberofholes = 0;
      tgio.facetlist[i].holelist = NULL;
      tetgenio::polygon &poly = tgio.facetlist[i].polygonlist[0];
      poly.numberofvertices = 3;
      poly.vertexlist = new int[3];
      for (int j = 0; j < num_pts; ++j) {
        poly.vertexlist[j] = pts[j];
      }
      tgio.facetmarkerlist[i] = cell_code->GetValue(id_cell);
      ++i;
    }
  }
  {
    tgio.numberoftetrahedra = tetrahedra.size();
    tgio.tetrahedronlist = new int [tetrahedra.size()*4];
    int i = 0;
    foreach (vtkIdType id_cell, tetrahedra) {
      EG_GET_CELL(id_cell, grid);
      for (int j = 0; j < num_pts; ++j) {
        tgio.tetrahedronlist[i*num_pts + j] = pts[j];
      }
      ++i;
    }

    QVector<bool> provide_mesh_resolution(grid->GetNumberOfPoints(), true);
    for (vtkIdType id_node = 0; id_node < grid->GetNumberOfPoints(); ++id_node) {
      provide_mesh_resolution[id_node] = false;
    }
    for (vtkIdType id_cell = 0; id_cell < grid->GetNumberOfCells(); ++id_cell) {
      if (isSurface(id_cell, grid)) {
        EG_GET_CELL(id_cell, grid);
        for (int i = 0; i < num_pts; ++i) {
          provide_mesh_resolution[pts[i]] = true;
        }
      }
    }
    for (vtkIdType id_node = 0; id_node < grid->GetNumberOfPoints(); ++id_node) {
      for (int i = 0; i < part.n2nGSize(id_node); ++i) {
        provide_mesh_resolution[part.n2nGG(id_node,i)] = true;
      }
    }

    tgio.numberofpointmtrs = 1;
    tgio.pointmtrlist = new REAL [tgio.numberofpoints];
    for (vtkIdType id_node = 0; id_node < grid->GetNumberOfPoints(); ++id_node) {
      tgio.pointmtrlist[id_node] = 0;
      if (provide_mesh_resolution[id_node]) {
        vec3_t x;
        grid->GetPoint(id_node, x.data());        
        /// @todo look into this
        double l = min(m_MaximalEdgeLength, 0.66*m_ELSManager.minEdgeLength(x)); // apply empirical scaling to match surface resolution
        tgio.pointmtrlist[id_node] = l;
      }
    }
  }
}

int TetGenOperation::addHolePoints(tetgenio &tgio)
{
  m_SurfaceClosed = false;
  QVector<vtkIdType> tris;
  getAllCellsOfType(VTK_TRIANGLE, tris, m_Grid);
  if (tris.isEmpty()) {
    return 0;
  }
  MeshPartition part(m_Grid, true);
  // connected components of the surface triangles
  QHash<vtkIdType, int> component;
  int num_components = 0;
  foreach (vtkIdType id_start, tris) {
    if (component.contains(id_start)) {
      continue;
    }
    QList<vtkIdType> queue;
    queue.append(id_start);
    component[id_start] = num_components;
    while (!queue.isEmpty()) {
      vtkIdType id_cell = queue.takeFirst();
      for (int i = 0; i < part.c2cGSize(id_cell); ++i) {
        vtkIdType id_neigh = part.c2cGG(id_cell, i);
        if (id_neigh >= 0 && isSurface(id_neigh, m_Grid) && !component.contains(id_neigh)) {
          component[id_neigh] = num_components;
          queue.append(id_neigh);
        }
      }
    }
    ++num_components;
  }
  // signed volume, openness and the largest triangle of every component
  QVector<double>    volume(num_components, 0.0);
  QVector<vec3_t>    area_sum(num_components, vec3_t(0,0,0));
  QVector<double>    area_abs(num_components, 0.0);
  QVector<vtkIdType> largest(num_components, -1);
  QVector<double>    largest_area(num_components, -1.0);
  foreach (vtkIdType id_cell, tris) {
    int c = component[id_cell];
    vec3_t n = GeometryTools::cellNormal(m_Grid, id_cell);   // area vector
    vec3_t xc = cellCentre(m_Grid, id_cell);
    volume[c] += (xc*n)/3.0;
    area_sum[c] += n;
    area_abs[c] += n.abs();
    if (n.abs() > largest_area[c]) {
      largest_area[c] = n.abs();
      largest[c] = id_cell;
    }
  }
  int outer = 0;
  for (int c = 1; c < num_components; ++c) {
    if (fabs(volume[c]) > fabs(volume[outer])) {
      outer = c;
    }
  }
  for (int c = 0; c < num_components; ++c) {
    if (area_abs[c] <= 0 || area_sum[c].abs() > 1e-3*area_abs[c]) {
      cout << "TetGen: surface component " << c << " is not closed -- no hole points, the classifying read-back is used" << endl;
      return 0;
    }
  }
  m_SurfaceClosed = true;
  if (num_components < 2) {
    cout << "TetGen: one closed surface component, no hole points needed" << endl;
    return 0;
  }
  QVector<vec3_t> holes;
  for (int c = 0; c < num_components; ++c) {
    if (c == outer) {
      continue;
    }
    vtkIdType id_cell = largest[c];
    EG_GET_CELL(id_cell, m_Grid);
    vec3_t x[3];
    double e_min = 1e99;
    for (int i = 0; i < 3; ++i) {
      m_Grid->GetPoint(pts[i], x[i].data());
    }
    for (int i = 0; i < 3; ++i) {
      e_min = min(e_min, (x[(i+1)%3] - x[i]).abs());
    }
    vec3_t n = GeometryTools::cellNormal(m_Grid, id_cell);
    n.normalise();
    // into the region the component encloses: against its normals if they point outward (positive volume)
    vec3_t dir = (volume[c] > 0) ? -1.0*n : n;
    holes.append(cellCentre(m_Grid, id_cell) + 0.05*e_min*dir);
  }
  tgio.numberofholes = holes.size();
  tgio.holelist = new REAL [3*holes.size()];
  for (int i = 0; i < holes.size(); ++i) {
    for (int j = 0; j < 3; ++j) {
      tgio.holelist[3*i + j] = holes[i][j];
    }
  }
  cout << "TetGen: " << num_components << " surface components, " << holes.size() << " hole point(s) for the inner shells" << endl;
  return holes.size();
}

bool TetGenOperation::copyFromTetGenDirect(tetgenio &tgio)
{
  vtkIdType N_in = m_Grid->GetNumberOfPoints();
  if (tgio.numberofpoints < N_in) {
    return false;
  }
  double bbox[6];
  m_Grid->GetBounds(bbox);
  double tol = 1e-10*sqrt(sqr(bbox[1]-bbox[0]) + sqr(bbox[3]-bbox[2]) + sqr(bbox[5]-bbox[4]));
  for (vtkIdType id_node = 0; id_node < N_in; ++id_node) {
    vec3_t x;
    m_Grid->GetPoint(id_node, x.data());
    for (int i = 0; i < 3; ++i) {
      if (fabs(tgio.pointlist[3*id_node + i] - x[i]) > tol) {
        cout << "TetGen: input point " << id_node << " not preserved -- the classifying read-back is used" << endl;
        return false;
      }
    }
  }
  QVector<vtkIdType> tris;
  getAllCellsOfType(VTK_TRIANGLE, tris, m_Grid);
  // TetGen's boundary faces must be the grid's triangles (as node sets); a merged and retriangulated coplanar facet
  // would leave open faces between tets and prisms
  if (tgio.numberoftrifaces != tris.size()) {
    cout << "TetGen: " << tgio.numberoftrifaces << " boundary faces for " << tris.size() << " input triangles -- the classifying read-back is used" << endl;
    return false;
  }
  {
    QSet<QString> input_faces;
    foreach (vtkIdType id_cell, tris) {
      EG_GET_CELL(id_cell, m_Grid);
      QVector<vtkIdType> n(3);
      for (int i = 0; i < 3; ++i) n[i] = pts[i];
      std::sort(n.begin(), n.end());
      input_faces.insert(QString("%1,%2,%3").arg(n[0]).arg(n[1]).arg(n[2]));
    }
    for (int i = 0; i < tgio.numberoftrifaces; ++i) {
      QVector<vtkIdType> n(3);
      for (int j = 0; j < 3; ++j) n[j] = tgio.trifacelist[3*i + j];
      std::sort(n.begin(), n.end());
      if (!input_faces.contains(QString("%1,%2,%3").arg(n[0]).arg(n[1]).arg(n[2]))) {
        cout << "TetGen: boundary face " << i << " is not an input triangle (retriangulated facet) -- the classifying read-back is used" << endl;
        return false;
      }
    }
  }
  EG_VTKSP(vtkUnstructuredGrid, new_grid);
  allocateGrid(new_grid, tris.size() + tgio.numberoftetrahedra, tgio.numberofpoints);
  for (vtkIdType id_node = 0; id_node < N_in; ++id_node) {
    vec3_t x;
    m_Grid->GetPoint(id_node, x.data());
    new_grid->GetPoints()->SetPoint(id_node, x.data());
    copyNodeData(m_Grid, id_node, new_grid, id_node);
  }
  for (vtkIdType id_node = N_in; id_node < tgio.numberofpoints; ++id_node) {
    new_grid->GetPoints()->SetPoint(id_node, tgio.pointlist[3*id_node], tgio.pointlist[3*id_node + 1], tgio.pointlist[3*id_node + 2]);
  }
  foreach (vtkIdType id_cell, tris) {
    EG_GET_CELL(id_cell, m_Grid);
    vtkIdType tri_pts[3] = { pts[0], pts[1], pts[2] };
    vtkIdType id_new = new_grid->InsertNextCell(VTK_TRIANGLE, 3, tri_pts);
    copyCellData(m_Grid, id_cell, new_grid, id_new);
  }
  EG_VTKDCC(vtkIntArray, cell_code, new_grid, "cell_code");
  for (int i = 0; i < tgio.numberoftetrahedra; ++i) {
    vtkIdType pts[4];
    for (int j = 0; j < 4; ++j) {
      pts[j] = tgio.tetrahedronlist[4*i + j];
    }
    vtkIdType id_new = new_grid->InsertNextCell(VTK_TETRA, 4, pts);
    cell_code->SetValue(id_new, 0);
  }
  makeCopy(new_grid, m_Grid);
  return true;
}

void TetGenOperation::copyFromTetGen(tetgenio &tgio)
{
  // build search tree to correct surface orientation
  QVector<vtkIdType> tri_faces;
  getAllCellsOfType(VTK_TRIANGLE, tri_faces, m_Grid);
  QVector<Triangle> triangles(tri_faces.size());
  TriangleTree search_tree;
  {
    int i = 0;
    foreach (vtkIdType id_cell, tri_faces) {
      EG_GET_CELL(id_cell, m_Grid);
      vec3_t a, b, c;
      m_Grid->GetPoint(pts[0], a.data());
      m_Grid->GetPoint(pts[1], b.data());
      m_Grid->GetPoint(pts[2], c.data());
      triangles[i] = Triangle(Point(a[0], a[1], a[2]), Point(b[0], b[1], b[2]), Point(c[0], c[1], c[2]));
      ++i;
    }
  }
  search_tree.rebuild(triangles.begin(), triangles.end());
  search_tree.accelerate_distance_queries();

  EG_VTKSP(vtkUnstructuredGrid, full_grid);
  allocateGrid(full_grid, tgio.numberoftetrahedra + tgio.numberoftrifaces, tgio.numberofpoints);
  EG_VTKDCC(vtkIntArray, cell_code, full_grid, "cell_code");
  EG_VTKDCC(vtkIntArray, cell_orgdir, full_grid, "cell_orgdir");
  EG_VTKDCC(vtkIntArray, cell_curdir, full_grid, "cell_curdir");
  EG_VTKDCC(vtkIntArray, cell_voldir, full_grid, "cell_voldir");
  for (vtkIdType id_node = 0; id_node < tgio.numberofpoints; ++id_node) {
    vec3_t x;
    for (int i = 0; i < 3; ++i) {
      x[i] = tgio.pointlist[3*id_node + i];
    }
    full_grid->GetPoints()->SetPoint(id_node, x.data());
  }
  for (int i = 0; i < tgio.numberoftetrahedra; ++i) {
    vtkIdType num_pts = 4, pts[4];
    for (int j = 0; j < num_pts; ++j) {
      pts[j] = tgio.tetrahedronlist[i*num_pts + j];
    }
    vtkIdType id_cell = full_grid->InsertNextCell(VTK_TETRA, num_pts, pts);
    cell_code->SetValue(id_cell, 0);
  }
  for (int i = 0; i < tgio.numberoftrifaces; ++i) {
    vtkIdType num_pts = 3, pts[3];
    for (int j = 0; j < num_pts; ++j) {
      //pts[2-j] = tgio.trifacelist[i*num_pts + j];
      pts[j] = tgio.trifacelist[i*num_pts + j];
    }

    vec3_t x1, x2, x3;
    full_grid->GetPoint(pts[0], x1.data());
    full_grid->GetPoint(pts[1], x2.data());
    full_grid->GetPoint(pts[2], x3.data());
    vec3_t xm = (1.0/3.0)*(x1 + x2 + x3);
    vec3_t n1 = GeometryTools::triNormal(x1, x2, x3);
    TriangleTree::Point_and_primitive_id cp = search_tree.closest_point_and_primitive(Point(xm[0], xm[1], xm[2]));

    Point  pa = cp.second->vertex(0);
    vec3_t xa(pa[0], pa[1], pa[2]);
    Point  pb = cp.second->vertex(1);
    vec3_t xb(pb[0], pb[1], pb[2]);
    Point  pc = cp.second->vertex(2);
    vec3_t xc(pc[0], pc[1], pc[2]);

    vec3_t n2 = GeometryTools::triNormal(xa, xb, xc);
    if (n1*n2 < 0) {
      swap(pts[0], pts[1]);
    }

    vtkIdType id_cell = full_grid->InsertNextCell(VTK_TRIANGLE, num_pts, pts);
    cell_code->SetValue(id_cell, tgio.trifacemarkerlist[i]);
    cell_orgdir->SetValue(id_cell, m_OrgDir);
    cell_curdir->SetValue(id_cell, m_CurDir);
    cell_voldir->SetValue(id_cell, m_VolDir);
  }

  QVector<int> keep_cell(full_grid->GetNumberOfCells(), 0);
  MeshPartition full_part(full_grid, true);
  QList<vtkIdType> seed_cells;
  EG_FORALL_CELLS(id_cell, full_grid) {
    EG_GET_CELL(id_cell, full_grid);
    if (type_cell == VTK_TRIANGLE) {
      QVector<QSet<vtkIdType> > cells(3);
      for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < full_part.n2cGSize(pts[i]); ++j) {
          cells[i].insert(full_part.n2cGG(pts[i], j));
        }
      }
      cells[0].intersect(cells[1]);
      cells[0].intersect(cells[2]);
      vec3_t x_face = cellCentre(full_grid, id_cell);
      vec3_t n_face = cellNormal(full_grid, id_cell);
      foreach (vtkIdType id_neigh, cells[0]) {
        if (full_grid->GetCellType(id_neigh) == VTK_TETRA) {
          vec3_t x_cell = cellCentre(full_grid, id_neigh);
          if ((x_cell - x_face)*n_face < 0) { // !!!
            keep_cell[id_neigh] = 1;
          } else {
            if (keep_cell[id_neigh] == 0) {
              keep_cell[id_neigh] = 2;
              seed_cells.append(id_neigh);
            }
          }
        }
      }
    }
  }
  while (seed_cells.size() > 0) {
    QList<vtkIdType> new_seed_cells;
    foreach (vtkIdType id_cell, seed_cells) {
      for (int i = 0; i < full_part.c2cGSize(id_cell); ++i) {
        vtkIdType id_neigh = full_part.c2cGG(id_cell, i);
        if (keep_cell[id_neigh] == 0) {
          new_seed_cells.append(id_neigh);
          keep_cell[id_neigh] = 2;
        }
      }
    }
    seed_cells = new_seed_cells;
  }
  QList<vtkIdType> keep_cells;
  EG_FORALL_CELLS(id_cell, full_grid) {
    if (keep_cell[id_cell] < 2) {
      keep_cells.append(id_cell);
    }
  }
  cout << "keeping " << keep_cells.size() << " cells" << endl;
  MeshPartition keep_part(full_grid);
  keep_part.setCells(keep_cells);
  keep_part.extractToVtkGrid(m_Grid);
  //makeCopy(full_grid, m_Grid);
}

void TetGenOperation::readSettings()
{
  QString buffer = GuiMainWindow::pointer()->getXmlSection("engrid/surface/settings");
  if(!buffer.isEmpty()) {
    QTextStream in(&buffer, QIODevice::ReadOnly);
    // settings format v2 (2026): leading "v2" token, boundary states as "code state" pairs
    QString first_token;
    in >> first_token;
    bool new_format = (first_token == "v2");
    if (new_format) {
      in >> m_MaximalEdgeLength;
    } else {
      m_MaximalEdgeLength = first_token.toDouble();
    }
    in >> m_MinimalEdgeLength;
    in >> m_GrowthFactor;
    in >> m_NodesPerQuarterCircle;
    int num_bcs;
    in >> num_bcs;
    for (int i = 0; i < num_bcs; ++i) {
      int check_state;
      if (new_format) {
        int code;
        in >> code;
      }
      in >> check_state;
    }
    in >> m_2dFeatureResolution;
    in >> m_3dFeatureResolution;
  }
  if (m_MaximalEdgeLength <= 0) {
    EG_ERR_RETURN("TetGen: the maximal edge length in the surface settings must be positive (it bounds the tetrahedron volume)");
  }

  m_ELSManager.read();
  m_ELSManager.readRules(m_Grid);
}

QString TetGenOperation::qualityText()
{
  using namespace GeometryTools;
  vec3_t x1(1.0/sqrt(3.0), 0, 0);
  vec3_t x2 = rotate(x1, vec3_t(0, 0, 1), deg2rad(60.0));
  vec3_t x3 = rotate(x2, vec3_t(0, 0, 1), deg2rad(60.0));
  vec3_t x4(0, 0, 1.0);
  vec3_t n1 = triNormal(x1, x2, x3);
  vec3_t n2 = triNormal(x1, x4, x2);
  vec3_t n3 = triNormal(x2, x4, x3);
  double alpha = angle(n1, n2);
  alpha = min(alpha, angle(n1, n3));
  alpha = min(alpha, angle(n2, n3));
  QString alpha_txt;
  alpha_txt.setNum(rad2deg(alpha));
  return QString("1.4") + "/" + alpha_txt;
}

int TetGenOperation::copyToTetGenForRefinement(tetgenio &tgio)
{
  // refinement input (-r): points, tetrahedra, the boundary triangles as trifaces with their codes, and one maximal
  // volume per tetrahedron from the edge length sources at its centroid
  EG_VTKDCC(vtkIntArray, cell_code, m_Grid, "cell_code");
  EG_VTKDCC(vtkIntArray, cell_orgdir, m_Grid, "cell_orgdir");
  EG_VTKDCC(vtkIntArray, cell_curdir, m_Grid, "cell_curdir");
  EG_VTKDCC(vtkIntArray, cell_voldir, m_Grid, "cell_voldir");
  tgio.initialize();
  tgio.numberofpoints = m_Grid->GetNumberOfPoints();
  tgio.pointlist = new REAL [3*tgio.numberofpoints];
  for (vtkIdType id_node = 0; id_node < m_Grid->GetNumberOfPoints(); ++id_node) {
    vec3_t x;
    m_Grid->GetPoint(id_node, x.data());
    for (int i = 0; i < 3; ++i) {
      tgio.pointlist[3*id_node + i] = x[i];
    }
  }
  QList<vtkIdType> triangles, tetrahedra;
  for (vtkIdType id_cell = 0; id_cell < m_Grid->GetNumberOfCells(); ++id_cell) {
    if      (m_Grid->GetCellType(id_cell) == VTK_TRIANGLE) triangles.append(id_cell);
    else if (m_Grid->GetCellType(id_cell) == VTK_TETRA)    tetrahedra.append(id_cell);
    else {
      EG_BUG;
    }
  }
  if (tetrahedra.isEmpty()) {
    EG_ERR_RETURN("TetGen refinement needs an existing tetrahedral mesh");
  }
  tgio.numberoftrifaces = triangles.size();
  tgio.trifacelist = new int [3*triangles.size()];
  tgio.trifacemarkerlist = new int [triangles.size()];
  {
    int i = 0;
    foreach (vtkIdType id_cell, triangles) {
      m_OrgDir = cell_orgdir->GetValue(id_cell);
      m_CurDir = cell_curdir->GetValue(id_cell);
      m_VolDir = cell_voldir->GetValue(id_cell);
      EG_GET_CELL(id_cell, m_Grid);
      for (int j = 0; j < 3; ++j) {
        tgio.trifacelist[3*i + j] = pts[j];
      }
      tgio.trifacemarkerlist[i] = cell_code->GetValue(id_cell);
      ++i;
    }
  }
  // every boundary edge as a segment: in -r mode TetGen has no facets, and an edge between two coplanar boundary
  // faces would otherwise be a free constrained-Delaunay edge that the refinement may flip (open faces against the
  // prism layer at 655k tets, 2026-09-25)
  {
    QSet<qint64> edges;
    foreach (vtkIdType id_cell, triangles) {
      EG_GET_CELL(id_cell, m_Grid);
      for (int j = 0; j < 3; ++j) {
        vtkIdType a = pts[j], b = pts[(j+1)%3];
        if (a > b) qSwap(a, b);
        edges.insert((qint64(a) << 32) | qint64(b));
      }
    }
    tgio.numberofedges = edges.size();
    tgio.edgelist = new int [2*edges.size()];
    int i = 0;
    foreach (qint64 e, edges) {
      tgio.edgelist[2*i]     = int(e >> 32);
      tgio.edgelist[2*i + 1] = int(e & 0xffffffff);
      ++i;
    }
  }
  tgio.numberoftetrahedra = tetrahedra.size();
  tgio.numberofcorners = 4;
  tgio.tetrahedronlist = new int [4*tetrahedra.size()];
  tgio.tetrahedronvolumelist = new REAL [tetrahedra.size()];
  const double regular_tet_factor = 1.0/(6.0*sqrt(2.0));   // volume of the regular tetrahedron with edge 1
  const double bound_edge_factor = 1.2;   // a volume bound yields tets at ~0.85 of the bound's edge (the -m metric yields ~1.7 x the metric)
  int num_violating = 0;
  {
    int i = 0;
    foreach (vtkIdType id_cell, tetrahedra) {
      EG_GET_CELL(id_cell, m_Grid);
      vec3_t x[4], xc(0,0,0);
      for (int j = 0; j < 4; ++j) {
        tgio.tetrahedronlist[4*i + j] = pts[j];
        m_Grid->GetPoint(pts[j], x[j].data());
        xc += 0.25*x[j];
      }
      double volume = fabs(GeometryTools::tetraVol(x[0], x[1], x[2], x[3], true));   // either node order (neg = true returns the signed volume)
      double l = m_MaximalEdgeLength;
      double l_src = m_ELSManager.minEdgeLength(xc);
      if (l_src > 0) {
        l = min(l, bound_edge_factor*l_src);
      }
      double bound = regular_tet_factor*l*l*l;
      if (volume > bound) {
        ++num_violating;
      }
      // gradual: at most one level (an eighth of the volume) per round
      tgio.tetrahedronvolumelist[i] = max(bound, 0.125*volume);
      ++i;
    }
  }
  return num_violating;
}

void TetGenOperation::checkTetVolumes(const QString &stage)
{
  // TetGen hands back tetrahedra of zero or negative volume where the surface it fills is folded (ConcaveConvex
  // 2026-10-21: a layer top with 143 degrees between top and base face, 220 degenerate tets; the next refinement
  // round crashed inside TetGen's Lawson flip). They are reported here with the place instead.
  QVector<vtkIdType> tetrahedra;
  getAllCellsOfType(VTK_TETRA, tetrahedra, m_Grid);
  long n_pos = 0, n_neg = 0, n_zero = 0;
  vec3_t x_first(0, 0, 0);
  bool have_first = false;
  foreach (vtkIdType id_cell, tetrahedra) {
    EG_GET_CELL(id_cell, m_Grid);
    vec3_t x[4];
    for (int j = 0; j < 4; ++j) m_Grid->GetPoint(pts[j], x[j].data());
    double v = GeometryTools::tetraVol(x[0], x[1], x[2], x[3], true);
    if      (v > 0) ++n_pos;
    else if (v < 0) ++n_neg;
    else            ++n_zero;
    if (v <= 0 && !have_first) { x_first = 0.25*(x[0] + x[1] + x[2] + x[3]); have_first = true; }
  }
  long n_bad = n_zero + std::min(n_pos, n_neg);   // the minority sign is inverted whatever the winding convention
  if (n_bad > 0) {
    if (n_neg > n_pos && !have_first) { /* unreachable: a minority exists */ }
    EG_ERR_RETURN(QString("TetGen %1: %2 tetrahedra of zero volume and %3 inverted ones (%4 of %5 in total; first near (%6, %7, %8)) -- the surface to fill is folded there")
                  .arg(stage).arg(n_zero).arg(std::min(n_pos, n_neg)).arg(n_bad).arg(tetrahedra.size()).arg(x_first[0]).arg(x_first[1]).arg(x_first[2]));
  }
}

int TetGenOperation::tetgenRefine(QString quality, int max_rounds)
{
  readSettings();
  // the rounds split only where the per-tetrahedron volume bounds demand it (-r -a -Y); the radius-edge bound of the
  // rounds is the caller's (CreateVolumeMesh::m_RefineQuality, default 1.6; empty = none): at 1.2 the quality-driven
  // insertion in a channel narrower than the tets cascades to the coincidence tolerance (nanometre tets reported as zero
  // volume, TP1078 fin-root slot 2026-10-26) or without bound (pipe constriction, 41 GB, 2026-10-27); 1.6 passes both
  QString flags = quality.isEmpty() ? QString("raY") : QString("rq") + quality + "aY";
  int round = 0;
  int last_violating = -1;
  QElapsedTimer timer;
  while (round < max_rounds) {
    tetgenio in, out;
    timer.start();
    int num_violating = copyToTetGenForRefinement(in);
    qint64 t_in = timer.restart();
    cout << "TetGen refinement round " << round + 1 << ": " << in.numberoftetrahedra << " tetrahedra, " << num_violating << " above their volume bound" << endl;
    if (num_violating == 0 || num_violating == last_violating) {
      // converged, or the remaining violators are tets TetGen will not split (quality/boundary); stop
      break;
    }
    last_violating = num_violating;
    ++round;
    try {
      char *char_flags = new char [flags.size() + 1];
      strcpy(char_flags, qPrintable(flags));
      tetrahedralize(char_flags, &in, &out, NULL, NULL);
      delete [] char_flags;
    } catch (int x) {
      EG_ERR_RETURN(QString("TetGen refinement error %1").arg(x));
    }
    qint64 t_tet = timer.restart();
    bool direct = copyFromTetGenDirect(out);
    if (!direct) {
      copyFromTetGen(out);
    }
    qint64 t_out = timer.restart();
    cout << "TetGen refinement round " << round << " timing: input " << t_in << " ms, tetrahedralize " << t_tet << " ms, read-back " << t_out << " ms" << (direct ? " (direct)" : " (classifying)") << endl;
    checkTetVolumes(QString("refinement round %1").arg(round));
  }
  return round;
}

void TetGenOperation::tetgen(QString flags, vtkUnstructuredGrid *background_grid)
{
  try {
    tetgenio in, out, background;
    QElapsedTimer timer;
    timer.start();
    readSettings();
    copyToTetGen(in);
    m_NumHolePoints = addHolePoints(in);
    copyToTetGen(background, background_grid);
    qint64 t_in = timer.restart();
    char *char_flags = new char [flags.size() + 1];
    strcpy(char_flags, qPrintable(flags));
    tetrahedralize(char_flags, &in, &out, NULL, &background);
    qint64 t_tet = timer.restart();
    bool direct = m_SurfaceClosed && copyFromTetGenDirect(out);
    if (!direct) {
      copyFromTetGen(out);
    }
    qint64 t_out = timer.restart();
    cout << "TetGen call timing: input " << t_in << " ms, tetrahedralize " << t_tet << " ms, read-back " << t_out << " ms" << (direct ? " (direct)" : " (classifying)") << endl;
    delete [] char_flags;
  } catch (int x) {
    switch (x) {
    case 1: // Out of memory.
      EG_ERR_RETURN("TetGen error:  Out of memory");
      break;
    case 2: // Encounter an internal error.
      EG_ERR_RETURN("TetGen error:  internal error");
      break;
    case 3:
      EG_ERR_RETURN("TetGen error:  A self-intersection was detected.");
      break;
    case 4:
      EG_ERR_RETURN("TetGen error:  A very small input feature size was detected.");
      break;
    case 5:
      EG_ERR_RETURN("TetGen error:  Two very close input facets were detected.");
      break;
    case 10:
      EG_ERR_RETURN("TetGen error:  An input error was detected.");
      EG_BUG;
      break;
    default:
      EG_ERR_RETURN("TetGen error:  unknown error");
      break;
    }
  }
}

