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
#include "updatedesiredmeshdensity.h"
#include "engrid.h"
#include "guimainwindow.h"
#include "pointfinder.h"
#include "cgaltricadinterface.h"

#include <vtkSignedCharArray.h>

UpdateDesiredMeshDensity::UpdateDesiredMeshDensity() : SurfaceOperation()
{
  EG_TYPENAME;
  m_MaxEdgeLength = 1e99;
  m_NodesPerQuarterCircle = 0;
  m_OnlySurfaceCells = true;
  
  m_GrowthFactor = 0.0;
  m_MinEdgeLength = 0.0;
  m_FeatureResolution2D = 0;
  m_FeatureResolution3D = 0;

  getSet("surface meshing", "threshold angle for feature resolution", 20, m_FeatureThresholdAngle);
  m_FeatureThresholdAngle = deg2rad(m_FeatureThresholdAngle);
  m_Relaxation = true;

}

double UpdateDesiredMeshDensity::computeSearchDistance(vtkIdType id_face)
{
  EG_GET_CELL(id_face, m_Grid);
  QVector<vec3_t> x(num_pts + 1);
  for (int i = 0; i < num_pts; ++i) {
    m_Grid->GetPoint(pts[i], x[i].data());
  }
  x[num_pts] = x[0];
  double L = 0;
  for (int i = 0; i < num_pts; ++i) {
    L = max(L, (x[i] - x[i+1]).abs());
  }
  return L;
}

void UpdateDesiredMeshDensity::computeExistingLengths()
{
  QSet<int> all_bcs = GuiMainWindow::pointer()->getAllBoundaryCodes();
  QSet<int> fixed_bcs = all_bcs - m_BoundaryCodes;
  QVector<double> edge_length(m_Grid->GetNumberOfPoints(), 1e99);
  QVector<int> edge_count(m_Grid->GetNumberOfPoints(), 0);
  m_Fixed.fill(false, m_Grid->GetNumberOfPoints());
  EG_VTKDCC(vtkIntArray, cell_code, m_Grid, "cell_code");
  for (vtkIdType id_cell = 0; id_cell < m_Grid->GetNumberOfCells(); ++id_cell) {
    if (isSurface(id_cell, m_Grid)) {
      if (fixed_bcs.contains(cell_code->GetValue(id_cell))) {
        EG_GET_CELL(id_cell, m_Grid);
        QVector<vec3_t> x(num_pts);
        for (int i = 0; i < num_pts; ++i) {
          m_Grid->GetPoint(pts[i], x[i].data());
          m_Fixed[pts[i]] = true;
        }
        for (int i = 0; i < num_pts; ++i) {
          int j = i + 1;
          if (j >= num_pts) {
            j = 0;
          }
          double L = (x[i] - x[j]).abs();
          edge_length[pts[i]] = min(edge_length[pts[i]], L);
          edge_length[pts[j]] = min(edge_length[pts[j]], L);
          ++edge_count[pts[i]];
          ++edge_count[pts[j]];
        }
      }
    }
  }
  EG_VTKDCN(vtkDoubleArray, characteristic_length_desired,   m_Grid, "node_meshdensity_desired");
  for (vtkIdType id_node = 0; id_node < m_Grid->GetNumberOfPoints(); ++id_node) {
    if (edge_count[id_node] > 0) {
      if (edge_length[id_node] > 1e98) {
        EG_BUG;
      }
      characteristic_length_desired->SetValue(id_node, edge_length[id_node]);
    }
  }
}

void UpdateDesiredMeshDensity::computeFeature(const QList<point_t> points, QVector<double> &cl_pre, double res, int restriction_type)
{
  int N = 0;
  QVector<vec3_t> pts(points.size());
  for (int i = 0; i < points.size(); ++i) {
    pts[i] = points[i].x;
  }
  PointFinder pfind;
  pfind.setMaxNumPoints(5000);
  pfind.setPoints(pts);
  for (int i = 0; i < points.size(); ++i) {
    double h = -1;
    foreach (int i_points, points[i].idx) {
      h = max(h, cl_pre[i_points]);
    }
    if (h < 0) {
      h = 1e99;
    }
    QVector<int> close_points;
    pfind.getClosePoints(points[i].x, close_points, res*points[i].L);
    foreach (int j, close_points) {
      if (i != j) {
        ++N;
        vec3_t x1 = points[i].x;
        vec3_t x2 = points[j].x;
        vec3_t n1 = points[i].n;
        vec3_t n2 = points[j].n;
        vec3_t v = x2 - x1;
        if (n1*n2 < 0) {
          if (n1*v > 0) {
            if (fabs(GeometryTools::angle(n1, (-1)*n2)) <= m_FeatureThresholdAngle) {
              double l = v.abs()/fabs(n1*n2);
              if (l/res < h) {
                // check topological distance
                int search_dist = int(ceil(res));
                bool topo_dist_ok = true;
                foreach (int k, points[i].idx) {
                  vtkIdType id_node1 = m_Part.globalNode(k);
                  foreach (int l, points[j].idx) {
                    vtkIdType id_node2 = m_Part.globalNode(l);
                    if (m_Part.computeTopoDistance(id_node1, id_node2, search_dist, restriction_type) < search_dist) {
                      topo_dist_ok = false;
                      break;
                    }
                    if (!topo_dist_ok) {
                      break;
                    }
                  }
                }
                if (topo_dist_ok) {
                  h = l/res;
                }
              }
            }
          }
        }
      }
    }
    foreach (int i_points, points[i].idx) {
      cl_pre[i_points] = min(h, cl_pre[i_points]);
    }
  }
}

void UpdateDesiredMeshDensity::computeFeature2D(QVector<double> &cl_pre)
{
  if (m_FeatureResolution2D < 1e-3) {
    return;
  }
  QSet<int> bcs = getAllBoundaryCodes(m_Grid);
  EG_VTKDCC(vtkIntArray, cell_code, m_Grid, "cell_code");
  foreach (int bc, bcs) {
    QList<point_t> points;
    for (vtkIdType id_face = 0; id_face < m_Grid->GetNumberOfCells(); ++id_face) {
      if (isSurface(id_face, m_Grid)) {
        if (cell_code->GetValue(id_face) == bc) {
          vec3_t xc = cellCentre(m_Grid, id_face);
          EG_GET_CELL(id_face, m_Grid);
          QVector<vec3_t> xn(num_pts + 1);
          QVector<vtkIdType> idx(num_pts + 1);
          for (int i_pts = 0; i_pts < num_pts; ++i_pts) {
            m_Grid->GetPoint(pts[i_pts], xn[i_pts].data());
            idx[i_pts] = m_Part.localNode(pts[i_pts]);
          }
          xn[num_pts] = xn[0];
          idx[num_pts] = idx[0];
          for (int i_neigh = 0; i_neigh < m_Part.c2cGSize(id_face); ++i_neigh) {
            vtkIdType id_neigh = m_Part.c2cGG(id_face, i_neigh);
            if (id_neigh != -1) {
              if (cell_code->GetValue(id_neigh) != bc) {
                point_t P;
                P.x = 0.5*(xn[i_neigh] + xn[i_neigh + 1]);
                P.n = xc - xn[i_neigh];
                vec3_t v = xn[i_neigh + 1] - xn[i_neigh];
                v.normalise();
                P.n -= (P.n*v)*v;
                P.n.normalise();
                P.idx.append(idx[i_neigh]);
                P.idx.append(idx[i_neigh+1]);
                P.L = computeSearchDistance(id_face);
                points.append(P);
              }
            }
          }
        }
      }
    }
    computeFeature(points, cl_pre, m_FeatureResolution2D, 2);
  }
}

void UpdateDesiredMeshDensity::computeFeature3D(QVector<double> &cl_pre)
{
  // add mesh density radiation to 3D feature resolution
  //EG_STOPDATE("2015-06-01");

  if (m_FeatureResolution3D < 1e-3) {
    return;
  }
  CgalTriCadInterface cad(m_Grid);

  for (vtkIdType id_node = 0; id_node < m_Grid->GetNumberOfPoints(); ++id_node) {
    vec3_t n0 = m_Part.globalNormal(id_node);
    vec3_t x0;
    m_Grid->GetPoint(id_node, x0.data());
    QVector<QPair<vec3_t, vtkIdType> > inters1;
    cad.computeIntersections(x0, n0, inters1);
    QVector<QPair<vec3_t, vtkIdType> > inters2;
    cad.computeIntersections(x0, (-1)*n0, inters2);
    QVector<QPair<vec3_t, vtkIdType> > intersections = inters1 + inters2;
    double d_min = EG_LARGE_REAL;
    vtkIdType id_tri_min = -1;
    for (int i = 0; i < intersections.size(); ++i) {
      vec3_t x = intersections[i].first;
      vtkIdType id_tri = intersections[i].second;
      vec3_t n = GeometryTools::cellNormal(m_Grid, id_tri);
      n.normalise();
      vec3_t dx = x - x0;
      if (dx*n0 < 0 && n*n0 < 0) {
        double d = dx.abs();
        if (d < d_min) {
          d_min = d;
          id_tri_min = id_tri;
        }
      }
    }
    if (id_tri_min > -1) {
      double h = d_min/m_FeatureResolution3D;
      int max_topo_dist = int(ceil(m_FeatureResolution3D));
      bool topo_dist_ok = true;
      EG_GET_CELL(id_tri_min, m_Grid);
      for (int i = 0; i < num_pts; ++i) {
        int topo_dist = m_Part.computeTopoDistance(pts[i], id_node, max_topo_dist, 0);
        if (topo_dist < max_topo_dist) {
          topo_dist_ok = false;
          break;
        }
      }
      if (topo_dist_ok) {
        // the minimum, not an assignment: measured 2026-11-12 on the launcher with n = 0.5, the assignment overwrote the
        // nozzles' curvature resolution (0.061 m) with the body's diameter / n -- the max edge of 1 m -- and its ray
        // hits, moving with every iteration, fluctuated the surface by 14 %
        cl_pre[id_node] = min(cl_pre[id_node], h);
        for (int i = 0; i < num_pts; ++i) {
          cl_pre[pts[i]] = min(cl_pre[pts[i]], h);
        }
      }
    }
  }
}

void UpdateDesiredMeshDensity::collectFacetValues(QVector<double> &R_facet, QVector<double> &W)
{
  l2g_t nodes = getPartNodes();
  l2g_t cells = getPartCells();
  EG_VTKDCC(vtkIntArray, cell_code, m_Grid, "cell_code");
  R_facet.fill(EG_LARGE_REAL, nodes.size());
  W.fill(0, nodes.size());
  for (int i_cell = 0; i_cell < cells.size(); ++i_cell) {
    vtkIdType id_cell = cells[i_cell];
    if (!isSurface(id_cell, m_Grid)) {
      continue;
    }
    EG_GET_CELL(id_cell, m_Grid);
    int bc = cell_code->GetValue(id_cell);
    CadInterface *cad = GuiMainWindow::pointer()->getCadInterface(bc);
    for (int i = 0; i < num_pts; ++i) {
      int i_nodes = m_Part.localNode(pts[i]);
      R_facet[i_nodes] = min(R_facet[i_nodes], fabs(cad->getRadius(pts[i])));   // snaps the node: the width below is of the same facet
      W[i_nodes] = max(W[i_nodes], cad->getLastFacetWidth());
    }
  }
}

void UpdateDesiredMeshDensity::computeCurvatureRadii(const QVector<double> &R_facet, const QVector<double> &W, QVector<double> &R)
{
  l2g_t nodes = getPartNodes();
  l2g_t cells = getPartCells();
  EG_VTKDCC(vtkIntArray,    cell_code, m_Grid, "cell_code");
  EG_VTKDCN(vtkCharArray_t, node_type, m_Grid, "node_type");

  // the faces the normal fit may use: surface cells of the meshed patches without a feature node
  vtkIdType num_cells = m_Grid->GetNumberOfCells();
  QVector<vec3_t> face_normal(num_cells, vec3_t(0,0,0));
  QVector<vec3_t> face_centre(num_cells, vec3_t(0,0,0));
  QVector<double> face_area(num_cells, 0);
  QVector<bool>   face_in_stencil(num_cells, false);
  QVector<bool>   feature_node(m_Grid->GetNumberOfPoints(), false);
  for (vtkIdType id_node = 0; id_node < m_Grid->GetNumberOfPoints(); ++id_node) {
    feature_node[id_node] = (node_type->GetValue(id_node) != EG_SIMPLE_VERTEX);
  }
  for (int i_cell = 0; i_cell < cells.size(); ++i_cell) {
    vtkIdType id_cell = cells[i_cell];
    if (!isSurface(id_cell, m_Grid) || !m_BoundaryCodes.contains(cell_code->GetValue(id_cell))) {
      continue;
    }
    EG_GET_CELL(id_cell, m_Grid);
    bool clean = true;
    QVector<vec3_t> x(num_pts);
    for (int i = 0; i < num_pts; ++i) {
      m_Grid->GetPoint(pts[i], x[i].data());
      face_centre[id_cell] += x[i];
      if (feature_node[pts[i]]) {
        clean = false;
      }
    }
    face_centre[id_cell] *= 1.0/num_pts;
    vec3_t n(0,0,0);
    for (int i = 0; i < num_pts; ++i) {
      int j = (i + 1) % num_pts;
      vec3_t u = x[i] - face_centre[id_cell];
      vec3_t v = x[j] - face_centre[id_cell];
      n += 0.5*u.cross(v);
    }
    face_area[id_cell] = n.abs();
    if (face_area[id_cell] > 0) {
      face_normal[id_cell] = (1.0/face_area[id_cell])*n;
      face_in_stencil[id_cell] = clean;
    }
  }

  int num_fit = 0, num_line = 0, num_facet = 0;
  EG_VTKDCN(vtkIntArray, node_curvature_source, m_Grid, "node_curvature_source");
  QVector<int> node_stamp(m_Grid->GetNumberOfPoints(), -1);
  QVector<int> face_stamp(num_cells, -1);
  for (int i_nodes = 0; i_nodes < nodes.size(); ++i_nodes) {
    vtkIdType id_node = nodes[i_nodes];
    R[i_nodes] = R_facet[i_nodes];
    if (m_Fixed[id_node]) {
      continue;
    }
    bool meshed = false;
    for (int i = 0; i < m_Part.n2bcGSize(id_node); ++i) {
      if (m_BoundaryCodes.contains(m_Part.n2bcG(id_node, i))) {
        meshed = true;
        break;
      }
    }
    if (!meshed) {
      continue;
    }
    vec3_t x;
    m_Grid->GetPoint(id_node, x.data());
    double h = 0;
    int num_edges = m_Part.n2nGSize(id_node);
    for (int i = 0; i < num_edges; ++i) {
      vec3_t xn;
      m_Grid->GetPoint(m_Part.n2nGG(id_node, i), xn.data());
      h += (xn - x).abs();
    }
    if (num_edges == 0 || h <= 0) {
      continue;
    }
    h /= num_edges;
    double rho = max(3*h, 2*W[i_nodes]);
    char type = node_type->GetValue(id_node);
    double R_mesh = -1;
    int source = 0;   // node_curvature_source: 0 facet value, 1 normal fit, 2 line fit, 3 budget exhausted (facet value), 4 flat facet (no fit), 5 corner (facet value)
    if (type == EG_SIMPLE_VERTEX) {
      if (R_facet[i_nodes] < 0.5*EG_LARGE_REAL) {   // a flat facet stays flat; nothing to fit
        R_mesh = radiusFromFaceNormals(id_node, rho, face_normal, face_centre, face_area, face_in_stencil, feature_node, node_stamp, face_stamp, i_nodes);
        if (R_mesh > 0) {
          ++num_fit;
          source = 1;
        } else if (R_mesh < -1.5) {
          source = 3;
        }
      } else {
        source = 4;
      }
    } else if (type == EG_FEATURE_EDGE_VERTEX || type == EG_BOUNDARY_EDGE_VERTEX) {
      R_mesh = radiusAlongFeatureLine(id_node, rho, h);
      if (R_mesh > 0) {
        ++num_line;
        source = 2;
      }
    } else {
      source = 5;
    }
    if (R_mesh > 0) {
      R[i_nodes] = R_mesh;
    } else {
      ++num_facet;
    }
    node_curvature_source->SetValue(id_node, source);
  }
  cout << "  curvature radii: " << num_fit << " nodes from the face normals of the mesh, " << num_line
       << " along feature lines, " << num_facet << " from the input facets" << endl;
}

double UpdateDesiredMeshDensity::radiusFromFaceNormals(vtkIdType id_node, double rho, const QVector<vec3_t> &face_normal, const QVector<vec3_t> &face_centre,
                                                       const QVector<double> &face_area, const QVector<bool> &face_in_stencil, const QVector<bool> &feature_node,
                                                       QVector<int> &node_stamp, QVector<int> &face_stamp, int stamp)
{
  const int max_visited = 400;   // the budget: a stencil the floor cannot be had within is no stencil (the facet value stands)
  vec3_t x0;
  m_Grid->GetPoint(id_node, x0.data());
  vec3_t n0 = m_Part.globalNormal(id_node);
  if (!checkVector(n0) || n0.abs() < 0.5) {
    return -1;
  }
  n0.normalise();
  vec3_t t1 = n0.cross(vec3_t(1,0,0));
  if (t1.abs() < 0.1) {
    t1 = n0.cross(vec3_t(0,1,0));
  }
  t1.normalise();
  vec3_t t2 = n0.cross(t1);

  // the nodes within rho, reached without stepping on a feature node, and the clean faces around them
  // (the stamp arrays belong to the caller and mark this node's stencil with its own stamp)
  QVector<vtkIdType> queue;
  QVector<vtkIdType> faces;
  queue.reserve(max_visited);
  queue.append(id_node);
  node_stamp[id_node] = stamp;
  bool exhausted = false;
  for (int i_queue = 0; i_queue < queue.size() && !exhausted; ++i_queue) {
    vtkIdType id = queue[i_queue];
    for (int i = 0; i < m_Part.n2cGSize(id); ++i) {
      vtkIdType id_face = m_Part.n2cGG(id, i);
      if (face_stamp[id_face] != stamp && face_in_stencil[id_face] && (face_centre[id_face] - x0).abs() <= rho) {
        face_stamp[id_face] = stamp;
        faces.append(id_face);
      }
    }
    for (int i = 0; i < m_Part.n2nGSize(id); ++i) {
      vtkIdType id_neigh = m_Part.n2nGG(id, i);
      if (node_stamp[id_neigh] == stamp || feature_node[id_neigh]) {
        continue;
      }
      vec3_t xn;
      m_Grid->GetPoint(id_neigh, xn.data());
      if ((xn - x0).abs() > rho) {
        continue;
      }
      if (queue.size() >= max_visited) {
        exhausted = true;
        break;
      }
      node_stamp[id_neigh] = stamp;
      queue.append(id_neigh);
    }
  }
  if (exhausted) {
    return -2;   // the budget ran out before the floor was reached: the facet value stands
  }
  if (faces.size() < 6) {
    return -1;
  }

  // weighted least squares of (n . t1, n . t2) as linear functions of (u, v) in the tangent plane
  double M[3][3] = {{0,0,0},{0,0,0},{0,0,0}};
  double b1[3] = {0,0,0};
  double b2[3] = {0,0,0};
  foreach (vtkIdType id_face, faces) {
    vec3_t n = face_normal[id_face];
    if (n*n0 < 0.5) {
      continue;   // a folded face is no sample of the surface
    }
    vec3_t d = face_centre[id_face] - x0;
    double p[3] = { d*t1, d*t2, 1.0 };
    double a = face_area[id_face];
    double f1 = n*t1;
    double f2 = n*t2;
    for (int i = 0; i < 3; ++i) {
      for (int j = 0; j < 3; ++j) {
        M[i][j] += a*p[i]*p[j];
      }
      b1[i] += a*p[i]*f1;
      b2[i] += a*p[i]*f2;
    }
  }
  // the inverse by cofactors; a singular system (collinear centroids) gives no value
  double det =   M[0][0]*(M[1][1]*M[2][2] - M[1][2]*M[2][1])
               - M[0][1]*(M[1][0]*M[2][2] - M[1][2]*M[2][0])
               + M[0][2]*(M[1][0]*M[2][1] - M[1][1]*M[2][0]);
  double scale = max(M[0][0]*M[1][1]*M[2][2], 1e-300);
  if (fabs(det) < 1e-12*scale) {
    return -1;
  }
  double inv[3][3];
  inv[0][0] =  (M[1][1]*M[2][2] - M[1][2]*M[2][1])/det;
  inv[0][1] = -(M[0][1]*M[2][2] - M[0][2]*M[2][1])/det;
  inv[0][2] =  (M[0][1]*M[1][2] - M[0][2]*M[1][1])/det;
  inv[1][0] = -(M[1][0]*M[2][2] - M[1][2]*M[2][0])/det;
  inv[1][1] =  (M[0][0]*M[2][2] - M[0][2]*M[2][0])/det;
  inv[1][2] = -(M[0][0]*M[1][2] - M[0][2]*M[1][0])/det;
  inv[2][0] =  (M[1][0]*M[2][1] - M[1][1]*M[2][0])/det;
  inv[2][1] = -(M[0][0]*M[2][1] - M[0][1]*M[2][0])/det;
  inv[2][2] =  (M[0][0]*M[1][1] - M[0][1]*M[1][0])/det;
  double c1[2] = { inv[0][0]*b1[0] + inv[0][1]*b1[1] + inv[0][2]*b1[2], inv[1][0]*b1[0] + inv[1][1]*b1[1] + inv[1][2]*b1[2] };
  double c2[2] = { inv[0][0]*b2[0] + inv[0][1]*b2[1] + inv[0][2]*b2[2], inv[1][0]*b2[0] + inv[1][1]*b2[1] + inv[1][2]*b2[2] };
  // the shape operator, symmetrised; its eigenvalues are the principal curvatures
  double k11 = c1[0];
  double k22 = c2[1];
  double k12 = 0.5*(c1[1] + c2[0]);
  double mean = 0.5*(k11 + k22);
  double diff = 0.5*(k11 - k22);
  double root = sqrt(diff*diff + k12*k12);
  double kappa = max(fabs(mean + root), fabs(mean - root));
  if (kappa*rho < 1e-6) {
    return EG_LARGE_REAL;   // flat within the stencil
  }
  return 1.0/kappa;
}

double UpdateDesiredMeshDensity::radiusAlongFeatureLine(vtkIdType id_node, double rho, double h)
{
  EG_VTKDCN(vtkCharArray_t, node_type, m_Grid, "node_type");
  const int max_steps = 60;

  // the line edges at a node: edges typed feature or boundary edge, to nodes of a line type
  auto lineNeighbours = [this, node_type](vtkIdType id, QVector<vtkIdType> &neigh) {
    neigh.clear();
    for (int i = 0; i < m_Part.n2nGSize(id); ++i) {
      vtkIdType id_neigh = m_Part.n2nGG(id, i);
      char type = node_type->GetValue(id_neigh);
      if (type == EG_SIMPLE_VERTEX) {
        continue;
      }
      if (getEdgeType(id, id_neigh, false) != EG_SIMPLE_VERTEX) {
        neigh.append(id_neigh);
      }
    }
  };

  QVector<vtkIdType> start;
  lineNeighbours(id_node, start);
  if (start.size() != 2) {
    return -1;   // a junction, an end or a corner: no line to follow
  }

  // walk both ways: segments with their arc-length midpoint, direction and length
  QVector<double> s_mid, length;
  QVector<vec3_t> dir;
  vec3_t x0;
  m_Grid->GetPoint(id_node, x0.data());
  for (int side = 0; side < 2; ++side) {
    double sign = (side == 0) ? -1.0 : 1.0;
    vtkIdType id_prev = id_node;
    vtkIdType id_cur = start[side];
    vec3_t x_prev = x0;
    double s = 0;
    vec3_t t_prev(0,0,0);
    vec3_t t_first(0,0,0);
    for (int step = 0; step < max_steps; ++step) {
      vec3_t x_cur;
      m_Grid->GetPoint(id_cur, x_cur.data());
      vec3_t t = x_cur - x_prev;
      double L = t.abs();
      if (L <= 0) {
        break;
      }
      t *= 1.0/L;
      if (step > 0 && GeometryTools::angle(t, t_prev) > m_FeatureThresholdAngle) {
        break;   // a bend sharper than the threshold is a corner of the line, whatever the node type says
      }
      if (step == 0) {
        t_first = t;
      } else if (GeometryTools::angle(t, t_first) > m_FeatureThresholdAngle) {
        break;   // the linear fit of the direction holds for small turning only: a rim circle is sampled over +-20 degrees, not around
      }
      s_mid.append(sign*(s + 0.5*L));
      length.append(L);
      dir.append(sign*t);
      s += L;
      t_prev = t;
      if (s >= rho) {
        break;
      }
      char type = node_type->GetValue(id_cur);
      if (type == EG_FEATURE_CORNER_VERTEX || type == EG_FIXED_VERTEX) {
        break;
      }
      QVector<vtkIdType> neigh;
      lineNeighbours(id_cur, neigh);
      if (neigh.size() != 2) {
        break;
      }
      vtkIdType id_next = (neigh[0] == id_prev) ? neigh[1] : neigh[0];
      if (id_next == id_prev || id_next == id_node) {
        break;
      }
      id_prev = id_cur;
      x_prev = x_cur;
      id_cur = id_next;
    }
  }
  if (s_mid.size() < 3) {
    return -1;
  }
  double s_min = s_mid.first(), s_max = s_mid.first();
  foreach (double s, s_mid) {
    s_min = min(s_min, s);
    s_max = max(s_max, s);
  }
  if (s_max - s_min < 2*h) {
    return -1;
  }

  // weighted linear fit of the direction against the arc length: the slope is the curvature vector
  double w_sum = 0, s_mean = 0;
  vec3_t t_mean(0,0,0);
  for (int i = 0; i < s_mid.size(); ++i) {
    w_sum += length[i];
    s_mean += length[i]*s_mid[i];
    t_mean += length[i]*dir[i];
  }
  s_mean /= w_sum;
  t_mean *= 1.0/w_sum;
  double sxx = 0;
  vec3_t sxt(0,0,0);
  for (int i = 0; i < s_mid.size(); ++i) {
    double ds = s_mid[i] - s_mean;
    sxx += length[i]*ds*ds;
    sxt += length[i]*ds*(dir[i] - t_mean);
  }
  if (sxx <= 0) {
    return -1;
  }
  vec3_t c = (1.0/sxx)*sxt;
  if (t_mean.abs() > 0) {
    vec3_t t_hat = t_mean;
    t_hat.normalise();
    c -= (c*t_hat)*t_hat;
  }
  double kappa = c.abs();
  if (kappa*rho < 1e-6) {
    return EG_LARGE_REAL;   // a straight line
  }
  return 1.0/kappa;
}

void UpdateDesiredMeshDensity::readSettings()
{
  readVMD();
  QString buffer = GuiMainWindow::pointer()->getXmlSection("engrid/surface/settings").replace("\n", " ");
  QTextStream in(&buffer, QIODevice::ReadOnly);
  QString first_token;
  in >> first_token;
  bool new_format = (first_token == "v2");
  if (new_format) {
    in >> m_MaxEdgeLength;
  } else {
    m_MaxEdgeLength = first_token.toDouble();
  }
  in >> m_MinEdgeLength;
  in >> m_GrowthFactor;
  in >> m_NodesPerQuarterCircle;
  int num_bcs;
  in >> num_bcs;
  QVector<int> tmp_bcs;
  GuiMainWindow::pointer()->getAllBoundaryCodes(tmp_bcs);
  m_BoundaryCodes.clear();
  if (new_format) {
    QMap<int,int> bc_state_map;
    for (int i = 0; i < num_bcs; ++i) {
      int code, state;
      in >> code >> state;
      bc_state_map[code] = state;
    }
    foreach (int bc, tmp_bcs) {
      if (bc_state_map.value(bc, 0)) {
        m_BoundaryCodes.insert(bc);
      }
    }
  } else {
    if (num_bcs == tmp_bcs.size()) {
      foreach (int bc, tmp_bcs) {
        int check_state;
        in >> check_state;
        if (check_state == 1) {
          m_BoundaryCodes.insert(bc);
        }
      }
    }
  }
  if (!in.atEnd()) {
    in >> m_FeatureResolution2D;
    in >> m_FeatureResolution3D;
  }
}

void UpdateDesiredMeshDensity::operate()
{
  m_ELSManager.read();
  EG_VTKDCC(vtkIntArray, cell_code, m_Grid, "cell_code");
  
  if (m_OnlySurfaceCells) {
    setAllSurfaceCells();
  } else {
    setAllCells();
  }
  l2g_t  nodes = getPartNodes();
  l2g_t  cells = getPartCells();
  l2l_t  n2n   = getPartN2N();

  EG_VTKDCN(vtkDoubleArray, characteristic_length_desired,   m_Grid, "node_meshdensity_desired");
  EG_VTKDCN(vtkIntArray,    characteristic_length_specified, m_Grid, "node_specified_density");

  QVector<vec3_t> normals(cells.size(), vec3_t(0,0,0));
  QVector<vec3_t> centres(cells.size(), vec3_t(0,0,0));
  QVector<double> cl_pre(nodes.size(), 1e99);

  computeExistingLengths();
  if (m_BoundaryCodes.size() == 0) {
    return;
  }

  if (m_NodesPerQuarterCircle > 1e-3) {
    QVector<double> R_facet, W;
    collectFacetValues(R_facet, W);
    QVector<double> R(nodes.size(), 1e99);
    computeCurvatureRadii(R_facet, W, R);
    EG_VTKDCN(vtkDoubleArray, node_curvature_radius, m_Grid, "node_curvature_radius");
    for (int i_nodes = 0; i_nodes < nodes.size(); ++i_nodes) {
      if (cl_pre[i_nodes] == 0) {
        EG_BUG;
      }
      node_curvature_radius->SetValue(nodes[i_nodes], R[i_nodes]);
      cl_pre[i_nodes] = max(m_MinEdgeLength, min(cl_pre[i_nodes], 0.5*R[i_nodes]*M_PI/m_NodesPerQuarterCircle));
    }
  }

  // cells across branches
  computeFeature2D(cl_pre);
  computeFeature3D(cl_pre);

  // set everything to desired mesh density and find maximal mesh-density
  double cl_min = 1e99;
  int i_nodes_min = -1;
  for (int i_nodes = 0; i_nodes < nodes.size(); ++i_nodes) {
    vtkIdType id_node = nodes[i_nodes];
    double cl = m_MaxEdgeLength;
    if (m_BoundaryCodes.size() > 0) {
      int idx = characteristic_length_specified->GetValue(id_node);
      if ((idx >= 0) && (idx < m_VMDvector.size())) {
        cl = m_VMDvector[idx].density;
      }
    }
    if (m_Fixed[id_node]) {
      cl = characteristic_length_desired->GetValue(id_node);
    }
    cl = min(cl_pre[i_nodes], cl);
    vec3_t x;
    m_Grid->GetPoint(id_node, x.data());
    double cl_src = m_ELSManager.minEdgeLength(x);
    if (cl_src > 0) {
      cl = min(cl, cl_src);
    }
    
    cl = max(m_MinEdgeLength, cl);

    if(cl == 0) {
      EG_BUG;
    }
    characteristic_length_desired->SetValue(id_node, cl);
    
    if (cl < cl_min) {
      for (int i = 0; i < m_Part.n2bcGSize(id_node); ++i) {
        if (m_BoundaryCodes.contains(m_Part.n2bcG(id_node, i))) {
          cl_min = cl;
          i_nodes_min = i_nodes;
          break;
        }
      }
    }
  }
  if (i_nodes_min == -1) {
    EG_ERR_RETURN("There are no edges that need improving.")
  }


  if (m_Relaxation) {

    // start from smallest characteristic length and loop as long as nodes are updated
    int num_updated = 0;

    do {
      num_updated = 0;
      for (int i_nodes = 0; i_nodes < nodes.size(); ++i_nodes) {
        double cli = characteristic_length_desired->GetValue(nodes[i_nodes]);
        if (cli <= cl_min) {
          vec3_t xi;
          m_Grid->GetPoint(nodes[i_nodes], xi.data());
          for (int j = 0; j < n2n[i_nodes].size(); ++j) {
            int j_nodes = n2n[i_nodes][j];
            double clj = characteristic_length_desired->GetValue(nodes[j_nodes]);
            if (clj > cli && clj > cl_min) {
              vec3_t xj;
              m_Grid->GetPoint(nodes[j_nodes], xj.data());
              ++num_updated;
              double L_new = min(m_MaxEdgeLength, cli * m_GrowthFactor);
              if (!m_Fixed[nodes[j_nodes]]) {

                double cl_min = min(characteristic_length_desired->GetValue(nodes[j_nodes]), L_new);
                if(cl_min==0) {
                  qWarning()<<"m_MaxEdgeLength="<<m_MaxEdgeLength;
                  qWarning()<<"cli="<<cli;
                  qWarning()<<"m_GrowthFactor="<<m_GrowthFactor;
                  qWarning()<<"characteristic_length_desired->GetValue(nodes[j_nodes])="<<characteristic_length_desired->GetValue(nodes[j_nodes]);
                  qWarning()<<"L_new="<<L_new;
                  EG_BUG;
                }
                characteristic_length_desired->SetValue(nodes[j_nodes], cl_min);

              }
            }
          }
        }
      }
      cl_min *= m_GrowthFactor;
    } while (num_updated > 0);
  }
}
