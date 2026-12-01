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
#include "cadinterface.h"

#include <QTextStream>
#include <QFile>

CadInterface::CadInterface()
{
  m_FPartShared = NULL;
  m_LastRadius = EG_LARGE_REAL;
  m_LastFacetWidth = 0;
  QFile file(":/resources/misc/raysphere_fine.dat");
  //QFile file(":/resources/misc/raysphere.dat");
  //QFile file(":/resources/misc/raysphere_coarse.dat");
  file.open(QIODevice::ReadOnly);
  QTextStream s(&file);
  int N;
  s >> N;
  m_RayPoints.resize(N);
  for (int i = 0; i < N; ++i) {
    for (int j = 0; j < 3; ++j) {
      s >> m_RayPoints[i][j];
    }
    m_RayPoints[i].normalise();
  }
  m_LastRadius = 1e99;
  m_LastNormal = vec3_t(0,0,0);
  setName("generic CAD interface");
  m_ShootRayImplemented = false;
  getSet("surface meshing", "critical length for node snapping", 0.1, m_CriticalSnapLength);
}

void CadInterface::setForegroundGrid(vtkUnstructuredGrid *grid)
{
  m_FGrid = grid;
  m_FPartShared = NULL;
  m_FPart.trackGrid(m_FGrid);
}

void CadInterface::setForegroundPartition(MeshPartition *part)
{
  m_FGrid = part->getGrid();
  m_FPartShared = part;
}



vec3_t CadInterface::snap(vec3_t x, bool correct_curvature)

{
  double L_best = 1e99;
  double r_best;
  vec3_t x_best;
  vec3_t n_best;
  bool no_hit = true;
  foreach (vec3_t x_ray, m_RayPoints) {
    double r_hit;
    vec3_t x_hit;
    vec3_t n_hit;
    vec3_t v = x_ray;

    // standard ray
    if (shootRay(x, v, x_hit, n_hit, r_hit) != Miss) {
      double L = (x_hit - x).abs();
      if (L < L_best) {
        x_best = x_hit;
        n_best = n_hit;
        r_best = r_hit;
        L_best = L;
        no_hit = false;
      }
      v = n_hit;

      // shoot a "far-side return ray" ...
      if (shootRay(x_hit, -1*x_ray, x_hit, n_hit, r_hit)) {
        double L = (x_hit - x).abs();
        if (L < L_best) {
          x_best = x_hit;
          n_best = n_hit;
          r_best = r_hit;
          L_best = L;
          no_hit = false;
        }
      }

      // re-shoot standard ray with surface normal
      if (shootRay(x, v, x_hit, n_hit, r_hit) != Miss) {
        double L = (x_hit - x).abs();
        if (L < L_best) {
          x_best = x_hit;
          n_best = n_hit;
          r_best = r_hit;
          L_best = L;
          no_hit = false;
        }
      }

      // re-shoot standard ray with surface normal in opposite direction
      v *= -1;
      if (shootRay(x, v, x_hit, n_hit, r_hit) != Miss) {
        double L = (x_hit - x).abs();
        if (L < L_best) {
          x_best = x_hit;
          n_best = n_hit;
          r_best = r_hit;
          L_best = L;
          no_hit = false;
        }
      }

    }
  }
  if (no_hit) {
    EG_BUG;
  }

  if (correct_curvature) {
    x_best = correctCurvature(x_best);
  }

  m_LastNormal = n_best;
  m_LastRadius = r_best;
  return x_best;
}

vec3_t CadInterface::snapNode(vtkIdType id_node, bool correct_curvature)
{
  vec3_t x;
  m_FGrid->GetPoint(id_node, x.data());
  return snapNode(id_node, x, correct_curvature);
}

vec3_t CadInterface::snapNode(vtkIdType id_node, vec3_t x, bool correct_curvature)
{
  vec3_t n = fpart().globalNormal(id_node);
  vec3_t x_proj;
  if (shootRayAvailable()) {
    projectNode(id_node, x, n, false, correct_curvature);
  } else {
    snap(x, correct_curvature);
  }
  double L_crit = m_CriticalSnapLength*fpart().getMinSurfaceStencilEdgeLength(id_node);
  if ((x - x_proj).abs() < L_crit) {
    return x_proj;
  }
  return snap(x, correct_curvature);
}

void CadInterface::notImplemented()
{
  QString msg;
  msg += "The functionality you are trying cannot be provided by the current CAD interface.\n";
  msg += "You are using a \"" + name() + "\"";
  EG_ERR_RETURN(msg);
}


vec3_t CadInterface::project(vec3_t x, vec3_t v, bool strict_direction, bool correct_curvature)
{
  if (!checkVector(v)) {
    return x;
  }
  vec3_t x_proj = x;
  m_LastNormal = v;
  m_LastRadius = 1e10;

  vec3_t x_hit1, n_hit1, x_hit2, n_hit2;
  double r_hit1, r_hit2;
  CadInterface::HitType hit_type1, hit_type2;

  hit_type1 = shootRay(x, v, x_hit1, n_hit1, r_hit1);
  if (hit_type1 == CadInterface::Miss && !strict_direction) {
    v *= -1;
    hit_type1 = shootRay(x, v, x_hit1, n_hit1, r_hit1);
  }
  if (hit_type1 == CadInterface::Miss) {
    m_Failed = true;
    return x;
  }
  m_Failed = false;
  v *= -1;
  x_proj = x_hit1;
  m_LastNormal = n_hit1;
  m_LastRadius = r_hit1;
  if (!strict_direction) {
    hit_type2 = shootRay(x_hit1, v, x_hit2, n_hit2, r_hit2);
    if (hit_type2 != CadInterface::Miss) {
      if ((x - x_hit2).abs() < (x - x_hit1).abs()) {
        x_proj = x_hit2;
        m_LastNormal = n_hit2;
        m_LastRadius = r_hit2;
      }
    }
  }

  if (correct_curvature) {
    x_proj = correctCurvature(x_proj);
  }

  return x_proj;
}

vec3_t CadInterface::projectNode(vtkIdType, vec3_t x, vec3_t v, bool strict_direction, bool correct_curvature)
{
  return project(x, v, strict_direction, correct_curvature);
}

vec3_t CadInterface::projectNode(vtkIdType id_node, vec3_t x, bool strict_direction, bool correct_curvature)
{
  vec3_t v = fpart().globalNormal(id_node);
  if (!checkVector(v)) {
    cout << "vector defect (id_node=" << id_node << ")" << endl;
    return x;
  }
  return projectNode(id_node, x, v, strict_direction, correct_curvature);
}

vec3_t CadInterface::projectNode(vtkIdType id_node, bool strict_direction, bool correct_curvature)
{
  vec3_t x;
  m_FGrid->GetPoint(id_node, x.data());
  return projectNode(id_node, x, strict_direction, correct_curvature);
}

void CadInterface::barycentricWeights(vec3_t a, vec3_t b, vec3_t c, vec3_t x, double *w)
{
  vec3_t v0 = b - a;
  vec3_t v1 = c - a;
  vec3_t v2 = x - a;
  double d00 = v0*v0;
  double d01 = v0*v1;
  double d11 = v1*v1;
  double d20 = v2*v0;
  double d21 = v2*v1;
  double denom = d00*d11 - d01*d01;
  if (denom <= 1e-30*max(d00*d11, 1e-300)) {
    w[0] = w[1] = w[2] = 1.0/3.0;   // a degenerate triangle: no direction to interpolate along
    return;
  }
  w[1] = (d11*d20 - d01*d21)/denom;
  w[2] = (d00*d21 - d01*d20)/denom;
  w[0] = 1 - w[1] - w[2];
  double sum = 0;
  for (int i = 0; i < 3; ++i) {
    w[i] = max(0.0, w[i]);
    sum += w[i];
  }
  if (sum <= 0) {
    w[0] = w[1] = w[2] = 1.0/3.0;
  } else {
    for (int i = 0; i < 3; ++i) {
      w[i] /= sum;
    }
  }
}

double CadInterface::interpolateRadius(const double *R, const double *w)
{
  double kappa = 0;
  for (int i = 0; i < 3; ++i) {
    if (R[i] < 0.5*EG_LARGE_REAL && R[i] > 0) {
      kappa += w[i]/R[i];
    }
  }
  if (kappa <= 0) {
    return EG_LARGE_REAL;
  }
  return 1.0/kappa;
}

void CadInterface::computeFacetCurvature(vtkUnstructuredGrid *grid, MeshPartition &part, double feature_angle,
                                         QVector<double> &corner_radius, QVector<double> &facet_width)
{
  vtkIdType num_cells = grid->GetNumberOfCells();
  vtkIdType num_nodes = grid->GetNumberOfPoints();
  corner_radius.fill(EG_LARGE_REAL, 3*num_cells);
  facet_width.fill(0, num_cells);

  // unit normals, areas, centroids and widths of the faces
  QVector<vec3_t> normal(num_cells, vec3_t(0,0,0));
  QVector<vec3_t> centre(num_cells, vec3_t(0,0,0));
  QVector<double> area(num_cells, 0);
  for (vtkIdType id_cell = 0; id_cell < num_cells; ++id_cell) {
    EG_GET_CELL(id_cell, grid);
    if (type_cell != VTK_TRIANGLE && type_cell != VTK_QUAD && type_cell != VTK_POLYGON) {
      continue;
    }
    if (num_pts < 3) {
      continue;
    }
    QVector<vec3_t> x(num_pts);
    for (int i = 0; i < num_pts; ++i) {
      grid->GetPoint(pts[i], x[i].data());
      centre[id_cell] += x[i];
    }
    centre[id_cell] *= 1.0/num_pts;
    vec3_t n(0,0,0);
    for (int i = 0; i < num_pts; ++i) {
      int j = (i + 1) % num_pts;
      vec3_t u = x[i] - centre[id_cell];
      vec3_t v = x[j] - centre[id_cell];
      n += 0.5*u.cross(v);
    }
    area[id_cell] = n.abs();
    if (area[id_cell] > 0) {
      n *= 1.0/area[id_cell];
      normal[id_cell] = n;
    }
  }

  // the edges with two faces, each once, with the dihedral angle
  struct edge_t { vtkIdType node1, node2, face1, face2; double theta; };
  QVector<edge_t> edges;
  for (vtkIdType id_node = 0; id_node < num_nodes; ++id_node) {
    for (int i = 0; i < part.n2nGSize(id_node); ++i) {
      vtkIdType id_neigh = part.n2nGG(id_node, i);
      if (id_neigh < id_node) {
        continue;
      }
      QVector<vtkIdType> faces;
      part.getEdgeFaces(id_node, id_neigh, faces);
      if (faces.size() != 2) {
        continue;   // an open edge or a non-manifold edge: a sector boundary without curvature
      }
      if (area[faces[0]] <= 0 || area[faces[1]] <= 0) {
        continue;
      }
      edge_t e;
      e.node1 = id_node;
      e.node2 = id_neigh;
      e.face1 = faces[0];
      e.face2 = faces[1];
      e.theta = acos(max(-1.0, min(1.0, normal[faces[0]]*normal[faces[1]])));
      edges.append(e);
    }
  }

  // the coplanar regions of the input: a flat strip tiled by many triangles (an exporter's or an earlier mesher's)
  // is one facet as far as the stencil floor of the curvature estimate on the mesh is concerned
  QVector<int> region(num_cells);
  for (vtkIdType id_cell = 0; id_cell < num_cells; ++id_cell) {
    region[id_cell] = id_cell;
  }
  auto regionRoot = [&region](int i) {
    while (region[i] != i) {
      region[i] = region[region[i]];
      i = region[i];
    }
    return i;
  };
  foreach (const edge_t &e, edges) {
    if (e.theta < 1e-3) {   // 0.06 degrees: snapped nodes are coplanar to 1e-8, a 1000-gon turns 6e-3 per edge
      int r1 = regionRoot(e.face1);
      int r2 = regionRoot(e.face2);
      if (r1 != r2) {
        region[r2] = r1;
      }
    }
  }
  // the width of a region: its extent along the minor axis of its nodes in the plane (a strip: its width; a
  // single long triangle: its height; a disc: its diameter)
  {
    QVector<double> sx(num_cells, 0), sy(num_cells, 0), sxx(num_cells, 0), sxy(num_cells, 0), syy(num_cells, 0);
    QVector<int>    count(num_cells, 0);
    QVector<vtkIdType> mark(num_nodes, -1);
    QVector<vec3_t> t1(num_cells), t2(num_cells);
    for (vtkIdType id_cell = 0; id_cell < num_cells; ++id_cell) {
      if (area[id_cell] <= 0) {
        continue;
      }
      int r = regionRoot(id_cell);
      if (count[r] == 0) {
        vec3_t n = normal[r];
        t1[r] = n.cross(vec3_t(1,0,0));
        if (t1[r].abs() < 0.1) {
          t1[r] = n.cross(vec3_t(0,1,0));
        }
        t1[r].normalise();
        t2[r] = n.cross(t1[r]);
      }
      EG_GET_CELL(id_cell, grid);
      for (int i = 0; i < num_pts; ++i) {
        if (mark[pts[i]] == r) {
          continue;
        }
        mark[pts[i]] = r;
        vec3_t x;
        grid->GetPoint(pts[i], x.data());
        double u = x*t1[r];
        double v = x*t2[r];
        sx[r] += u;
        sy[r] += v;
        sxx[r] += u*u;
        sxy[r] += u*v;
        syy[r] += v*v;
        ++count[r];
      }
    }
    QVector<double> cphi(num_cells, 1), sphi(num_cells, 0), u_min(num_cells, EG_LARGE_REAL), u_max(num_cells, -EG_LARGE_REAL),
                    v_min(num_cells, EG_LARGE_REAL), v_max(num_cells, -EG_LARGE_REAL);
    for (vtkIdType r = 0; r < num_cells; ++r) {
      if (count[r] == 0) {
        continue;
      }
      double mu = sx[r]/count[r];
      double mv = sy[r]/count[r];
      double c11 = sxx[r]/count[r] - mu*mu;
      double c22 = syy[r]/count[r] - mv*mv;
      double c12 = sxy[r]/count[r] - mu*mv;
      double phi = 0.5*atan2(2*c12, c11 - c22);   // the major axis of the covariance in the plane
      cphi[r] = cos(phi);
      sphi[r] = sin(phi);
    }
    mark.fill(-1);
    for (vtkIdType id_cell = 0; id_cell < num_cells; ++id_cell) {
      if (area[id_cell] <= 0) {
        continue;
      }
      int r = regionRoot(id_cell);
      EG_GET_CELL(id_cell, grid);
      for (int i = 0; i < num_pts; ++i) {
        if (mark[pts[i]] == r) {
          continue;
        }
        mark[pts[i]] = r;
        vec3_t x;
        grid->GetPoint(pts[i], x.data());
        double u = x*t1[r];
        double v = x*t2[r];
        double a =  cphi[r]*u + sphi[r]*v;
        double b = -sphi[r]*u + cphi[r]*v;
        u_min[r] = min(u_min[r], a);
        u_max[r] = max(u_max[r], a);
        v_min[r] = min(v_min[r], b);
        v_max[r] = max(v_max[r], b);
      }
    }
    for (vtkIdType id_cell = 0; id_cell < num_cells; ++id_cell) {
      if (area[id_cell] <= 0) {
        continue;
      }
      int r = regionRoot(id_cell);
      facet_width[id_cell] = min(u_max[r] - u_min[r], v_max[r] - v_min[r]);
    }
    // a triangle straddling two strips is a region of its own: it takes the width of its neighbours across the
    // edges which are not creases (never across a crease -- a base plate's width stays off the wall)
    QVector<double> width_adj(facet_width);
    foreach (const edge_t &e, edges) {
      if (e.theta < feature_angle) {
        width_adj[e.face1] = max(width_adj[e.face1], facet_width[e.face2]);
        width_adj[e.face2] = max(width_adj[e.face2], facet_width[e.face1]);
      }
    }
    facet_width = width_adj;
  }

  // the nodes of every coplanar region (for the width of a region across a crease), and the node coordinates
  QVector<QVector<vtkIdType> > region_nodes(num_cells);
  QVector<vec3_t> xnode(num_nodes);
  for (vtkIdType id_node = 0; id_node < num_nodes; ++id_node) {
    grid->GetPoint(id_node, xnode[id_node].data());
  }
  {
    QVector<vtkIdType> mark(num_nodes, -1);
    for (vtkIdType id_cell = 0; id_cell < num_cells; ++id_cell) {
      if (area[id_cell] <= 0) {
        continue;
      }
      int r = regionRoot(id_cell);
      EG_GET_CELL(id_cell, grid);
      for (int i = 0; i < num_pts; ++i) {
        if (mark[pts[i]] != r) {
          mark[pts[i]] = r;
          region_nodes[r].append(pts[i]);
        }
      }
    }
  }

  // per node: the sectors of its faces (joined across edges which are not creases) and the smallest radius of each
  QVector<QVector<int> > node_edges(num_nodes);
  QVector<int> num_sectors(num_nodes, 0);
  for (int i = 0; i < edges.size(); ++i) {
    node_edges[edges[i].node1].append(i);
    node_edges[edges[i].node2].append(i);
  }
  for (vtkIdType id_node = 0; id_node < num_nodes; ++id_node) {
    int num_faces = part.n2cGSize(id_node);
    if (num_faces == 0) {
      continue;
    }
    QMap<vtkIdType,int> local;   // face -> local index
    QVector<int> parent(num_faces);
    QVector<double> R_sector(num_faces, EG_LARGE_REAL);
    for (int i = 0; i < num_faces; ++i) {
      local[part.n2cGG(id_node, i)] = i;
      parent[i] = i;
    }
    auto root = [&parent](int i) {
      while (parent[i] != i) {
        parent[i] = parent[parent[i]];
        i = parent[i];
      }
      return i;
    };
    vec3_t x1;
    grid->GetPoint(id_node, x1.data());
    foreach (int i_edge, node_edges[id_node]) {
      const edge_t &edge = edges[i_edge];
      if (!local.contains(edge.face1) || !local.contains(edge.face2)) {
        continue;
      }
      double theta = edge.theta;
      if (theta >= feature_angle) {
        continue;   // a crease: the feature rules resolve it, it carries no curvature and separates the sectors
      }
      int r0 = root(local[edge.face1]);
      int r1 = root(local[edge.face2]);
      if (r0 != r1) {
        parent[r1] = r0;
        R_sector[r0] = min(R_sector[r0], R_sector[r1]);
      }
      if (theta < 1e-6) {
        continue;   // coplanar: flat across this edge
      }
      vtkIdType id_neigh = (edge.node1 == id_node) ? edge.node2 : edge.node1;
      vec3_t x2;
      grid->GetPoint(id_neigh, x2.data());
      vec3_t e = x2 - x1;
      double L = e.abs();
      if (L <= 0) {
        continue;
      }
      e *= 1.0/L;
      // the radius across this edge at this end of it: the mean width of the two coplanar regions on its sides over
      // the angle they turn (a facet is a chord, the two touch the surface half a width from the edge). The width of a
      // region is the farthest of its nodes within 45 degrees of the in-plane perpendicular from this node. Measured
      // 2026-11-12 on the merged launcher (0.1 m triangles on 0.29 m strips, single triangles straddling the creases
      // where the fins were merged in): the triangle's own height gave R = 0.44 m, a straddler's own width over its
      // half angle 0.29 … 0.40 m, for the 1.5 m stage -- and where the fit on the mesh ran out of its budget those
      // values stood and refined 6 m of the stage to 0.047 m instead of 0.117 m. With the two-sided mean a straddler
      // reads (0.05 + 0.29) / 2 over its half angle, +17 % at worst; a long facet whose far vertex sits at the other
      // end of the edge contributes nothing at this one, the other side stands alone (as before).
      vtkIdType faces[2] = { edge.face1, edge.face2 };
      double w_sum = 0;
      int n_w = 0;
      for (int k = 0; k < 2; ++k) {
        vtkIdType id_face = faces[k];
        vec3_t p = normal[id_face].cross(e);
        if ((centre[id_face] - x1)*p < 0) {
          p *= -1;
        }
        double w = 0;
        foreach (vtkIdType id_q, region_nodes[regionRoot(id_face)]) {
          vec3_t dq = xnode[id_q] - x1;
          double a = dq*p;
          if (a > w && fabs(dq*e) <= a) {
            w = a;
          }
        }
        if (w > 0) {
          w_sum += w;
          ++n_w;
        }
      }
      if (n_w > 0) {
        R_sector[r0] = min(R_sector[r0], (w_sum/n_w)/theta);
      }
    }
    for (int i = 0; i < num_faces; ++i) {
      if (root(i) == i) {
        ++num_sectors[id_node];
      }
      vtkIdType id_face = part.n2cGG(id_node, i);
      EG_GET_CELL(id_face, grid);
      for (int j = 0; j < num_pts && j < 3; ++j) {
        if (pts[j] == id_node) {
          corner_radius[3*id_face + j] = R_sector[root(i)];
        }
      }
    }
  }

  // the interior corners of a tiled region (no crease at their node) carry the region's smallest radius: a strip
  // tiled by many triangles is one facet, its curvature belongs to all of it and not only to its rims (measured
  // 2026-11-12: 6 % of the merged launcher's S1 nodes read "flat" and took no curvature rule of their own)
  {
    QVector<double> region_R(num_cells, EG_LARGE_REAL);
    for (vtkIdType id_cell = 0; id_cell < num_cells; ++id_cell) {
      if (area[id_cell] <= 0) {
        continue;
      }
      int r = regionRoot(id_cell);
      for (int j = 0; j < 3; ++j) {
        region_R[r] = min(region_R[r], corner_radius[3*id_cell + j]);
      }
    }
    for (vtkIdType id_cell = 0; id_cell < num_cells; ++id_cell) {
      if (area[id_cell] <= 0) {
        continue;
      }
      int r = regionRoot(id_cell);
      for (int j = 0; j < 3; ++j) {
        if (corner_radius[3*id_cell + j] >= 0.5*EG_LARGE_REAL) {
          corner_radius[3*id_cell + j] = region_R[r];
        }
      }
    }
  }

  // The fit on the input facets (2026-11-12). The edge values above are local: where an exporter or a merge left
  // small facets at small angles to each other -- the merged launcher's stage next to its fin roots, slivers
  // straddling the 32-gon creases -- they read 0.3 … 0.5 m for a 1.5 m stage, and whenever the fit on the evolving
  // mesh cannot be had (its stencil of 2 W exceeds its budget once the mesh near a thin fin is 20 … 50 mm) that
  // value stood and refined 6 m of the stage three times too fine. So every input node of a single sector (no crease
  // of the feature angle at it, no open, non-manifold or code-boundary edge) gets the same fit the mesh gets: the
  // normals of the facets within rho = max(3 h, 2 W) of it, reached without stepping on a feature node, as a linear
  // field in its tangent plane, area-weighted; the slivers weigh nothing against the strips. Where the fit cannot be
  // had (budget, fewer than six faces, singular) the edge value stays.
  {
    vtkIntArray *cell_code = vtkIntArray::SafeDownCast(grid->GetCellData()->GetArray("cell_code"));
    QVector<bool> feature(num_nodes, false);
    for (vtkIdType id_node = 0; id_node < num_nodes; ++id_node) {
      for (int i = 0; i < part.n2nGSize(id_node); ++i) {
        vtkIdType id_neigh = part.n2nGG(id_node, i);
        if (id_neigh < id_node) {
          continue;
        }
        QVector<vtkIdType> faces;
        part.getEdgeFaces(id_node, id_neigh, faces);
        bool is_feature = (faces.size() != 2);
        if (!is_feature) {
          if (area[faces[0]] <= 0 || area[faces[1]] <= 0) {
            is_feature = true;
          } else if (acos(max(-1.0, min(1.0, normal[faces[0]]*normal[faces[1]]))) >= feature_angle) {
            is_feature = true;
          } else if (cell_code && cell_code->GetValue(faces[0]) != cell_code->GetValue(faces[1])) {
            is_feature = true;
          }
        }
        if (is_feature) {
          feature[id_node] = true;
          feature[id_neigh] = true;
        }
      }
    }
    QVector<bool> face_clean(num_cells, false);
    for (vtkIdType id_cell = 0; id_cell < num_cells; ++id_cell) {
      if (area[id_cell] <= 0) {
        continue;
      }
      EG_GET_CELL(id_cell, grid);
      bool clean = true;
      for (int i = 0; i < num_pts; ++i) {
        if (feature[pts[i]]) {
          clean = false;
        }
      }
      face_clean[id_cell] = clean;
    }
    const int max_visited = 400;
    QVector<int> node_stamp(num_nodes, -1);
    QVector<int> face_stamp(num_cells, -1);
    QVector<vtkIdType> queue, faces;
    queue.reserve(max_visited);
    int num_fitted = 0, num_kept = 0;
    for (vtkIdType id_node = 0; id_node < num_nodes; ++id_node) {
      int num_faces = part.n2cGSize(id_node);
      if (num_faces == 0 || feature[id_node] || num_sectors[id_node] != 1) {
        continue;
      }
      // the node's normal, mean edge length and facet width
      vec3_t n0(0,0,0);
      double W = 0;
      bool flat_edge_value = true;
      for (int i = 0; i < num_faces; ++i) {
        vtkIdType id_face = part.n2cGG(id_node, i);
        n0 += area[id_face]*normal[id_face];
        W = max(W, facet_width[id_face]);
        EG_GET_CELL(id_face, grid);
        for (int j = 0; j < num_pts && j < 3; ++j) {
          if (pts[j] == id_node && corner_radius[3*id_face + j] < 0.5*EG_LARGE_REAL) {
            flat_edge_value = false;
          }
        }
      }
      if (flat_edge_value) {
        continue;   // a flat facet stays flat; nothing to fit
      }
      if (n0.abs() <= 0) {
        continue;
      }
      n0.normalise();
      vec3_t x0 = xnode[id_node];
      double h = 0;
      int num_edges = part.n2nGSize(id_node);
      for (int i = 0; i < num_edges; ++i) {
        h += (xnode[part.n2nGG(id_node, i)] - x0).abs();
      }
      if (num_edges == 0 || h <= 0) {
        continue;
      }
      h /= num_edges;
      double rho = max(3*h, 2*W);
      vec3_t t1 = n0.cross(vec3_t(1,0,0));
      if (t1.abs() < 0.1) {
        t1 = n0.cross(vec3_t(0,1,0));
      }
      t1.normalise();
      vec3_t t2 = n0.cross(t1);

      // the stencil: nodes within rho reached without a feature node, the clean faces around them
      int stamp = id_node;
      queue.clear();
      faces.clear();
      queue.append(id_node);
      node_stamp[id_node] = stamp;
      bool exhausted = false;
      for (int i_queue = 0; i_queue < queue.size() && !exhausted; ++i_queue) {
        vtkIdType id = queue[i_queue];
        for (int i = 0; i < part.n2cGSize(id); ++i) {
          vtkIdType id_face = part.n2cGG(id, i);
          if (face_stamp[id_face] != stamp && face_clean[id_face] && (centre[id_face] - x0).abs() <= rho) {
            face_stamp[id_face] = stamp;
            faces.append(id_face);
          }
        }
        for (int i = 0; i < part.n2nGSize(id); ++i) {
          vtkIdType id_neigh = part.n2nGG(id, i);
          if (node_stamp[id_neigh] == stamp || feature[id_neigh]) {
            continue;
          }
          if ((xnode[id_neigh] - x0).abs() > rho) {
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
      if (exhausted || faces.size() < 6) {
        ++num_kept;
        continue;
      }

      // weighted least squares of (n . t1, n . t2) as linear functions of (u, v) in the tangent plane
      double M[3][3] = {{0,0,0},{0,0,0},{0,0,0}};
      double b1[3] = {0,0,0};
      double b2[3] = {0,0,0};
      foreach (vtkIdType id_face, faces) {
        vec3_t n = normal[id_face];
        if (n*n0 < 0.5) {
          continue;
        }
        vec3_t d = centre[id_face] - x0;
        double pw[3] = { d*t1, d*t2, 1.0 };
        double a = area[id_face];
        double f1 = n*t1;
        double f2 = n*t2;
        for (int i = 0; i < 3; ++i) {
          for (int j = 0; j < 3; ++j) {
            M[i][j] += a*pw[i]*pw[j];
          }
          b1[i] += a*pw[i]*f1;
          b2[i] += a*pw[i]*f2;
        }
      }
      double det =   M[0][0]*(M[1][1]*M[2][2] - M[1][2]*M[2][1])
                   - M[0][1]*(M[1][0]*M[2][2] - M[1][2]*M[2][0])
                   + M[0][2]*(M[1][0]*M[2][1] - M[1][1]*M[2][0]);
      double scale = max(M[0][0]*M[1][1]*M[2][2], 1e-300);
      if (fabs(det) < 1e-12*scale) {
        ++num_kept;
        continue;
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
      double k11 = c1[0];
      double k22 = c2[1];
      double k12 = 0.5*(c1[1] + c2[0]);
      double mean = 0.5*(k11 + k22);
      double diff = 0.5*(k11 - k22);
      double root = sqrt(diff*diff + k12*k12);
      double kappa = max(fabs(mean + root), fabs(mean - root));
      double R_fit = (kappa*rho < 1e-6) ? EG_LARGE_REAL : 1.0/kappa;
      for (int i = 0; i < num_faces; ++i) {
        vtkIdType id_face = part.n2cGG(id_node, i);
        EG_GET_CELL(id_face, grid);
        for (int j = 0; j < num_pts && j < 3; ++j) {
          if (pts[j] == id_node) {
            corner_radius[3*id_face + j] = R_fit;
          }
        }
      }
      ++num_fitted;
    }
    cout << "  facet curvature: " << num_fitted << " input nodes from a fit of the facet normals, " << num_kept
         << " kept their edge value (stencil not available)" << endl;
  }
}

double CadInterface::getRadius(vtkIdType id_node)
{
  vec3_t x;
  m_FGrid->GetPoint(id_node, x.data());
  snapNode(id_node, x, false);
  return m_LastRadius;
}

CadInterface::HitType CadInterface::shootRay(vec3_t, vec3_t, vec3_t&, vec3_t&, double&)
{
  notImplemented();
  return Miss;
}
