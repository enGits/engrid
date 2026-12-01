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
#include "terminateshelllayer.h"
#include "guimainwindow.h"
#include "geometrytools.h"
#include "deletestraynodes.h"

#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/Constrained_Delaunay_triangulation_2.h>
#include <CGAL/Triangulation_vertex_base_with_info_2.h>

#include <vtkCellData.h>
#include <vtkPointData.h>
#include <vtkIntArray.h>
#include <vtkDoubleArray.h>
#include <vtkPolyData.h>
#include <vtkPoints.h>
#include <vtkCellArray.h>
#include <vtkSmartPointer.h>
#include <vtkXMLPolyDataWriter.h>
#include <QDir>
#include <QFileInfo>

#include <QElapsedTimer>
#include <QTextStream>

#include <unordered_map>
#include <map>
#include <set>
#include <vector>
#include <array>
#include <cmath>
#include <algorithm>
#include <iostream>

using namespace GeometryTools;

namespace {

typedef CGAL::Exact_predicates_inexact_constructions_kernel                               K2;
typedef CGAL::Triangulation_vertex_base_with_info_2<vtkIdType, K2>                        Vb;
typedef CGAL::Constrained_triangulation_face_base_2<K2>                                   Fb;
typedef CGAL::Triangulation_data_structure_2<Vb, Fb>                                      TDS;
typedef CGAL::Constrained_Delaunay_triangulation_2<K2, TDS, CGAL::Exact_predicates_tag>   CDT;
typedef CDT::Point                                                                        Point2;

struct uv_t { double u, v; };

// the normal of the triangle (a, b, c), twice its area long
inline vec3_t faceNormalVector(const vec3_t &a, const vec3_t &b, const vec3_t &c)
{
  vec3_t u = b - a, v = c - a;
  return u.cross(v);
}

// twice the signed area of (a, b, c)
inline double orient2(const uv_t &a, const uv_t &b, const uv_t &c)
{
  return (b.u - a.u)*(c.v - a.v) - (b.v - a.v)*(c.u - a.u);
}

// p inside the triangle (a, b, c) or on its boundary, any winding; eps on the edge functions (an area)
inline bool inTriangle(const uv_t &p, const uv_t &a, const uv_t &b, const uv_t &c, double eps)
{
  double d1 = orient2(a, b, p), d2 = orient2(b, c, p), d3 = orient2(c, a, p);
  bool neg = (d1 < -eps) || (d2 < -eps) || (d3 < -eps);
  bool pos = (d1 >  eps) || (d2 >  eps) || (d3 >  eps);
  return !(neg && pos);
}

// the open segments (a, b) and (c, d) cross each other
inline bool properCross(const uv_t &a, const uv_t &b, const uv_t &c, const uv_t &d, double eps)
{
  double d1 = orient2(c, d, a), d2 = orient2(c, d, b), d3 = orient2(a, b, c), d4 = orient2(a, b, d);
  return ((d1 > eps && d2 < -eps) || (d1 < -eps && d2 > eps)) && ((d3 > eps && d4 < -eps) || (d3 < -eps && d4 > eps));
}

struct box_t
{
  double u0, u1, v0, v1;
  box_t() : u0(1e300), u1(-1e300), v0(1e300), v1(-1e300) {}
  void add(const uv_t &p) { u0 = std::min(u0, p.u); u1 = std::max(u1, p.u); v0 = std::min(v0, p.v); v1 = std::max(v1, p.v); }
  bool overlaps(const box_t &b, double tol) const { return !(u1 < b.u0 - tol || b.u1 < u0 - tol || v1 < b.v0 - tol || b.v1 < v0 - tol); }
};

struct tri2_t
{
  uv_t  p[3];
  box_t box;
};

// two triangles of the plane overlap in their interiors (shared edges and vertices alone do not count)
inline bool overlap(const tri2_t &A, const tri2_t &B, double eps_area, double tol)
{
  if (!A.box.overlaps(B.box, tol)) return false;
  for (int k = 0; k < 3; ++k) {
    if (inTriangle(A.p[k], B.p[0], B.p[1], B.p[2], -eps_area)) return true;   // strictly inside (the negative eps shrinks the triangle)
    if (inTriangle(B.p[k], A.p[0], A.p[1], A.p[2], -eps_area)) return true;
  }
  for (int i = 0; i < 3; ++i) {
    for (int j = 0; j < 3; ++j) {
      if (properCross(A.p[i], A.p[(i + 1) % 3], B.p[j], B.p[(j + 1) % 3], eps_area)) return true;
    }
  }
  return false;
}

struct edge_hash
{
  size_t operator()(const std::pair<vtkIdType, vtkIdType> &e) const
  {
    return std::hash<long long>()(((long long) e.first)*1000003LL ^ ((long long) e.second));
  }
};

}

TerminateShellLayer::TerminateShellLayer()
{
  EG_TYPENAME;
  m_TopCode      = -1;
  m_FeatureAngle = deg2rad(20.0);
  m_NumRimNodes  = 0;
  m_NumSideFaces = 0;
  m_NumDeleted   = 0;
  m_NumAdded     = 0;
}

void TerminateShellLayer::operate()
{
  QString report;
  QTextStream out(&report);
  QElapsedTimer timer;
  timer.start();
  m_NumRimNodes  = 0;
  m_NumSideFaces = 0;
  m_NumDeleted   = 0;
  m_NumAdded     = 0;
  if (m_WallCodes.isEmpty()) {
    EG_ERR_RETURN("terminate layer: no wall codes");
  }
  EG_VTKDCC(vtkIntArray, cell_code, m_Grid, "cell_code");
  const vtkIdType n_cells = m_Grid->GetNumberOfCells();
  const vtkIdType n_nodes = m_Grid->GetNumberOfPoints();
  std::vector<vec3_t> X(n_nodes);
  vec3_t x_min(1e300, 1e300, 1e300), x_max(-1e300, -1e300, -1e300);
  for (vtkIdType id_node = 0; id_node < n_nodes; ++id_node) {
    m_Grid->GetPoint(id_node, X[id_node].data());
    for (int k = 0; k < 3; ++k) {
      x_min[k] = std::min(x_min[k], X[id_node][k]);
      x_max[k] = std::max(x_max[k], X[id_node][k]);
    }
  }
  const double L_box = std::max((x_max - x_min).abs(), 1e-300);

  //
  // the columns: base -> the node above, from the wedges (a divided layer: every level is a wedge base)
  //
  std::vector<vtkIdType> above(n_nodes, -1);
  for (vtkIdType id_cell = 0; id_cell < n_cells; ++id_cell) {
    if (m_Grid->GetCellType(id_cell) != VTK_WEDGE) continue;
    EG_GET_CELL(id_cell, m_Grid);
    for (int k = 0; k < 3; ++k) {
      if (above[pts[k]] != -1 && above[pts[k]] != pts[k + 3]) {
        EG_ERR_RETURN(QString("terminate layer: node %1 is the base of two different columns").arg(pts[k]));
      }
      above[pts[k]] = pts[k + 3];
    }
  }

  //
  // the surface triangles by kind, and every edge with its triangles
  //
  typedef std::pair<vtkIdType, vtkIdType> edge_t;
  auto edge_key = [](vtkIdType a, vtkIdType b) { return edge_t(std::min(a, b), std::max(a, b)); };
  std::unordered_map<edge_t, std::vector<vtkIdType>, edge_hash> e2t;
  std::vector<char> kind(n_cells, 0);   // 0 none, 1 wall, 2 layer top, 3 a patch without a layer
  for (vtkIdType id_cell = 0; id_cell < n_cells; ++id_cell) {
    if (m_Grid->GetCellType(id_cell) != VTK_TRIANGLE) continue;
    int bc = cell_code->GetValue(id_cell);
    kind[id_cell] = m_WallCodes.contains(bc) ? 1 : (bc == m_TopCode ? 2 : 3);
    EG_GET_CELL(id_cell, m_Grid);
    for (int k = 0; k < 3; ++k) e2t[edge_key(pts[k], pts[(k + 1) % 3])].push_back(id_cell);
  }

  //
  // the rim: edges between a wall triangle and a triangle of a patch without a layer
  //
  struct rim_t { vtkIdType a, b, tri_patch; int code, group; };
  std::vector<rim_t> rims;
  int n_nonmanifold = 0;
  for (auto &e : e2t) {
    int n_wall = 0, n_patch = 0;
    vtkIdType tri_patch = -1;
    for (vtkIdType t : e.second) {
      if (kind[t] == 1) ++n_wall;
      else if (kind[t] == 3) { ++n_patch; tri_patch = t; }
    }
    if (n_wall > 0 && n_patch > 0) {
      if (n_wall == 1 && n_patch == 1 && e.second.size() == 2) {
        rim_t r;
        r.a = e.first.first;
        r.b = e.first.second;
        r.tri_patch = tri_patch;
        r.code = cell_code->GetValue(tri_patch);
        r.group = -1;
        rims.push_back(r);
      } else {
        ++n_nonmanifold;
      }
    }
  }
  if (n_nonmanifold > 0) {
    EG_ERR_RETURN(QString("terminate layer: %1 edge(s) between the wall and a patch without a layer have more than two faces").arg(n_nonmanifold));
  }
  if (rims.empty()) {
    out << "terminate layer: no patch without a layer touches the layer; nothing to do\n";
    m_Report = report;
    cout << qPrintable(m_Report);
    return;
  }

  //
  // the rim nodes and their columns
  //
  std::map<vtkIdType, std::vector<vtkIdType> > chain;
  for (const rim_t &r : rims) {
    for (int side = 0; side < 2; ++side) {
      vtkIdType id_node = side == 0 ? r.a : r.b;
      if (chain.count(id_node)) continue;
      std::vector<vtkIdType> c;
      vtkIdType n = id_node;
      c.push_back(n);
      while (above[n] != -1) {
        n = above[n];
        c.push_back(n);
        if (c.size() > 100000) EG_ERR_RETURN("terminate layer: a column does not end");
      }
      if (c.size() < 2) {
        EG_ERR_RETURN(QString("terminate layer: the rim node at (%1, %2, %3) has no column").arg(X[id_node][0]).arg(X[id_node][1]).arg(X[id_node][2]));
      }
      if ((X[c.back()] - X[id_node]).abs() < 1e-12*L_box) {
        EG_ERR_RETURN(QString("terminate layer: the column of the rim node at (%1, %2, %3) has no height").arg(X[id_node][0]).arg(X[id_node][1]).arg(X[id_node][2]));
      }
      chain[id_node] = c;
    }
  }
  m_NumRimNodes = int(chain.size());
  std::vector<char> is_rim(n_nodes, 0);
  for (auto &c : chain) is_rim[c.first] = 1;

  //
  // the planes: one group per plane the rim lies in (normal within the feature angle, same offset)
  //
  struct group_t
  {
    vec3_t n, x0, e1, e2;
    double L;                            // the longest edge of its side faces: the scale of the tolerances
    std::vector<int>       rims;
    std::vector<vtkIdType> patch_tris;   // the triangles of patches without a layer in this plane
    std::set<int>          codes;
  };
  std::vector<group_t> groups;
  const double cos_feature = cos(m_FeatureAngle);
  const double tol_plane = 1e-6*L_box;
  for (size_t r = 0; r < rims.size(); ++r) {
    vec3_t n = cellNormal(m_Grid, rims[r].tri_patch);
    if (n.abs() < 1e-300) EG_ERR_RETURN("terminate layer: a patch triangle at the rim has no area");
    n.normalise();
    const vec3_t &x0 = X[rims[r].a];
    int g = -1;
    for (size_t k = 0; k < groups.size(); ++k) {
      if (n*groups[k].n > cos_feature && fabs((x0 - groups[k].x0)*groups[k].n) < tol_plane) { g = int(k); break; }
    }
    if (g < 0) {
      group_t G;
      G.n  = n;
      G.x0 = x0;
      vec3_t a = (fabs(n[0]) < 0.9) ? vec3_t(1, 0, 0) : vec3_t(0, 1, 0);
      G.e1 = a - (a*n)*n;
      G.e1.normalise();
      G.e2 = n.cross(G.e1);
      G.L  = 0;
      groups.push_back(G);
      g = int(groups.size()) - 1;
    }
    rims[r].group = g;
    groups[g].rims.push_back(int(r));
    groups[g].codes.insert(rims[r].code);
  }
  for (vtkIdType id_cell = 0; id_cell < n_cells; ++id_cell) {
    if (kind[id_cell] != 3) continue;
    vec3_t n = cellNormal(m_Grid, id_cell);
    if (n.abs() < 1e-300) continue;
    n.normalise();
    EG_GET_CELL(id_cell, m_Grid);
    for (size_t g = 0; g < groups.size(); ++g) {
      if (n*groups[g].n <= cos_feature) continue;
      bool in_plane = true;
      for (int k = 0; k < 3; ++k) {
        if (fabs((X[pts[k]] - groups[g].x0)*groups[g].n) > tol_plane) { in_plane = false; break; }
      }
      if (in_plane) { groups[g].patch_tris.push_back(id_cell); break; }
    }
  }

  //
  // the side faces: per rim edge and per level the strip between the two columns, as the division closes the
  // stack over a wall triangle -- both columns advance: the quad, split along its shorter diagonal; one advances:
  // the triangle beside the stopped column. Wound like the patch (the fluid is on the same side of the plane).
  //
  // A side face is the face of the layer cell behind it: the quad of a wedge (or of a step pyramid's base) where
  // both columns advance, the triangle of a step pyramid or tetrahedron where one of them has stopped -- the same
  // face, node for node, so that every boundary face of the layer has its cell (the OpenFOAM writer and the
  // dualiser ask for that; two triangles in place of the quad left 1100 wedge faces open on FinTest, 2026-11-03).
  struct face_t { int n; vtkIdType id[4]; int code, group; };
  std::vector<face_t> sides;
  int n_degenerate = 0;
  auto polygon_normal = [&](const face_t &f) -> vec3_t {
    vec3_t c(0, 0, 0);
    for (int k = 0; k < f.n; ++k) c += X[f.id[k]];
    c *= 1.0/f.n;
    vec3_t n(0, 0, 0);
    for (int k = 0; k < f.n; ++k) {
      vec3_t u = X[f.id[k]] - c, v = X[f.id[(k + 1) % f.n]] - c;
      n += 0.5*u.cross(v);
    }
    return n;
  };
  for (size_t r = 0; r < rims.size(); ++r) {
    const std::vector<vtkIdType> &A = chain[rims[r].a];
    const std::vector<vtkIdType> &B = chain[rims[r].b];
    const int n_a = int(A.size()) - 1, n_b = int(B.size()) - 1;
    group_t &G = groups[rims[r].group];
    auto add = [&](int n, vtkIdType p0, vtkIdType p1, vtkIdType p2, vtkIdType p3) {
      face_t f;
      f.n = n;
      f.id[0] = p0; f.id[1] = p1; f.id[2] = p2; f.id[3] = p3;
      f.code  = rims[r].code;
      f.group = rims[r].group;
      vec3_t fn = polygon_normal(f);
      if (fn.abs() < 1e-24*L_box*L_box) { ++n_degenerate; return; }
      if (fn*G.n < 0) std::reverse(f.id, f.id + n);
      sides.push_back(f);
      for (int k = 0; k < n; ++k) G.L = std::max(G.L, (X[f.id[k]] - X[f.id[(k + 1) % n]]).abs());
    };
    for (int m = 1; m <= std::max(n_a, n_b); ++m) {
      int lo_a = std::min(m - 1, n_a), hi_a = std::min(m, n_a);
      int lo_b = std::min(m - 1, n_b), hi_b = std::min(m, n_b);
      bool adv_a = hi_a > lo_a, adv_b = hi_b > lo_b;
      if (adv_a && adv_b) {
        add(4, A[lo_a], B[lo_b], B[hi_b], A[hi_a]);
      } else if (adv_a) {
        add(3, A[lo_a], B[lo_b], A[hi_a], -1);
      } else if (adv_b) {
        add(3, A[lo_a], B[lo_b], B[hi_b], -1);
      }
    }
  }
  if (n_degenerate > 0) {
    EG_ERR_RETURN(QString("terminate layer: %1 side face(s) of the layer on a patch without a layer have no area").arg(n_degenerate));
  }
  m_NumSideFaces = int(sides.size());

  //
  // the footprint: the patch triangles which touch a rim node or overlap a side face in the plane are removed
  //
  std::vector<char> deleted(n_cells, 0);
  auto uv = [&](const group_t &G, const vec3_t &x) -> uv_t { vec3_t d = x - G.x0; uv_t p; p.u = d*G.e1; p.v = d*G.e2; return p; };
  auto tri2 = [&](const group_t &G, vtkIdType a, vtkIdType b, vtkIdType c) -> tri2_t {
    tri2_t T;
    T.p[0] = uv(G, X[a]); T.p[1] = uv(G, X[b]); T.p[2] = uv(G, X[c]);
    for (int k = 0; k < 3; ++k) T.box.add(T.p[k]);
    return T;
  };
  std::vector<std::vector<tri2_t> > band(groups.size());
  for (const face_t &f : sides) {
    band[f.group].push_back(tri2(groups[f.group], f.id[0], f.id[1], f.id[2]));
    if (f.n == 4) band[f.group].push_back(tri2(groups[f.group], f.id[0], f.id[2], f.id[3]));
  }
  int n_touch = 0, n_overlap = 0;
  for (size_t g = 0; g < groups.size(); ++g) {
    const group_t &G = groups[g];
    const double L = G.L > 0 ? G.L : L_box;
    const double eps_area = 1e-10*L*L, tol = 1e-9*L;
    for (vtkIdType t : G.patch_tris) {
      EG_GET_CELL(t, m_Grid);
      if (is_rim[pts[0]] || is_rim[pts[1]] || is_rim[pts[2]]) { deleted[t] = 1; ++n_touch; continue; }
      tri2_t T = tri2(G, pts[0], pts[1], pts[2]);
      for (const tri2_t &S : band[g]) {
        if (overlap(T, S, eps_area, tol)) { deleted[t] = 1; ++n_overlap; break; }
      }
    }
  }
  //
  // The nodes the tops come too close to: the triangles around a patch node nearer to the top loop than half its
  // desired edge length go as well. The top loop lies about one edge length from the rim (max_height 1), right on
  // the patch's first ring, and a triangulation between the two is all slivers (FinTest root: 95 of 206 new
  // triangles below 10 degrees, the thinnest 0.8, 2026-11-03).
  //
  vtkDataArray *density = m_Grid->GetPointData()->GetArray("node_meshdensity_desired");
  int n_close = 0;
  for (size_t g = 0; g < groups.size(); ++g) {
    const group_t &G = groups[g];
    struct seg_t { uv_t a, b; double L; box_t box; };
    std::vector<seg_t> tops;
    for (int r : G.rims) {
      seg_t s;
      s.a = uv(G, X[chain[rims[r].a].back()]);
      s.b = uv(G, X[chain[rims[r].b].back()]);
      s.L = sqrt((s.b.u - s.a.u)*(s.b.u - s.a.u) + (s.b.v - s.a.v)*(s.b.v - s.a.v));
      s.box.add(s.a);
      s.box.add(s.b);
      tops.push_back(s);
    }
    auto dist_to_segment = [](const uv_t &p, const seg_t &s) -> double {
      double du = s.b.u - s.a.u, dv = s.b.v - s.a.v, l2 = du*du + dv*dv;
      double tt = l2 > 0 ? std::max(0.0, std::min(1.0, ((p.u - s.a.u)*du + (p.v - s.a.v)*dv)/l2)) : 0.0;
      double eu = s.a.u + tt*du - p.u, ev = s.a.v + tt*dv - p.v;
      return sqrt(eu*eu + ev*ev);
    };
    std::map<vtkIdType, char> close;   // the patch nodes of this plane which are too close (cached per node)
    for (vtkIdType tri : G.patch_tris) {
      if (deleted[tri]) continue;
      EG_GET_CELL(tri, m_Grid);
      for (int k = 0; k < 3; ++k) {
        vtkIdType id_node = pts[k];
        auto it = close.find(id_node);
        if (it == close.end()) {
          uv_t p = uv(G, X[id_node]);
          double L_node = density ? density->GetComponent(id_node, 0) : 0;
          char c = 0;
          for (const seg_t &s : tops) {
            double L_ref = L_node > 0 ? L_node : s.L;
            double reach = 0.5*L_ref;
            if (p.u < s.box.u0 - reach || p.u > s.box.u1 + reach || p.v < s.box.v0 - reach || p.v > s.box.v1 + reach) continue;
            if (dist_to_segment(p, s) < reach) { c = 1; break; }
          }
          it = close.insert(std::make_pair(id_node, c)).first;
          if (c) ++n_close;
        }
        if (it->second) { deleted[tri] = 1; break; }
      }
    }
  }
  int n_near = 0;
  for (size_t g = 0; g < groups.size(); ++g) for (vtkIdType tri : groups[g].patch_tris) if (deleted[tri]) ++n_near;
  n_near -= n_touch + n_overlap;
  m_NumDeleted = n_touch + n_overlap + n_near;

  //
  // the hole, plane by plane: the constrained Delaunay triangulation of the removed triangles' outer boundary and
  // the side faces' edges; the faces inside the removed region and outside the side faces are the new triangles
  //
  std::vector<face_t> added;
  double angle_min = 180;
  std::vector<int> n_added_per_group(groups.size(), 0);
  for (size_t g = 0; g < groups.size(); ++g) {
    const group_t &G = groups[g];
    std::vector<vtkIdType> T_del;
    for (vtkIdType t : G.patch_tris) if (deleted[t]) T_del.push_back(t);
    if (T_del.empty()) continue;
    std::set<vtkIdType> del_set(T_del.begin(), T_del.end());
    CDT cdt;
    std::map<vtkIdType, CDT::Vertex_handle> vh;
    auto vertex = [&](vtkIdType id) -> CDT::Vertex_handle {
      auto it = vh.find(id);
      if (it != vh.end()) return it->second;
      uv_t p = uv(G, X[id]);
      CDT::Vertex_handle h = cdt.insert(Point2(p.u, p.v));
      h->info() = id;
      vh[id] = h;
      return h;
    };
    // every vertex first (so that a constraint never creates one), then the constraints
    for (const face_t &f : sides) if (f.group == int(g)) for (int k = 0; k < f.n; ++k) vertex(f.id[k]);
    for (vtkIdType t : T_del) { EG_GET_CELL(t, m_Grid); for (int k = 0; k < 3; ++k) vertex(pts[k]); }
    const size_t n_vertices = vh.size();
    for (const face_t &f : sides) {
      if (f.group != int(g)) continue;
      for (int k = 0; k < f.n; ++k) cdt.insert_constraint(vertex(f.id[k]), vertex(f.id[(k + 1) % f.n]));
    }
    for (vtkIdType t : T_del) {
      EG_GET_CELL(t, m_Grid);
      for (int k = 0; k < 3; ++k) {
        const std::vector<vtkIdType> &tris = e2t[edge_key(pts[k], pts[(k + 1) % 3])];
        bool interior = false;
        for (vtkIdType o : tris) if (o != t && del_set.count(o)) { interior = true; break; }
        if (!interior) cdt.insert_constraint(vertex(pts[k]), vertex(pts[(k + 1) % 3]));
      }
    }
    if (size_t(cdt.number_of_vertices()) != n_vertices) {
      //
      // the constraints of this plane and the points the triangulation had to create (where constraints cross),
      // written for inspection: kind 1 = edge of a side face, 2 = outer boundary of the removed triangles, 3 = a created point
      //
      vtkSmartPointer<vtkPolyData> dbg = vtkSmartPointer<vtkPolyData>::New();
      vtkSmartPointer<vtkPoints> dp = vtkSmartPointer<vtkPoints>::New();
      vtkSmartPointer<vtkCellArray> lines = vtkSmartPointer<vtkCellArray>::New(), verts = vtkSmartPointer<vtkCellArray>::New();
      vtkSmartPointer<vtkIntArray> kind = vtkSmartPointer<vtkIntArray>::New();
      kind->SetName("kind");
      std::map<vtkIdType, vtkIdType> dbg_id;
      auto dbg_point = [&](vtkIdType id) -> vtkIdType {
        auto it = dbg_id.find(id);
        if (it != dbg_id.end()) return it->second;
        vtkIdType n = dp->InsertNextPoint(X[id].data());
        dbg_id[id] = n;
        return n;
      };
      auto dbg_line = [&](vtkIdType a, vtkIdType b, int k) { vtkIdType ids[2] = { dbg_point(a), dbg_point(b) }; lines->InsertNextCell(2, ids); kind->InsertNextValue(k); };
      for (const face_t &f : sides) if (f.group == int(g)) for (int k = 0; k < f.n; ++k) dbg_line(f.id[k], f.id[(k + 1) % f.n], 1);
      for (vtkIdType t : T_del) {
        EG_GET_CELL(t, m_Grid);
        for (int k = 0; k < 3; ++k) {
          const std::vector<vtkIdType> &tris = e2t[edge_key(pts[k], pts[(k + 1) % 3])];
          bool interior = false;
          for (vtkIdType o : tris) if (o != t && del_set.count(o)) { interior = true; break; }
          if (!interior) dbg_line(pts[k], pts[(k + 1) % 3], 2);
        }
      }
      std::set<CDT::Vertex_handle> known;
      for (auto &kv : vh) known.insert(kv.second);
      for (CDT::Finite_vertices_iterator v = cdt.finite_vertices_begin(); v != cdt.finite_vertices_end(); ++v) {
        if (known.count(v)) continue;
        vec3_t x = G.x0 + v->point().x()*G.e1 + v->point().y()*G.e2;
        vtkIdType id = dp->InsertNextPoint(x.data());
        verts->InsertNextCell(1, &id);
      }
      dbg->SetPoints(dp);
      dbg->SetLines(lines);
      dbg->SetVerts(verts);
      // one kind value per cell: the verts come first in VTK's cell order, so pad for them
      vtkSmartPointer<vtkIntArray> kind_all = vtkSmartPointer<vtkIntArray>::New();
      kind_all->SetName("kind");
      for (vtkIdType i = 0; i < verts->GetNumberOfCells(); ++i) kind_all->InsertNextValue(3);
      for (vtkIdType i = 0; i < kind->GetNumberOfTuples(); ++i) kind_all->InsertNextValue(kind->GetValue(i));
      dbg->GetCellData()->AddArray(kind_all);
      QString case_name = GuiMainWindow::pointer()->getFilename();
      QString dir = case_name.isEmpty() ? QDir::tempPath() : QFileInfo(case_name).absolutePath();
      QString file_name = QDir::cleanPath(dir + "/terminate_layer_failed.vtp");
      vtkSmartPointer<vtkXMLPolyDataWriter> writer = vtkSmartPointer<vtkXMLPolyDataWriter>::New();
      writer->SetFileName(qPrintable(file_name));
      writer->SetInputData(dbg);
      writer->Write();
      EG_ERR_RETURN(QString("terminate layer: the boundary of the footprint crosses itself in the plane with normal (%1, %2, %3): %4 point(s) would have to be created; the constraints and those points are in %5")
                    .arg(G.n[0]).arg(G.n[1]).arg(G.n[2]).arg(long(cdt.number_of_vertices()) - long(n_vertices)).arg(file_name));
    }
    std::vector<tri2_t> del2;
    del2.reserve(T_del.size());
    for (vtkIdType t : T_del) { EG_GET_CELL(t, m_Grid); del2.push_back(tri2(G, pts[0], pts[1], pts[2])); }
    for (CDT::Finite_faces_iterator f = cdt.finite_faces_begin(); f != cdt.finite_faces_end(); ++f) {
      uv_t c;
      c.u = (f->vertex(0)->point().x() + f->vertex(1)->point().x() + f->vertex(2)->point().x())/3;
      c.v = (f->vertex(0)->point().y() + f->vertex(1)->point().y() + f->vertex(2)->point().y())/3;
      int t_hit = -1;
      for (size_t i = 0; i < del2.size(); ++i) {
        if (c.u < del2[i].box.u0 || c.u > del2[i].box.u1 || c.v < del2[i].box.v0 || c.v > del2[i].box.v1) continue;
        if (inTriangle(c, del2[i].p[0], del2[i].p[1], del2[i].p[2], 0)) { t_hit = int(i); break; }
      }
      if (t_hit < 0) continue;
      bool in_band = false;
      for (const tri2_t &S : band[g]) {
        if (c.u < S.box.u0 || c.u > S.box.u1 || c.v < S.box.v0 || c.v > S.box.v1) continue;
        if (inTriangle(c, S.p[0], S.p[1], S.p[2], 0)) { in_band = true; break; }
      }
      if (in_band) continue;
      face_t nf;
      nf.n = 3;
      nf.id[3] = -1;
      for (int k = 0; k < 3; ++k) nf.id[k] = f->vertex(k)->info();
      nf.code  = cell_code->GetValue(T_del[t_hit]);
      nf.group = int(g);
      vec3_t fn = faceNormalVector(X[nf.id[0]], X[nf.id[1]], X[nf.id[2]]);
      if (fn*G.n < 0) std::swap(nf.id[1], nf.id[2]);
      added.push_back(nf);
      ++n_added_per_group[g];
    }
  }
  m_NumAdded = int(added.size());
  auto smallest_angle = [&](const face_t &f) -> double {
    double a_min = 180;
    for (int k = 0; k < f.n; ++k) {
      vec3_t u = X[f.id[(k + 1) % f.n]] - X[f.id[k]], v = X[f.id[(k + f.n - 1) % f.n]] - X[f.id[k]];
      double lu = u.abs(), lv = v.abs();
      if (lu < 1e-300 || lv < 1e-300) return 0;
      a_min = std::min(a_min, rad2deg(acos(std::max(-1.0, std::min(1.0, (u*v)/(lu*lv))))));
    }
    return a_min;
  };
  //
  // A few Laplacian sweeps in the plane on the nodes of the new triangles which belong to nothing else: not a rim
  // or layer node, not on another patch, not on a side face. A move which would fold a triangle is not taken.
  //
  int n_polished = 0;
  {
    std::vector<char> bound(n_nodes, 0);   // a node something other than a kept or new triangle of its plane uses
    for (vtkIdType id_cell = 0; id_cell < n_cells; ++id_cell) {
      if (deleted[id_cell]) continue;
      if (kind[id_cell] == 3) continue;      // the kept patch triangles are checked by plane below
      EG_GET_CELL(id_cell, m_Grid);
      for (int k = 0; k < num_pts; ++k) bound[pts[k]] = 1;
    }
    for (const face_t &f : sides) for (int k = 0; k < f.n; ++k) bound[f.id[k]] = 1;
    std::vector<int> plane_of(n_nodes, -1);   // the one plane a patch node's kept triangles lie in (-2: more than one)
    for (size_t g = 0; g < groups.size(); ++g) {
      for (vtkIdType tri : groups[g].patch_tris) {
        if (deleted[tri]) continue;
        EG_GET_CELL(tri, m_Grid);
        for (int k = 0; k < 3; ++k) {
          if (plane_of[pts[k]] == -1) plane_of[pts[k]] = int(g);
          else if (plane_of[pts[k]] != int(g)) plane_of[pts[k]] = -2;
        }
      }
    }
    for (vtkIdType id_cell = 0; id_cell < n_cells; ++id_cell) {
      if (deleted[id_cell] || kind[id_cell] != 3) continue;
      bool in_group = false;
      for (size_t g = 0; g < groups.size() && !in_group; ++g) in_group = std::find(groups[g].patch_tris.begin(), groups[g].patch_tris.end(), id_cell) != groups[g].patch_tris.end();
      if (in_group) continue;
      EG_GET_CELL(id_cell, m_Grid);   // a patch triangle outside every plane: its nodes stay
      for (int k = 0; k < 3; ++k) bound[pts[k]] = 1;
    }
    // a node of new triangles in two planes lies on their line (the nose of test_shape_01 on both symmetry planes:
    // polished in one plane it left the other by 0.0044, 2026-11-03) and stays where it is
    std::map<vtkIdType, int> added_group;   // the one plane a node's new triangles lie in (-2: two planes)
    for (const face_t &f : added) {
      for (int k = 0; k < 3; ++k) {
        auto it = added_group.find(f.id[k]);
        if (it == added_group.end()) added_group[f.id[k]] = f.group;
        else if (it->second != f.group) it->second = -2;
      }
    }
    for (size_t g = 0; g < groups.size(); ++g) {
      const group_t &G = groups[g];
      // the triangles around every node: kept triangles of the plane and the new ones
      std::map<vtkIdType, std::vector<std::array<vtkIdType,3> > > fan;
      std::set<vtkIdType> candidates;
      for (vtkIdType tri : G.patch_tris) {
        if (deleted[tri]) continue;
        EG_GET_CELL(tri, m_Grid);
        std::array<vtkIdType,3> a = {{ pts[0], pts[1], pts[2] }};
        for (int k = 0; k < 3; ++k) fan[pts[k]].push_back(a);
      }
      for (const face_t &f : added) {
        if (f.group != int(g)) continue;
        std::array<vtkIdType,3> a = {{ f.id[0], f.id[1], f.id[2] }};
        for (int k = 0; k < 3; ++k) {
          fan[f.id[k]].push_back(a);
          if (!bound[f.id[k]] && !is_rim[f.id[k]] && (plane_of[f.id[k]] == -1 || plane_of[f.id[k]] == int(g)) && added_group[f.id[k]] == int(g)) candidates.insert(f.id[k]);
        }
      }
      for (int sweep = 0; sweep < 10; ++sweep) {
        for (vtkIdType id_node : candidates) {
          std::set<vtkIdType> nb;
          for (const std::array<vtkIdType,3> &a : fan[id_node]) for (int k = 0; k < 3; ++k) if (a[k] != id_node) nb.insert(a[k]);
          if (nb.size() < 3) continue;
          vec3_t x_new(0, 0, 0);
          for (vtkIdType n : nb) x_new += X[n];
          x_new *= 1.0/nb.size();
          x_new -= ((x_new - G.x0)*G.n)*G.n;   // in the plane
          vec3_t x_old = X[id_node];
          X[id_node] = x_new;
          bool ok = true;
          for (const std::array<vtkIdType,3> &a : fan[id_node]) {
            vec3_t fn = faceNormalVector(X[a[0]], X[a[1]], X[a[2]]);
            if (fn*G.n <= 1e-20*G.L*G.L) { ok = false; break; }   // the winding of a kept triangle is the patch's; a new one was wound that way too
          }
          if (!ok) X[id_node] = x_old;
          else if (sweep == 0) ++n_polished;
        }
      }
    }
    // the kept triangles were wound like the patch; the new ones are checked against the plane below
  }
  double angle_min_sides = 180;
  for (const face_t &f : added) angle_min = std::min(angle_min, smallest_angle(f));
  for (const face_t &f : sides) angle_min_sides = std::min(angle_min_sides, smallest_angle(f));

  //
  // the grid: every cell but the removed triangles, then the side faces (tagged) and the new triangles
  //
  {
    EG_VTKSP(vtkUnstructuredGrid, grid);
    allocateGrid(grid, n_cells - m_NumDeleted + sides.size() + added.size(), n_nodes);
    for (vtkIdType id_node = 0; id_node < n_nodes; ++id_node) {
      grid->GetPoints()->SetPoint(id_node, X[id_node].data());
      copyNodeData(m_Grid, id_node, grid, id_node);
    }
    for (vtkIdType id_cell = 0; id_cell < n_cells; ++id_cell) {
      if (deleted[id_cell]) continue;
      EG_GET_CELL(id_cell, m_Grid);
      vtkIdType id_new = grid->InsertNextCell(type_cell, num_pts, pts);
      copyCellData(m_Grid, id_cell, grid, id_new);
    }
    EG_VTKDCC(vtkIntArray, new_code,   grid, "cell_code");
    EG_VTKDCC(vtkIntArray, new_orgdir, grid, "cell_orgdir");
    EG_VTKDCC(vtkIntArray, new_curdir, grid, "cell_curdir");
    EG_VTKDCC(vtkIntArray, new_voldir, grid, "cell_voldir");
    EG_VTKDCC(vtkIntArray, new_rim,    grid, "cell_layer_rim");
    vtkDataArray *cell_subres  = grid->GetCellData()->GetArray("cell_subres");
    vtkDataArray *cell_quality = grid->GetCellData()->GetArray("cell_mesh_quality");
    vtkDataArray *cell_step    = grid->GetCellData()->GetArray("cell_layer_step");
    auto add_face = [&](const face_t &f, int rim_flag) {
      vtkIdType ids[4] = { f.id[0], f.id[1], f.id[2], f.id[3] };
      vtkIdType id_new = grid->InsertNextCell(f.n == 4 ? VTK_QUAD : VTK_TRIANGLE, f.n, ids);
      new_code->SetValue(id_new, f.code);
      new_orgdir->SetValue(id_new, 0);
      new_curdir->SetValue(id_new, 0);
      new_voldir->SetValue(id_new, 0);
      new_rim->SetValue(id_new, rim_flag);
      if (cell_subres)  cell_subres->SetComponent(id_new, 0, 0.0);
      if (cell_quality) cell_quality->SetComponent(id_new, 0, 0.0);
      if (cell_step)    cell_step->SetComponent(id_new, 0, 0);
    };
    for (const face_t &f : sides) add_face(f, 1);
    for (const face_t &f : added) add_face(f, 0);
    makeCopy(grid, m_Grid);
  }
  vtkIdType n_before = m_Grid->GetNumberOfPoints();
  {
    // the nodes of the removed triangles which no cell uses any more
    DeleteStrayNodes stray;
    stray.setGrid(m_Grid);
    stray();
  }
  vtkIdType n_stray = n_before - m_Grid->GetNumberOfPoints();
  createIndices(m_Grid);
  GuiMainWindow::pointer()->updateBoundaryCodes(true);

  out << "terminate layer: " << rims.size() << " rim edges, " << m_NumRimNodes << " rim nodes, " << groups.size() << " plane(s)";
  for (size_t g = 0; g < groups.size(); ++g) {
    out << (g == 0 ? " [" : "; ") << "normal (" << groups[g].n[0] << ", " << groups[g].n[1] << ", " << groups[g].n[2] << "), " << groups[g].rims.size() << " rim edges, patches";
    for (int c : groups[g].codes) out << " " << qPrintable(GuiMainWindow::pointer()->getBC(c).getName());
    out << ", " << n_added_per_group[g] << " new triangles";
  }
  out << "]; " << m_NumSideFaces << " side faces (smallest angle " << angle_min_sides << " deg); footprint: " << m_NumDeleted << " triangles removed ("
      << n_touch << " at the rim, " << n_overlap << " under the side faces, " << n_near << " around " << n_close << " nodes within half an edge length of the top), " << m_NumAdded << " triangles added by the triangulation"
      << (m_NumAdded > 0 ? QString(" (smallest angle %1 deg after 10 Laplacian sweeps on %2 free nodes)").arg(angle_min).arg(n_polished) : QString("")) << ", " << n_stray << " stray nodes removed; "
      << timer.elapsed()/1000.0 << " s\n";
  m_Report = report;
  cout << qPrintable(m_Report);
}
