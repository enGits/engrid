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
//
// OpenVDB and CGAL come first: Qt's `foreach` macro (defined by every Qt header) clashes with
// openvdb::TypeList::foreach, so no Qt header may precede them in this translation unit.
//
#ifdef ENGRID_USE_OPENVDB

#include <openvdb/openvdb.h>
#include <openvdb/tools/MeshToVolume.h>
#include <openvdb/tools/LevelSetFilter.h>
#include <openvdb/tools/LevelSetTracker.h>
#include <openvdb/tools/LevelSetRebuild.h>
#include <openvdb/tools/VolumeToMesh.h>
#include <openvdb/tools/Interpolation.h>
#include <openvdb/tree/LeafManager.h>
#include <tbb/parallel_for.h>
#include <tbb/blocked_range.h>
#include <tbb/enumerable_thread_specific.h>

#include <CGAL/Simple_cartesian.h>
#include <CGAL/AABB_tree.h>
#include <CGAL/AABB_traits_3.h>
#include <CGAL/AABB_triangle_primitive_3.h>

#endif

#include "vdboffsetsurface.h"
#include "engrid.h"
#include "error.h"

#include <vtkCellArray.h>
#include <vtkPoints.h>
#include <vtkPolyDataConnectivityFilter.h>
#include <vtkPolyDataNormals.h>
#include <vtkCleanPolyData.h>
#include <vtkReverseSense.h>
#include <vtkIdList.h>

#include <QTextStream>
#include <QElapsedTimer>

#include <vector>
#include <array>
#include <cmath>
#include <algorithm>
#include <fstream>
#include <cstdlib>
#include <unordered_map>
#include <unordered_set>
#include <iostream>

#ifdef ENGRID_USE_OPENVDB

namespace {

typedef CGAL::Simple_cartesian<double>                     K;
typedef K::Point_3                                         Point;
typedef K::Triangle_3                                      Triangle;
typedef std::vector<Triangle>::iterator                    TriangleIterator;
typedef CGAL::AABB_triangle_primitive_3<K, TriangleIterator> TrianglePrimitive;
typedef CGAL::AABB_traits_3<K, TrianglePrimitive>            TriangleTraits;
typedef CGAL::AABB_tree<TriangleTraits>                    TriangleTree;

/// barycentric coordinates of a point in (or near) a triangle
void barycentric(const vec3_t &p, const vec3_t &a, const vec3_t &b, const vec3_t &c, double &u, double &v, double &w)
{
  vec3_t v0 = b - a, v1 = c - a, v2 = p - a;
  double d00 = v0*v0, d01 = v0*v1, d11 = v1*v1, d20 = v2*v0, d21 = v2*v1;
  double denom = d00*d11 - d01*d01;
  if (fabs(denom) < 1e-300) { u = 1; v = 0; w = 0; return; }
  v = (d11*d20 - d01*d21)/denom;
  w = (d00*d21 - d01*d20)/denom;
  v = std::max(0.0, std::min(1.0, v));
  w = std::max(0.0, std::min(1.0 - v, w));
  u = 1 - v - w;
}

}

#endif

VdbOffsetSurface::VdbOffsetSurface()
{
}

bool VdbOffsetSurface::available()
{
#ifdef ENGRID_USE_OPENVDB
  return true;
#else
  return false;
#endif
}

void VdbOffsetSurface::setSurface(vtkPolyData *surface, vtkDataArray *height)
{
  m_Surface = surface;
  m_Height  = height;
}

void VdbOffsetSurface::run()
{
  m_Output = NULL;
  m_Report = "";
#ifndef ENGRID_USE_OPENVDB
  EG_ERR_RETURN("enGrid was built without OpenVDB: the offset surface is not available");
#else
  QString report;
  QTextStream out(&report);
  auto say = [&](const QString &line) {   // a stage line: into the report, and to stdout at once when asked for
    out << line << "\n";
    if (m_Params.liveOutput) {
      std::cout << qPrintable(line) << std::endl;
    }
  };
  QElapsedTimer timer;
  timer.start();
  if (!m_Surface || m_Surface->GetNumberOfPolys() == 0) {
    EG_ERR_RETURN("offset surface: no input surface");
  }
  if (m_Params.variable && !m_Height) {
    EG_ERR_RETURN("offset surface: a variable offset needs a height field");
  }
  if (m_Params.offset == 0) {
    EG_ERR_RETURN("offset surface: the offset is zero");
  }
  if (m_Params.direct && m_Params.orientation == 0) {
    EG_ERR_RETURN("offset surface: the direct mode needs the orientation of the input (there is no level set to vote against)");
  }

  //
  // input triangles
  //
  std::vector<openvdb::Vec3s> points;
  std::vector<openvdb::Vec3I> tris;
  points.reserve(m_Surface->GetNumberOfPoints());
  for (vtkIdType i = 0; i < m_Surface->GetNumberOfPoints(); ++i) {
    double x[3];
    m_Surface->GetPoint(i, x);
    points.push_back(openvdb::Vec3s(float(x[0]), float(x[1]), float(x[2])));
  }
  {
    vtkCellArray *polys = m_Surface->GetPolys();
    vtkIdType npts;
    const vtkIdType *pts;
    polys->InitTraversal();
    while (polys->GetNextCell(npts, pts)) {
      if (npts != 3) {
        EG_ERR_RETURN("offset surface: the input surface must consist of triangles");
      }
      tris.push_back(openvdb::Vec3I(unsigned(pts[0]), unsigned(pts[1]), unsigned(pts[2])));
    }
  }
  const double sign = m_Params.offset < 0 ? -1.0 : 1.0;
  const double d    = fabs(m_Params.offset);

  //
  // the offset per input node (a variable offset), slope-limited along the surface: the offset surface
  // phi = h(p(x)) is well defined only where the offset grows slower along the surface than the distance itself
  //
  std::vector<double> h(points.size(), d);
  double d_min = d, d_max = d;
  if (m_Params.variable) {
    for (size_t i = 0; i < points.size(); ++i) {
      h[i] = d*m_Height->GetComponent(vtkIdType(i), 0);
      if (h[i] <= 0) {
        EG_ERR_RETURN("offset surface: the height field has a value <= 0");
      }
    }
    int sweeps = 0, lowered_max = 0;
    for (sweeps = 0; sweeps < 1000; ++sweeps) {
      std::vector<double> h_new = h;
      int lowered = 0;
      for (const openvdb::Vec3I &t : tris) {
        for (int k = 0; k < 3; ++k) {
          unsigned a = t[k], b = t[(k + 1) % 3];
          double L = (points[a] - points[b]).length();
          double cap_a = h[b] + m_Params.maxSlope*L, cap_b = h[a] + m_Params.maxSlope*L;
          if (h_new[a] > cap_a) { h_new[a] = cap_a; ++lowered; }
          if (h_new[b] > cap_b) { h_new[b] = cap_b; ++lowered; }
        }
      }
      h = h_new;
      lowered_max = std::max(lowered_max, lowered);
      if (lowered == 0) break;
    }
    d_min = *std::min_element(h.begin(), h.end());
    d_max = *std::max_element(h.begin(), h.end());
    out << "variable offset " << d_min << " .. " << d_max;
    if (lowered_max > 0) out << " (slope limited to " << m_Params.maxSlope << " in " << sweeps << " sweeps)";
    out << "\n";
  }
  double band_lo = m_Params.bandLo, band_hi = m_Params.bandHi;
  bool use_band = (band_lo > 0 && band_hi > band_lo);
  double reach = d_max*std::max(1.0, use_band ? band_hi : 1.0);

  //
  // the level set
  //
  //
  // The voxel size bounds every distance of the result: the bounds of the band are honoured to about one voxel.
  // The default is a quarter of the smallest offset, or half the band's margin if that is smaller.
  //
  double voxel = m_Params.voxel;
  if (voxel <= 0) {
    voxel = 0.25*d_min;
    if (use_band) {
      voxel = std::min(voxel, 0.5*std::min(1.0 - band_lo, band_hi - 1.0)*d_min);
    }
  }
  if (d_min < 2*voxel) {
    out << "warning: the smallest offset (" << d_min << ") is below two voxels (" << voxel << "); features smaller than the voxel are lost\n";
  }
  if (use_band && std::min(1.0 - band_lo, band_hi - 1.0)*d_min < voxel) {
    out << "warning: the band's margin (" << std::min(1.0 - band_lo, band_hi - 1.0)*d_min << ") is below one voxel (" << voxel
        << "); the bounds are only as exact as the voxel\n";
  }
  //
  // OpenVDB's ScaleMap refuses a voxel whose cube is below 3e-15 ("Non-zero scale values required", math/Maps.h), i.e.
  // any voxel under 14.4 um in metres -- TP1078's finest piece, a quarter of a 27.5 um offset, aborted the GUI with it
  // (2026-10-25). The level set is therefore built in units scaled by a power of two in which the voxel lies in [1, 2):
  // exact for every coordinate and offset, and the result is scaled back at the end. From here to the end the input
  // points, the CGAL tree, the offsets, the voxel, the reach and every distance are in those units (the debug OBJ
  // dumps too); the report prints lengths divided by the scale.
  //
  const double scale = std::ldexp(1.0, -std::ilogb(voxel));
  for (openvdb::Vec3s &x : points) x *= float(scale);
  for (double &hi : h) hi *= scale;
  d_min *= scale;
  d_max *= scale;
  reach *= scale;
  voxel *= scale;
  openvdb::initialize();
  openvdb::math::Transform::Ptr xform = openvdb::math::Transform::createLinearTransform(voxel);
  //
  // The propagation runs on a narrow band which the tracker carries along with the front; the wide band
  // (the reach of the offset plus a margin) is only needed where the band clamp compares grids.
  //
  const float halfwidth_narrow = 4.0f;
  float halfwidth = float(reach/voxel + 4);
  openvdb::FloatGrid::Ptr sdf;
  if (!m_Params.direct) {
    sdf = openvdb::tools::meshToLevelSet<openvdb::FloatGrid>(*xform, points, tris, halfwidth_narrow);
    say(QString("level set: voxel %1, band %2 voxels, %3 active voxels, %4 MB, %5 s").arg(voxel/scale).arg(halfwidth_narrow)
        .arg(sdf->activeVoxelCount()).arg(sdf->memUsage()/1048576.0).arg(timer.elapsed()/1000.0));
  }

  //
  // the exact distance to the input triangles: nearest point, its triangle and the offset there (interpolated)
  //
  std::vector<Triangle> cgal_tris;
  cgal_tris.reserve(tris.size());
  for (const openvdb::Vec3I &t : tris) {
    const openvdb::Vec3s &a = points[t[0]], &b = points[t[1]], &c = points[t[2]];
    cgal_tris.push_back(Triangle(Point(a[0], a[1], a[2]), Point(b[0], b[1], b[2]), Point(c[0], c[1], c[2])));
  }
  TriangleTree tree(cgal_tris.begin(), cgal_tris.end());
  tree.accelerate_distance_queries();
  //
  // The side of a point is decided by the pseudo-normal of its nearest feature (face normal, the sum of the two
  // face normals at an edge, the angle-weighted normal at a vertex; Baerentzen & Aanaes 2005): the sign of
  // (x - p) . n is exact for a closed surface. The face normals follow the winding of the input, oriented
  // outward by a majority vote against the level set (negative inside).
  //
  std::vector<vec3_t> face_n(tris.size()), vertex_n(points.size(), vec3_t(0, 0, 0));
  std::unordered_map<unsigned long long, vec3_t> edge_n;
  //
  // The open boundary of the input: an edge with one triangle, and the vertices on such edges. Beyond it the
  // offset surface wraps around the boundary, and no side of that wrap is wrong -- the pseudo-normal of a
  // boundary feature knows one face only (or, at a corner, the cancelling faces of a knife). Measured on
  // FinTest (2026-11-03): the fin alone is an open surface whose root loop lies on the unlayered duct floor;
  // the wrap under the knife root corners was "wrong side" of the corner's pseudo-normal (the knife bisector)
  // and was stacked at the lower bound along it, 12 .. 270 vertices at one point, where the corner's column
  // met the crumpled shell at 0.13 x its height (the apex, closed around, was clean).
  //
  std::unordered_set<unsigned long long> boundary_edge;
  std::vector<char> boundary_vertex(points.size(), 0);
  auto edge_key = [](unsigned a, unsigned b) -> unsigned long long {
    return (static_cast<unsigned long long>(std::min(a, b)) << 32) | std::max(a, b);
  };
  {
    long vote = 0;
    int num_slivers = 0;
    for (size_t id = 0; id < tris.size(); ++id) {
      const openvdb::Vec3I &t = tris[id];
      vec3_t a(points[t[0]][0], points[t[0]][1], points[t[0]][2]);
      vec3_t b(points[t[1]][0], points[t[1]][1], points[t[1]][2]);
      vec3_t c(points[t[2]][0], points[t[2]][1], points[t[2]][2]);
      vec3_t ab = b - a, ac = c - a;
      vec3_t n = ab.cross(ac);
      //
      // A sliver of the input (its height below 1e-3 of its longest edge) has a plane, but not one that says
      // anything about the surface: it carries no normal, contributes to no edge or vertex normal and has no
      // vote (ConcaveConvex: four triangles with an edge of 6.7e-8 or 2e-6 at the corners of the lid rim).
      //
      vec3_t bc = c - b;
      double l_max = std::max(ab.abs(), std::max(ac.abs(), bc.abs()));
      if (n.abs() < 1e-3*l_max*l_max) {
        face_n[id] = vec3_t(0, 0, 0);
        ++num_slivers;
        continue;
      }
      n.normalise();
      face_n[id] = n;
      if (m_Params.orientation == 0) {
        vec3_t centre = (1.0/3.0)*(a + b + c);
        vec3_t plus = centre + voxel*n, minus = centre - voxel*n;
        float v_plus  = openvdb::tools::BoxSampler::sample(sdf->tree(), xform->worldToIndex(openvdb::Vec3d(plus[0], plus[1], plus[2])));
        float v_minus = openvdb::tools::BoxSampler::sample(sdf->tree(), xform->worldToIndex(openvdb::Vec3d(minus[0], minus[1], minus[2])));
        vote += (v_plus > v_minus) ? 1 : -1;
      }
    }
    if (m_Params.orientation != 0) vote = m_Params.orientation;   // the caller knows the side (a piece of an open wall has no level set to ask)
    if (vote < 0) for (vec3_t &n : face_n) n *= -1;
    std::unordered_map<unsigned long long, int> edge_faces;   // triangles per edge, slivers included: a sliver still closes the surface
    for (size_t id = 0; id < tris.size(); ++id) {
      const openvdb::Vec3I &t = tris[id];
      vec3_t P[3];
      for (int k = 0; k < 3; ++k) P[k] = vec3_t(points[t[k]][0], points[t[k]][1], points[t[k]][2]);
      for (int k = 0; k < 3; ++k) {
        vec3_t e1 = P[(k + 1) % 3] - P[k], e2 = P[(k + 2) % 3] - P[k];
        double alpha = acos(std::max(-1.0, std::min(1.0, (e1*e2)/std::max(1e-300, e1.abs()*e2.abs()))));
        vertex_n[t[k]] += alpha*face_n[id];
        // vec3_t does not zero-initialise: the first touch of an edge must assign, not add
        auto e = edge_n.emplace(edge_key(t[k], t[(k + 1) % 3]), vec3_t(0, 0, 0));
        e.first->second += face_n[id];
        ++edge_faces[edge_key(t[k], t[(k + 1) % 3])];
      }
    }
    for (vec3_t &n : vertex_n) if (n.abs() > 1e-300) n.normalise();
    for (auto &e : edge_n) if (e.second.abs() > 1e-300) e.second.normalise();
    for (auto &e : edge_faces) {
      if (e.second != 1) continue;
      boundary_edge.insert(e.first);
      boundary_vertex[unsigned(e.first >> 32)] = 1;
      boundary_vertex[unsigned(e.first & 0xffffffffULL)] = 1;
    }
    if (num_slivers > 0) {
      out << "input: " << num_slivers << " sliver triangle(s) carry no normal (the side of a point near them is decided by their neighbours)\n";
    }
    if (!boundary_edge.empty()) {
      out << "input: open, " << boundary_edge.size() << " boundary edge(s); the offset surface beyond the boundary wraps around it and has no wrong side there\n";
    }
  }
  // open (when asked): the nearest feature is an edge or a vertex of the input's open boundary -- the point lies
  // beyond the input, where the offset surface wraps around it and its distance has no sign
  auto nearest = [&](const vec3_t &x, vec3_t &p, double &h_p, vec3_t &n_p, bool *open = NULL) {
    if (open) *open = false;
    TriangleTree::Point_and_primitive_id result = tree.closest_point_and_primitive(Point(x[0], x[1], x[2]));
    size_t id = result.second - cgal_tris.begin();
    const openvdb::Vec3I &t = tris[id];
    p = vec3_t(result.first[0], result.first[1], result.first[2]);
    vec3_t a(points[t[0]][0], points[t[0]][1], points[t[0]][2]);
    vec3_t b(points[t[1]][0], points[t[1]][1], points[t[1]][2]);
    vec3_t c(points[t[2]][0], points[t[2]][1], points[t[2]][2]);
    double u, v, w;
    barycentric(p, a, b, c, u, v, w);
    h_p = u*h[t[0]] + v*h[t[1]] + w*h[t[2]];
    // the feature the nearest point lies on: a barycentric coordinate below the tolerance is zero
    const double tol = 1e-8;
    int zero[3] = { u < tol, v < tol, w < tol };
    int num_zero = zero[0] + zero[1] + zero[2];
    if (num_zero == 0) {
      n_p = face_n[id];
    } else if (num_zero == 1) {
      // on the edge opposite the vertex with the zero coordinate
      int k = zero[0] ? 0 : (zero[1] ? 1 : 2);
      auto e = edge_n.find(edge_key(t[(k + 1) % 3], t[(k + 2) % 3]));
      n_p = (e != edge_n.end()) ? e->second : face_n[id];
      if (open && boundary_edge.count(edge_key(t[(k + 1) % 3], t[(k + 2) % 3]))) *open = true;
    } else {
      int k = !zero[0] ? 0 : (!zero[1] ? 1 : 2);
      n_p = vertex_n[t[k]];
      if (open && boundary_vertex[t[k]]) *open = true;
    }
    if (n_p.abs() < 0.5) {
      // a sliver, or a feature which has only slivers around it: the normal of its nearest vertex with one
      double l_min = 1e300;
      for (int k = 0; k < 3; ++k) {
        vec3_t xk(points[t[k]][0], points[t[k]][1], points[t[k]][2]);
        double l = (xk - p).abs();
        if (vertex_n[t[k]].abs() > 0.5 && l < l_min) {
          l_min = l;
          n_p = vertex_n[t[k]];
        }
      }
    }
  };

  //
  // the offset field extended off the surface along the nearest-point map (variable offset only)
  //
  //
  // The exact queries are independent per voxel, so the loops over the voxels run in parallel over the leaves (one
  // value per voxel, the same arithmetic: bit-identical to the serial loops). CGAL builds the AABB tree and the
  // kd-tree of the distance queries on the first query, and not thread-safely (Kd_tree.h: "THIS IS NOT
  // THREADSAFE"): one serial query first. A grid with active tiles (no level set has them) takes the serial loop.
  //
  typedef openvdb::tree::LeafManager<openvdb::FloatTree> FloatLeafManager;
  {
    vec3_t p_unused, n_unused;
    double h_unused;
    nearest(vec3_t(points[0][0], points[0][1], points[0][2]), p_unused, h_unused, n_unused);
  }
  openvdb::FloatGrid::Ptr ext;
  if (m_Params.variable && !m_Params.direct) {
    ext = sdf->deepCopy();
    ext->setGridClass(openvdb::GRID_UNKNOWN);
    auto height_at = [&](const openvdb::Coord &c) -> float {
      openvdb::Vec3d x = ext->indexToWorld(c);
      vec3_t p;
      double h_p;
      vec3_t n_unused; nearest(vec3_t(x[0], x[1], x[2]), p, h_p, n_unused);
      return float(h_p);
    };
    if (ext->tree().activeTileCount() == 0) {
      FloatLeafManager leaves(ext->tree());
      tbb::parallel_for(leaves.leafRange(), [&](const FloatLeafManager::LeafRange &range) {
        for (FloatLeafManager::LeafRange::Iterator leaf = range.begin(); leaf; ++leaf) {
          for (auto it = leaf->beginValueOn(); it; ++it) it.setValue(height_at(it.getCoord()));
        }
      });
    } else {
      for (openvdb::FloatGrid::ValueOnIter it = ext->beginValueOn(); it; ++it) it.setValue(height_at(it.getCoord()));
    }
    say(QString("offset field extended over the band, %1 s").arg(timer.elapsed()/1000.0));
  }

  //
  // the offset: every voxel moves by its own distance in CFL steps, renormalised after each step;
  // OpenVDB level sets are negative inside, so moving outward subtracts
  //
  //
  // The tracker widens the band as the front advances, so the moving grid acquires active voxels the extension
  // grid does not cover; reading the extension grid's background there (the band width) would drive those
  // voxels at several times the maximum speed and open spurious negative pockets at the band edge (measured
  // 2026-09-25: alpha 2.2 where 0.2 was due, detached shells at the upper bound). The height of such a voxel
  // is therefore computed exactly when it is first met and stored in the extension grid.
  //
  //
  // a level set as an oriented, cleaned triangle surface (the shell and the recorded fronts)
  //
  auto to_polydata = [&](openvdb::FloatGrid::Ptr g, int &num_dropped) -> vtkSmartPointer<vtkPolyData> {
    std::vector<openvdb::Vec3s> opts;
    std::vector<openvdb::Vec3I> otris;
    std::vector<openvdb::Vec4I> oquads;
    openvdb::tools::volumeToMesh(*g, opts, otris, oquads, 0.0, m_Params.adaptivity, true);
    vtkSmartPointer<vtkPolyData> surf = vtkSmartPointer<vtkPolyData>::New();
    vtkSmartPointer<vtkPoints> vpts = vtkSmartPointer<vtkPoints>::New();
    vpts->SetDataTypeToDouble();
    vpts->SetNumberOfPoints(opts.size());
    for (size_t i = 0; i < opts.size(); ++i) {
      vpts->SetPoint(vtkIdType(i), opts[i][0], opts[i][1], opts[i][2]);
    }
    surf->SetPoints(vpts);
    vtkSmartPointer<vtkCellArray> polys = vtkSmartPointer<vtkCellArray>::New();
    vtkIdType ids[3];
    for (const openvdb::Vec3I &t : otris) {
      ids[0] = t[0]; ids[1] = t[1]; ids[2] = t[2];
      polys->InsertNextCell(3, ids);
    }
    for (const openvdb::Vec4I &q : oquads) {
      ids[0] = q[0]; ids[1] = q[1]; ids[2] = q[2];
      polys->InsertNextCell(3, ids);
      ids[0] = q[0]; ids[1] = q[2]; ids[2] = q[3];
      polys->InsertNextCell(3, ids);
    }
    surf->SetPolys(polys);
    num_dropped = 0;
    vtkSmartPointer<vtkPolyDataConnectivityFilter> conn = vtkSmartPointer<vtkPolyDataConnectivityFilter>::New();
    conn->SetInputData(surf);
    conn->SetExtractionModeToAllRegions();
    conn->ColorRegionsOn();
    conn->Update();
    int num_regions = conn->GetNumberOfExtractedRegions();
    vtkIdTypeArray *sizes = conn->GetRegionSizes();
    QList<int> keep;
    for (int i = 0; i < num_regions; ++i) {
      if (sizes->GetValue(i) >= m_Params.minComponent) keep << i; else ++num_dropped;
    }
    if (num_dropped > 0) {
      vtkSmartPointer<vtkPolyDataConnectivityFilter> sel = vtkSmartPointer<vtkPolyDataConnectivityFilter>::New();
      sel->SetInputData(surf);
      sel->SetExtractionModeToSpecifiedRegions();
      foreach (int i, keep) sel->AddSpecifiedRegion(i);
      sel->Update();
      vtkSmartPointer<vtkCleanPolyData> clean = vtkSmartPointer<vtkCleanPolyData>::New();
      clean->SetInputData(sel->GetOutput());
      clean->Update();
      surf = vtkSmartPointer<vtkPolyData>::New();
      surf->DeepCopy(clean->GetOutput());
    }
    vtkSmartPointer<vtkPolyDataNormals> normals = vtkSmartPointer<vtkPolyDataNormals>::New();
    normals->SetInputData(surf);
    normals->ConsistencyOn();
    normals->AutoOrientNormalsOn();
    normals->SplittingOff();
    normals->ComputePointNormalsOff();
    normals->ComputeCellNormalsOff();
    normals->Update();
    vtkSmartPointer<vtkPolyData> result = vtkSmartPointer<vtkPolyData>::New();
    result->DeepCopy(normals->GetOutput());
    //
    // the winding must point out of the enclosed volume; the normals filter does not guarantee it when it
    // computes no normals (measured 2026-09-26: fronts wound inward), so the signed volume decides
    //
    {
      double vol = 0;
      vtkCellArray *polys = result->GetPolys();
      vtkIdType npts;
      const vtkIdType *pts;
      polys->InitTraversal();
      while (polys->GetNextCell(npts, pts)) {
        if (npts != 3) continue;
        vec3_t a, b, c;
        result->GetPoint(pts[0], a.data());
        result->GetPoint(pts[1], b.data());
        result->GetPoint(pts[2], c.data());
        vol += (a*(b.cross(c)))/6.0;
      }
      if (vol < 0) {
        vtkSmartPointer<vtkReverseSense> reverse = vtkSmartPointer<vtkReverseSense>::New();
        reverse->SetInputData(result);
        reverse->ReverseCellsOn();
        reverse->ReverseNormalsOff();
        reverse->Update();
        result = vtkSmartPointer<vtkPolyData>::New();
        result->DeepCopy(reverse->GetOutput());
      }
    }
    return result;
  };

  m_Fronts.clear();
  auto make_offset = [&](double factor, bool record) -> openvdb::FloatGrid::Ptr {
    openvdb::FloatGrid::Ptr g = sdf->deepCopy();
    openvdb::tools::LevelSetTracker<openvdb::FloatGrid> tracker(*g);
    double total = factor*d_max, done = 0;
    const double cfl = 0.5*voxel;
    long num_extended = 0;
    size_t next_front = 0;
    while (done < total*(1 - 1e-9)) {
      double delta = std::min(cfl, total - done);
      if (record && next_front < m_Fractions.size()) {
        // stop exactly at the next recorded fraction
        delta = std::min(delta, std::max(m_Fractions[next_front]*total - done, 0.0));
      }
      done += delta;
      if (m_Params.variable && g->tree().activeTileCount() == 0) {
        //
        // in three passes, bit-identical to the serial loop below: (1) the voxels the extension grid does not hold
        // yet get their exact height, in parallel (the extension grid is only read); (2) the heights go into the
        // extension grid (serially: it changes its topology); (3) every voxel moves, in parallel over the leaves
        //
        typedef std::vector<std::pair<openvdb::Coord, float> > Found;
        tbb::enumerable_thread_specific<Found> found;
        FloatLeafManager leaves(g->tree());
        tbb::parallel_for(leaves.leafRange(), [&](const FloatLeafManager::LeafRange &range) {
          openvdb::FloatGrid::ConstAccessor aext = ext->getConstAccessor();
          Found &mine = found.local();
          for (FloatLeafManager::LeafRange::Iterator leaf = range.begin(); leaf; ++leaf) {
            for (auto it = leaf->cbeginValueOn(); it; ++it) {
              float h_p;
              if (aext.probeValue(it.getCoord(), h_p)) continue;
              openvdb::Vec3d x = g->indexToWorld(it.getCoord());
              vec3_t p;
              double hp;
              vec3_t n_unused; nearest(vec3_t(x[0], x[1], x[2]), p, hp, n_unused);
              mine.emplace_back(it.getCoord(), float(hp));
            }
          }
        });
        {
          openvdb::FloatGrid::Accessor aext = ext->getAccessor();
          for (const Found &f : found) {
            for (const auto &cf : f) aext.setValue(cf.first, cf.second);
            num_extended += long(f.size());
          }
        }
        tbb::parallel_for(leaves.leafRange(), [&](const FloatLeafManager::LeafRange &range) {
          openvdb::FloatGrid::ConstAccessor aext = ext->getConstAccessor();
          for (FloatLeafManager::LeafRange::Iterator leaf = range.begin(); leaf; ++leaf) {
            for (auto it = leaf->beginValueOn(); it; ++it) {
              float h_p = aext.getValue(it.getCoord());
              double alpha = std::max(0.0, std::min(1.0, double(h_p)/d_max));
              it.setValue(float(*it - sign*alpha*delta));
            }
          }
        });
      } else if (m_Params.variable) {
        openvdb::FloatGrid::Accessor aext = ext->getAccessor();
        for (openvdb::FloatGrid::ValueOnIter it = g->beginValueOn(); it; ++it) {
          float h_p;
          if (!aext.probeValue(it.getCoord(), h_p)) {
            openvdb::Vec3d x = g->indexToWorld(it.getCoord());
            vec3_t p;
            double hp;
            vec3_t n_unused; nearest(vec3_t(x[0], x[1], x[2]), p, hp, n_unused);
            h_p = float(hp);
            aext.setValue(it.getCoord(), h_p);
            ++num_extended;
          }
          double alpha = std::max(0.0, std::min(1.0, double(h_p)/d_max));
          it.setValue(float(*it - sign*alpha*delta));
        }
      } else {
        for (openvdb::FloatGrid::ValueOnIter it = g->beginValueOn(); it; ++it) {
          it.setValue(float(*it - sign*delta));
        }
      }
      tracker.track();
      if (record) {
        while (next_front < m_Fractions.size() && done >= m_Fractions[next_front]*total*(1 - 1e-9)) {
          openvdb::FloatGrid::Ptr fg = openvdb::tools::levelSetRebuild(*g, 0.0f, 3.0f);
          if (m_Params.frontSmooth > 0) {
            // the creases of the union front (where the offsets of two walls meet) are rounded at the scale of
            // the front's own distance; the marching clamps the nodes back into the band by the exact distance
            int width = std::max(1, int(m_Params.frontSmooth*done/voxel + 0.5));
            openvdb::FloatGrid::Ptr wide = openvdb::tools::levelSetRebuild(*fg, 0.0f, float(width + 3));
            openvdb::tools::LevelSetFilter<openvdb::FloatGrid> filter(*wide);
            filter.gaussian(width);
            fg = openvdb::tools::levelSetRebuild(*wide, 0.0f, 3.0f);
          }
          int dropped = 0;
          vtkSmartPointer<vtkPolyData> front = to_polydata(fg, dropped);
          m_Fronts.push_back(front);
          out << "  front " << m_Fronts.size() << " at " << done/scale << " (" << m_Fractions[next_front] << " of the offset): "
              << front->GetNumberOfPolys() << " triangles" << (dropped ? QString(", %1 fragment(s) dropped").arg(dropped) : QString("")) << "\n";
          ++next_front;
        }
      }
    }
    if (num_extended > 0) {
      out << "  offset field extended to " << num_extended << " voxels activated by the moving band\n";
    }
    return g;
  };
  // diagnosis (ENGRID_OFFSET_DEBUG set): the zero level set after every stage as OBJ files in the working directory
  const bool debug = getenv("ENGRID_OFFSET_DEBUG") != NULL;
  auto dump = [&](const char *stage, openvdb::FloatGrid::Ptr g) {
    if (!debug) return;
    std::vector<openvdb::Vec3s> dp; std::vector<openvdb::Vec3I> dt; std::vector<openvdb::Vec4I> dq;
    openvdb::tools::volumeToMesh(*g, dp, dt, dq, 0.0, 0.0, true);
    std::ofstream f(std::string("offset_debug_") + stage + ".obj");
    for (auto &p : dp) f << "v " << p[0] << " " << p[1] << " " << p[2] << "\n";
    for (auto &t : dt) f << "f " << t[0]+1 << " " << t[1]+1 << " " << t[2]+1 << "\n";
    for (auto &q : dq) f << "f " << q[0]+1 << " " << q[1]+1 << " " << q[2]+1 << "\nf " << q[0]+1 << " " << q[2]+1 << " " << q[3]+1 << "\n";
    out << "  debug: stage " << stage << " -> " << dp.size() << " points, " << g->activeVoxelCount() << " active voxels, background " << g->background() << "\n";
  };

  // diagnosis (ENGRID_OFFSET_PROBE="x,y,z0,z1"): values of a grid along a line in z
  auto probe = [&](const char *stage, openvdb::FloatGrid::Ptr g) {
    const char *spec = getenv("ENGRID_OFFSET_PROBE");
    if (!spec) return;
    double px, py, z0, z1;
    if (sscanf(spec, "%lf,%lf,%lf,%lf", &px, &py, &z0, &z1) != 4) return;
    openvdb::FloatGrid::ConstAccessor acc = g->getConstAccessor();
    openvdb::FloatGrid::ConstAccessor aext = m_Params.variable ? ext->getConstAccessor() : sdf->getConstAccessor();
    out << "  probe " << stage << " at x=" << px << " y=" << py << ": z value active alpha\n";
    for (double z = z0; z <= z1 + 1e-12; z += voxel) {
      openvdb::Coord c = g->transform().worldToIndexCellCentered(openvdb::Vec3d(px, py, z));
      out << "    " << z/scale << " " << acc.getValue(c)/scale << " " << (acc.isValueOn(c) ? 1 : 0) << " " << (m_Params.variable ? aext.getValue(c)/d_max : 1.0) << "\n";
    }
  };

  openvdb::FloatGrid::Ptr result;
  if (m_Params.direct) {
    //
    // The direct offset: phi = |d| - h(p), with |d| the unsigned distance to the piece's triangles over a band which
    // holds the largest offset plus two voxels, and h(p) the offset at the nearest point p. Its zero surface is the
    // boundary of the union of the nodes' balls wherever the nearest point's ball reaches farthest -- exact for a
    // uniform offset, within the slope limit's 15 percent of the union for a varying one, with a step where a medial
    // surface separates two different offsets (measured 2026-09: slits at concave junctions with large ratios, the
    // reason the global shell is propagated). No sign is needed, so the piece may be open: the surface appears on
    // both sides of the wall and the inner sheet is dropped by the pseudo-normal test below.
    //
    float bw = float(d_max/voxel + 2);
    result = openvdb::tools::meshToUnsignedDistanceField<openvdb::FloatGrid>(*xform, points, tris, std::vector<openvdb::Vec4I>(), bw);
    say(QString("unsigned distance: voxel %1, band %2 voxels, %3 active voxels, %4 MB, %5 s").arg(voxel/scale).arg(bw)
        .arg(result->activeVoxelCount()).arg(result->memUsage()/1048576.0).arg(timer.elapsed()/1000.0));
    typedef openvdb::tree::LeafManager<openvdb::FloatTree> LeafManager;
    LeafManager leaves(result->tree());
    const openvdb::math::Transform &xf = result->transform();
    {
      // CGAL builds the kd-tree of the distance queries on the first query, and not thread-safely (Kd_tree.h:
      // "THIS IS NOT THREADSAFE"): one serial query before the parallel loop
      vec3_t p, n_p;
      double h_p;
      nearest(vec3_t(points[0][0], points[0][1], points[0][2]), p, h_p, n_p);
    }
    tbb::parallel_for(leaves.leafRange(), [&](const LeafManager::LeafRange &range) {   // the CGAL tree is read only here
      for (LeafManager::LeafRange::Iterator leaf = range.begin(); leaf; ++leaf) {
        for (auto it = leaf->beginValueOn(); it; ++it) {
          openvdb::Vec3d x = xf.indexToWorld(it.getCoord());
          vec3_t p, n_p;
          double h_p;
          nearest(vec3_t(x[0], x[1], x[2]), p, h_p, n_p);
          it.setValue(float(it.getValue() - h_p));
        }
      }
    });
    say(QString("offset |d| - h(p) on the band, %1 s").arg(timer.elapsed()/1000.0));
  } else {
    result = make_offset(1.0, true);
    say(QString("offset propagated, %1 s").arg(timer.elapsed()/1000.0));
    dump("1_propagated", result);
    probe("0_sdf", sdf);
    probe("1_propagated", result);
    // the filters expect a standard narrow band: rebuild the level set around its zero crossing
    result = openvdb::tools::levelSetRebuild(*result, 0.0f, 3.0f);
    dump("2_rebuilt", result);
  }
  if (m_Params.smooth > 0 && !m_Params.direct) {
    openvdb::tools::LevelSetFilter<openvdb::FloatGrid> filter(*result);
    for (int k = 0; k < m_Params.smooth; ++k) {
      filter.meanCurvature();
    }
    out << m_Params.smooth << " mean-curvature smoothing iterations, " << timer.elapsed()/1000.0 << " s\n";
    dump("3_smoothed", result);
  }
  if (use_band && !m_Params.direct) {
    //
    // The clamp can only act on active voxels of the result. After the smoothing its band is 3 voxels wide;
    // where the surface has drifted farther than that beyond a bound, the whole band lies on the wrong side
    // of the bound and the clamp would leave the zero crossing at the band edge. So the result is first
    // rebuilt with a band wide enough to contain both bound surfaces (the reach of the offset plus a margin).
    //
    result = openvdb::tools::levelSetRebuild(*result, 0.0f, halfwidth);
    dump("4_wide", result);
    openvdb::FloatGrid::Ptr lo = openvdb::tools::levelSetRebuild(*make_offset(band_lo, false), 0.0f, halfwidth);
    openvdb::FloatGrid::Ptr hi = openvdb::tools::levelSetRebuild(*make_offset(band_hi, false), 0.0f, halfwidth);
    dump("5_lo", lo);
    dump("5_hi", hi);
    long n_lo = 0, n_hi = 0;
    auto clamp = [&](openvdb::FloatGrid::ConstAccessor &alo, openvdb::FloatGrid::ConstAccessor &ahi, float &v, const openvdb::Coord &c, long &c_lo, long &c_hi) {
      float vlo = alo.getValue(c), vhi = ahi.getValue(c);
      if (sign > 0) {
        if (v > vlo) { v = vlo; ++c_lo; }
        if (v < vhi) { v = vhi; ++c_hi; }
      } else {
        if (v < vlo) { v = vlo; ++c_lo; }
        if (v > vhi) { v = vhi; ++c_hi; }
      }
    };
    if (result->tree().activeTileCount() == 0) {
      // per voxel, in parallel over the leaves (bit-identical to the serial loop)
      tbb::enumerable_thread_specific<std::pair<long, long> > counts(std::make_pair(0L, 0L));
      FloatLeafManager leaves(result->tree());
      tbb::parallel_for(leaves.leafRange(), [&](const FloatLeafManager::LeafRange &range) {
        openvdb::FloatGrid::ConstAccessor alo = lo->getConstAccessor(), ahi = hi->getConstAccessor();
        std::pair<long, long> &cnt = counts.local();
        for (FloatLeafManager::LeafRange::Iterator leaf = range.begin(); leaf; ++leaf) {
          for (auto it = leaf->beginValueOn(); it; ++it) {
            float v = *it;
            clamp(alo, ahi, v, it.getCoord(), cnt.first, cnt.second);
            it.setValue(v);
          }
        }
      });
      for (const auto &cnt : counts) { n_lo += cnt.first; n_hi += cnt.second; }
    } else {
      openvdb::FloatGrid::ConstAccessor alo = lo->getConstAccessor(), ahi = hi->getConstAccessor();
      for (openvdb::FloatGrid::ValueOnIter it = result->beginValueOn(); it; ++it) {
        float v = *it;
        clamp(alo, ahi, v, it.getCoord(), n_lo, n_hi);
        it.setValue(v);
      }
    }
    dump("6_clamped", result);
    result = openvdb::tools::levelSetRebuild(*result, 0.0f, 3.0f);
    dump("7_final", result);
    say(QString("band [%1, %2] x offset: %3 voxels raised to the lower bound, %4 lowered to the upper bound, %5 s")
        .arg(band_lo).arg(band_hi).arg(n_lo).arg(n_hi).arg(timer.elapsed()/1000.0));
  }

  //
  // triangulation: fragments below the size threshold are dropped, the winding is made consistent and outward
  //
  int num_dropped = 0;
  m_Output = to_polydata(result, num_dropped);
  if (m_Params.direct || !boundary_edge.empty()) {
    // The unsigned distance puts a sheet on both sides of the wall: keep the triangles on the offset's side. An
    // open input (a duct wall between an unlayered inlet and outlet) has no inside for the level set either, so
    // its global shell carries the inner sheet too; left in, the exact clamp folded it onto the offset's side at
    // the lower bound, where every ray met it first (FinTest duct, 2026-11-03: 55 percent of the shell's
    // vertices "wrong side", every column 0.5 x the requested height, "column length / local height: median
    // 0.5"). The wrap beyond the open boundary is kept: it has no wrong side.
    vtkPolyData *both = m_Output;
    std::vector<vtkIdType> new_id(both->GetNumberOfPoints(), -1);
    vtkSmartPointer<vtkPoints> opts = vtkSmartPointer<vtkPoints>::New();
    opts->SetDataTypeToDouble();
    vtkSmartPointer<vtkCellArray> opolys = vtkSmartPointer<vtkCellArray>::New();
    long n_inner = 0, n_all = 0;
    std::vector<std::array<vtkIdType,3> > tri_ids;
    {
      vtkCellArray *polys = both->GetPolys();
      vtkIdType npts;
      const vtkIdType *pts;
      polys->InitTraversal();
      while (polys->GetNextCell(npts, pts)) {
        if (npts == 3) tri_ids.push_back({pts[0], pts[1], pts[2]});
      }
    }
    n_all = long(tri_ids.size());
    std::vector<char> outer_side(tri_ids.size(), 0);
    tbb::parallel_for(tbb::blocked_range<size_t>(0, tri_ids.size()), [&](const tbb::blocked_range<size_t> &range) {
      for (size_t t = range.begin(); t != range.end(); ++t) {
        vec3_t c(0, 0, 0);
        for (int k = 0; k < 3; ++k) {
          double xk[3];
          both->GetPoint(tri_ids[t][k], xk);
          c += (1.0/3.0)*vec3_t(xk[0], xk[1], xk[2]);
        }
        vec3_t p, n_p;
        double h_p;
        bool open = false;
        nearest(c, p, h_p, n_p, &open);
        outer_side[t] = (open || (c - p)*(sign*n_p) > 0) ? 1 : 0;
      }
    });
    for (size_t t = 0; t < tri_ids.size(); ++t) {
      const vtkIdType *pts = tri_ids[t].data();
      if (!outer_side[t]) { ++n_inner; continue; }
      vtkIdType ids[3];
      for (int k = 0; k < 3; ++k) {
        if (new_id[pts[k]] < 0) {
          double xk[3];
          both->GetPoint(pts[k], xk);
          new_id[pts[k]] = opts->InsertNextPoint(xk);
        }
        ids[k] = new_id[pts[k]];
      }
      opolys->InsertNextCell(3, ids);
    }
    vtkSmartPointer<vtkPolyData> outer = vtkSmartPointer<vtkPolyData>::New();
    outer->SetPoints(opts);
    outer->SetPolys(opolys);
    m_Output = outer;
    say(QString("inner sheet: %1 of %2 triangles dropped, %3 vertices stay").arg(n_inner).arg(n_all).arg(opts->GetNumberOfPoints()));
  }

  //
  // Smoothing and bounds on the triangulation itself: Gauss-Seidel Laplacian sweeps, and after every move -- and
  // once at the end in any case -- the vertex is clamped into the band along the exact direction to its nearest
  // point on the input triangles (not the voxelised distance): no vertex ends closer than the lower bound.
  //
  // Vertices in the band do not keep the TRIANGLES out of the input: the distance to the input is 1-Lipschitz, so
  // a triangle can reach the input only if it is large against the distance of its vertices -- at a sharp convex
  // feature of the input, where the offset is small against the voxel (measured 2026-09-28: factor 0.5, voxel
  // 0.01, lower bound 0.005; 14 edges of 0.014 .. 0.018 crossed the rim of the lid, and the rim itself passed
  // through triangles none of whose edges crossed). Every triangle which fails the bound is tested exactly
  // against the input triangles. A move of the smoothing which makes a triangle intersect is taken back; a
  // triangle which intersects at the end is refined (its longest edge split at the midpoint, the new vertex
  // clamped into the band) until none intersects: the triangulation gets the resolution the input needs there.
  //
  {
    vtkIdType n = m_Output->GetNumberOfPoints();
    std::vector<std::array<vtkIdType,3> > T;
    std::vector<std::vector<vtkIdType> > nb(n);
    {
      vtkCellArray *polys = m_Output->GetPolys();
      vtkIdType npts;
      const vtkIdType *pts;
      polys->InitTraversal();
      while (polys->GetNextCell(npts, pts)) {
        if (npts != 3) continue;
        T.push_back({pts[0], pts[1], pts[2]});
        for (vtkIdType k = 0; k < npts; ++k) {
          vtkIdType a = pts[k], b = pts[(k + 1) % npts];
          nb[a].push_back(b);
          nb[b].push_back(a);
        }
      }
    }
    std::vector<vec3_t> X(n);
    for (vtkIdType i = 0; i < n; ++i) m_Output->GetPoint(i, X[i].data());
    long n_lo = 0, n_hi = 0;
    //
    // The distance is signed by the pseudo-normal of the nearest feature: a vertex on the wrong side of the
    // input (distance < 0 in the direction of the offset) counts as below the lower bound and is placed on it
    // along the pseudo-normal, never mirrored into the band on the wrong side (measured 2026-09-27: at voxel
    // 0.01 and offset 0.001 the unsigned clamp left 1103 of 69232 vertices inside the wall, all at depths
    // between the two bounds). A vertex placed along a pseudo-normal may still be short of the lower bound at
    // a concave feature, so the clamp is repeated.
    //
    long n_wrong_side = 0, n_open = 0;
    // diagnosis (ENGRID_CLAMP_PROBE="x,y,z"): the clamp's view of every vertex within 1e-3 of the point
    vec3_t probe(0, 0, 0);
    bool use_probe = false;
    if (const char *spec = getenv("ENGRID_CLAMP_PROBE")) {
      QStringList parts = QString(spec).split(",");
      if (parts.size() == 3) { for (int k = 0; k < 3; ++k) probe[k] = parts[k].toDouble(); use_probe = true; }
    }
    auto side_distance = [&](const vec3_t &x) -> double {
      vec3_t p, n_p;
      double h_p;
      bool open = false;
      nearest(x, p, h_p, n_p, &open);
      vec3_t g = x - p;
      return (!open && g*(sign*n_p) < 0) ? 0.0 : g.abs();
    };
    // the counters of a clamp, explicit so that the per-vertex loops can run in parallel with one set per thread
    struct ClampCounts { long lo = 0, hi = 0, wrong_side = 0, open = 0; };
    auto clamp_counted = [&](vec3_t &x, ClampCounts &cc, double lo_min) -> double {
      long &n_lo = cc.lo, &n_hi = cc.hi, &n_wrong_side = cc.wrong_side, &n_open = cc.open;
      for (int rep = 0; rep < 5; ++rep) {
        vec3_t p, n_p;
        double h_p;
        bool open = false;
        nearest(x, p, h_p, n_p, &open);
        if (open && rep == 0) ++n_open;
        vec3_t g = x - p;
        double dist = g.abs();
        double lo = std::max(use_band ? band_lo : 0.0, lo_min)*h_p, hi = use_band ? band_hi*h_p : 1e300;
        vec3_t n_out = sign*n_p;   // the direction of the offset
        bool wrong_side = !open && (g*n_out < 0);
        if (use_probe && (x - probe).abs() < 1e-3) {
          out << "  clamp probe: x (" << x[0] << "," << x[1] << "," << x[2] << ") rep " << rep << " p (" << p[0] << "," << p[1] << "," << p[2]
              << ") n_p (" << n_p[0] << "," << n_p[1] << "," << n_p[2] << ") |n_p| " << n_p.abs() << " dist " << dist << " g.n_out " << g*n_out
              << " lo " << lo << " hi " << hi << (wrong_side ? " WRONG SIDE" : "") << "\n";
        }
        if (wrong_side || dist < 1e-12*h_p) {
          if (rep == 0) ++n_wrong_side;
          if (lo <= 0) { x = p; return 0.0; }
          x = p + lo*n_out;
          ++n_lo;
          continue;
        }
        if (dist < lo)      { x = p + (lo/dist)*g; ++n_lo; continue; }
        else if (dist > hi) { x = p + (hi/dist)*g; ++n_hi; return side_distance(x); }
        return dist;
      }
      return side_distance(x);
    };
    auto clamp = [&](vec3_t &x, double lo_min = 0.0) -> double {
      ClampCounts cc;
      double dist = clamp_counted(x, cc, lo_min);
      n_lo += cc.lo; n_hi += cc.hi; n_wrong_side += cc.wrong_side; n_open += cc.open;
      return dist;
    };
    //
    // the distance of every vertex, and the test of a triangle against the input
    //
    std::vector<double> D(n, 0.0);
    tbb::parallel_for(tbb::blocked_range<vtkIdType>(0, n), [&](const tbb::blocked_range<vtkIdType> &range) {
      for (vtkIdType i = range.begin(); i != range.end(); ++i) {
        vec3_t p, n_p;
        double h_p;
        bool open = false;
        nearest(X[i], p, h_p, n_p, &open);
        vec3_t g = X[i] - p;
        D[i] = (!open && g*(sign*n_p) < 0) ? 0.0 : g.abs();
      }
    });
    std::vector<std::vector<int> > v2t(n);
    for (size_t t = 0; t < T.size(); ++t) {
      for (int k = 0; k < 3; ++k) v2t[T[t][k]].push_back(int(t));
    }
    long n_exact = 0;
    auto longest_edge = [&](const std::array<vtkIdType,3> &t, int &k_max) -> double {
      double l_max = -1;
      for (int k = 0; k < 3; ++k) {
        double l = (X[t[k]] - X[t[(k + 1) % 3]]).abs();
        if (l > l_max) { l_max = l; k_max = k; }
      }
      return l_max;
    };
    auto hits = [&](const std::array<vtkIdType,3> &t) -> bool {
      // no point of a triangle is farther than 0.58 x its longest edge from its nearest vertex
      int k_max;
      double l_max = longest_edge(t, k_max);
      double d_min = std::min(D[t[0]], std::min(D[t[1]], D[t[2]]));
      if (0.6*l_max < 0.9*d_min) return false;
      ++n_exact;
      return tree.do_intersect(Triangle(Point(X[t[0]][0], X[t[0]][1], X[t[0]][2]), Point(X[t[1]][0], X[t[1]][1], X[t[1]][2]),
                                        Point(X[t[2]][0], X[t[2]][1], X[t[2]][2])));
    };
    //
    // Inside the lower bound with its vertices on it: a facet which spans a sharp convex feature of the input cuts
    // the corner without touching the input. Its centroid and the midpoints of its edges are measured; one of them
    // closer than 0.8 x the lower bound makes the facet one to refine (ConcaveConvex, 2026-09-28: 403 facets at
    // the rim of the lid, down to 0.0007 from the wall for a lower bound of 0.005; the columns of the prism layer
    // which end on them were 0.0014 long).
    //
    long n_close_tests = 0;
    auto too_close = [&](const std::array<vtkIdType,3> &t) -> bool {
      if (!use_band) return false;
      int k_max;
      double l_max = longest_edge(t, k_max);
      double d_min = std::min(D[t[0]], std::min(D[t[1]], D[t[2]]));
      if (0.6*l_max < 0.2*d_min) return false;
      ++n_close_tests;
      vec3_t sample[4];
      sample[0] = (1.0/3.0)*(X[t[0]] + X[t[1]] + X[t[2]]);
      for (int k = 0; k < 3; ++k) sample[k + 1] = 0.5*(X[t[k]] + X[t[(k + 1) % 3]]);
      for (int k = 0; k < 4; ++k) {
        vec3_t p, n_p;
        double h_p;
        bool open = false;
        nearest(sample[k], p, h_p, n_p, &open);
        vec3_t g = sample[k] - p;
        double dist = (!open && g*(sign*n_p) < 0) ? 0.0 : g.abs();
        if (dist < 0.8*band_lo*h_p) return true;
      }
      return false;
    };
    //
    // Every vertex is put into the band first, unconditionally. A displacement of the smoothing is a proposal:
    // it is taken back if more triangles around the vertex intersect the input after it than before.
    //
    auto count_hits = [&](vtkIdType i) -> int {
      int count = 0;
      for (int t : v2t[i]) if (hits(T[t])) ++count;
      return count;
    };
    //
    // The level set cannot hold an offset of a few voxels at a sharp convex corner of the input: measured on
    // ConcaveConvex (2026-09-30) the surface lies at 0.58 x the requested height at the corners of the lid rim
    // (height 2 voxels), at 0.82 x with half the voxel size, at 0.97 x at the corners of the cube (10 voxels).
    // The triangulation knows better: a vertex closer to the input than the height requested at its nearest point
    // is put at that height, along the line to that point. Not after a smoothing of the level set, which moves
    // the surface on purpose.
    //
    long n_snapped = 0;
    double snap_max = 0;
    if (m_Params.exactSnap && m_Params.smooth == 0) {
      // per vertex, in parallel (the count and the largest move are reduced over the threads)
      tbb::enumerable_thread_specific<std::pair<long, double> > snaps(std::make_pair(0L, 0.0));
      tbb::parallel_for(tbb::blocked_range<vtkIdType>(0, n), [&](const tbb::blocked_range<vtkIdType> &range) {
        std::pair<long, double> &mine = snaps.local();
        for (vtkIdType i = range.begin(); i != range.end(); ++i) {
          vec3_t p, n_p;
          double h_p;
          bool open = false;
          nearest(X[i], p, h_p, n_p, &open);
          vec3_t g = X[i] - p;
          double dist = g.abs();
          if (dist < 1e-12*h_p || (!open && g*(sign*n_p) < 0)) continue;
          // only outward: with a variable height the surface is the envelope of the balls around all points of the
          // input, which lies at or beyond the height of the nearest one; closer than that is the error of the grid
          if (dist >= h_p) continue;
          vec3_t x_new = p + (h_p/dist)*g;
          double moved = (x_new - X[i]).abs();
          if (moved > 1e-3*h_p) ++mine.first;
          mine.second = std::max(mine.second, moved);
          X[i] = x_new;
          D[i] = h_p;
        }
      });
      for (const auto &m : snaps) { n_snapped += m.first; snap_max = std::max(snap_max, m.second); }
      out << "exact distance: " << n_snapped << " of " << n << " vertices were closer than requested by more than 0.001 x their height and moved out, the largest move " << snap_max/scale << "\n";
    }
    const double w = m_Params.meshRelax;
    long n_first = 0, n_rejected = 0;
    if (use_band && !use_probe) {
      // per vertex, in parallel with one set of counters per thread (the probe's output needs the serial loop)
      tbb::enumerable_thread_specific<std::pair<ClampCounts, long> > counts;
      tbb::parallel_for(tbb::blocked_range<vtkIdType>(0, n), [&](const tbb::blocked_range<vtkIdType> &range) {
        std::pair<ClampCounts, long> &mine = counts.local();
        for (vtkIdType i = range.begin(); i != range.end(); ++i) {
          ClampCounts one;
          D[i] = clamp_counted(X[i], one, 0.0);
          if (one.lo + one.hi > 0) ++mine.second;
          mine.first.lo += one.lo; mine.first.hi += one.hi; mine.first.wrong_side += one.wrong_side; mine.first.open += one.open;
        }
      });
      for (const auto &m : counts) {
        n_lo += m.first.lo; n_hi += m.first.hi; n_wrong_side += m.first.wrong_side; n_open += m.first.open;
        n_first += m.second;
      }
    } else if (use_band) {
      for (vtkIdType i = 0; i < n; ++i) {
        long before = n_lo + n_hi;
        D[i] = clamp(X[i]);
        if (n_lo + n_hi > before) ++n_first;
      }
    }
    for (int sweep = 0; sweep < m_Params.meshSmooth; ++sweep) {
      for (vtkIdType i = 0; i < n; ++i) {
        if (nb[i].empty()) continue;
        vec3_t mean(0, 0, 0);
        for (vtkIdType j : nb[i]) mean += X[j];
        mean *= 1.0/nb[i].size();
        vec3_t x_old = X[i];
        double d_old = D[i];
        X[i] = (1 - w)*X[i] + w*mean;
        D[i] = use_band ? clamp(X[i]) : side_distance(X[i]);
        int after = count_hits(i);
        if (after == 0 && D[i] > 0) continue;
        vec3_t x_moved = X[i];
        double d_moved = D[i];
        X[i] = x_old;
        D[i] = d_old;
        if (d_moved <= 0 || after > count_hits(i)) {
          ++n_rejected;
        } else {
          X[i] = x_moved;
          D[i] = d_moved;
        }
      }
    }
    //
    // a triangle which intersects the input is refined: its longest edge is split, the new vertex clamped
    //
    auto edge_key = [](vtkIdType a, vtkIdType b) -> unsigned long long {
      return (static_cast<unsigned long long>(std::min(a, b)) << 32) | static_cast<unsigned long long>(std::max(a, b));
    };
    long n_split = 0, n_hit_first = -1, n_hit_left = 0, n_hit_best = 1L << 60, n_close_first = -1, n_close_left = 0;
    int rounds_without_progress = 0;
    int rounds = 0;
    const int max_rounds = 20;
    for (rounds = 0; rounds <= max_rounds; ++rounds) {
      std::vector<std::pair<double, int> > bad;
      long n_close = 0;
      for (size_t t = 0; t < T.size(); ++t) {
        bool hit = hits(T[t]);
        bool close = !hit && too_close(T[t]);
        if (hit || close) {
          int k_max;
          bad.push_back(std::make_pair(-longest_edge(T[t], k_max), int(t)));
          if (close) ++n_close;
        }
      }
      if (n_close_first < 0) n_close_first = n_close;
      n_close_left = n_close;
      std::sort(bad.begin(), bad.end());
      if (n_hit_first < 0) n_hit_first = long(bad.size());
      n_hit_left = long(bad.size());
      if (bad.empty() || rounds == max_rounds) break;
      // no progress: three rounds in a row which did not bring the number below the best one so far
      if (n_hit_left < n_hit_best) {
        n_hit_best = n_hit_left;
        rounds_without_progress = 0;
      } else if (++rounds_without_progress >= 3) {
        break;
      }
      std::unordered_map<unsigned long long, std::vector<int> > e2t;
      for (size_t t = 0; t < T.size(); ++t) {
        for (int k = 0; k < 3; ++k) e2t[edge_key(T[t][k], T[t][(k + 1) % 3])].push_back(int(t));
      }
      std::vector<char> touched(T.size(), 0);
      for (auto &bt : bad) {
        int k_max;
        longest_edge(T[bt.second], k_max);
        vtkIdType ea = T[bt.second][k_max], eb = T[bt.second][(k_max + 1) % 3];
        const std::vector<int> tris_e = e2t[edge_key(ea, eb)];
        bool free = true;
        for (int t : tris_e) if (touched[t]) free = false;
        if (!free) continue;
        vec3_t m = 0.5*(X[ea] + X[eb]);
        double d_m = clamp(m, 0.5);
        vtkIdType id_m = vtkIdType(X.size());
        X.push_back(m);
        D.push_back(d_m);
        for (int t : tris_e) {
          touched[t] = 1;
          int k = 0;
          for (k = 0; k < 3; ++k) {
            if ((T[t][k] == ea && T[t][(k + 1) % 3] == eb) || (T[t][k] == eb && T[t][(k + 1) % 3] == ea)) break;
          }
          if (k == 3) continue;
          vtkIdType a = T[t][k], b = T[t][(k + 1) % 3], c = T[t][(k + 2) % 3];
          T[t] = {a, id_m, c};
          T.push_back({id_m, b, c});
        }
        ++n_split;
      }
    }
    //
    // the result: points and triangles only
    //
    {
      vtkSmartPointer<vtkPolyData> pd = vtkSmartPointer<vtkPolyData>::New();
      vtkSmartPointer<vtkPoints> points = vtkSmartPointer<vtkPoints>::New();
      points->SetDataTypeToDouble();
      points->SetNumberOfPoints(vtkIdType(X.size()));
      for (size_t i = 0; i < X.size(); ++i) points->SetPoint(vtkIdType(i), X[i].data());
      pd->SetPoints(points);
      vtkSmartPointer<vtkCellArray> polys = vtkSmartPointer<vtkCellArray>::New();
      for (auto &t : T) {
        vtkIdType ids[3] = { t[0], t[1], t[2] };
        polys->InsertNextCell(3, ids);
      }
      pd->SetPolys(polys);
      m_Output = pd;
    }
    if (m_Params.meshSmooth > 0) {
      out << m_Params.meshSmooth << " Laplacian sweeps on the triangulation (relaxation " << w << "), " << n_lo << " moves clamped to the lower bound, "
          << n_hi << " to the upper bound, " << n_rejected << " moves taken back because a triangle would intersect the input\n";
    }
    if (use_band) {
      out << "exact clamp: " << n_first << " of " << n << " vertices moved into the band before the sweeps; " << n_wrong_side
          << " positions found on the wrong side of the input";
      if (n_open > 0) out << "; " << n_open << " clamps of vertices beyond its open boundary, without a side";
      out << "\n";
    }
    n_hit_first -= std::max(0L, n_close_first);
    n_hit_left  -= n_close_left;
    out << "triangles against the input: " << n_exact << " exact tests, " << n_hit_first << " intersecting and " << std::max(0L, n_close_first)
        << " inside the lower bound, " << n_split << " edge splits in " << rounds << " round(s), " << n_hit_left << " intersecting and " << n_close_left
        << " inside the lower bound left\n";
    if (n_hit_left > 0) {
      out << "warning: " << n_hit_left << " triangles of the offset surface still intersect the input (the refinement stopped after " << rounds
          << " rounds; the offset is too small for this voxel size)\n";
      int shown = 0;
      for (size_t t = 0; t < T.size() && shown < 10; ++t) {
        if (!hits(T[t])) continue;
        ++shown;
        int k_max;
        double l_max = longest_edge(T[t], k_max);
        vec3_t c = (1.0/3.0)*(X[T[t][0]] + X[T[t][1]] + X[T[t][2]]);
        out << "  triangle at (" << c[0]/scale << ", " << c[1]/scale << ", " << c[2]/scale << "), longest edge " << l_max/scale
            << ", distances of its vertices " << D[T[t][0]]/scale << ", " << D[T[t][1]]/scale << ", " << D[T[t][2]]/scale << "\n";
      }
    }
  }
  // back to the caller's units (the result and the recorded fronts)
  auto unscale = [&](vtkPolyData *pd) {
    if (!pd) return;
    double x[3];
    for (vtkIdType i = 0; i < pd->GetNumberOfPoints(); ++i) {
      pd->GetPoint(i, x);
      pd->GetPoints()->SetPoint(i, x[0]/scale, x[1]/scale, x[2]/scale);
    }
  };
  unscale(m_Output);
  for (auto &front : m_Fronts) unscale(front);
  out << "offset surface: " << m_Output->GetNumberOfPoints() << " points, " << m_Output->GetNumberOfPolys() << " triangles";
  if (num_dropped > 0) out << ", " << num_dropped << " fragment(s) below " << m_Params.minComponent << " triangles dropped";
  out << "; " << timer.elapsed()/1000.0 << " s\n";
  m_Report = report;
#endif
}
