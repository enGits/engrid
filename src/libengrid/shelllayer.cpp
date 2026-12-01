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
// CGAL before Qt: see vdboffsetsurface.cpp
#ifdef ENGRID_USE_OPENVDB
#include <tbb/parallel_for.h>   // TBB comes with OpenVDB, which the shell layer needs anyway; before Qt (its emit macro)
#endif
#include <CGAL/Simple_cartesian.h>
#include <CGAL/AABB_tree.h>
#include <CGAL/AABB_traits_3.h>
#include <CGAL/AABB_triangle_primitive_3.h>
#include <variant>

#include "shelllayer.h"
#include "guimainwindow.h"
#include "featuretree.h"
#include "geometrytools.h"
#include "deletevolumegrid.h"

#include <vtkCellArray.h>
#include <vtkDoubleArray.h>
#include <vtkIntArray.h>
#include <vtkPointData.h>
#include <vtkCellData.h>
#include <vtkPoints.h>
#include <vtkPolyData.h>
#include <vtkXMLPolyDataWriter.h>

#include <QElapsedTimer>
#include <QDir>
#include <QFileInfo>
#include <QTextStream>

#include <vector>
#include <map>
#include <set>
#include <list>
#include <array>
#include <cmath>
#include <algorithm>
#include <iostream>
#include <functional>
#include <memory>

using namespace GeometryTools;

namespace {

typedef CGAL::Simple_cartesian<double>                     K;
typedef K::Point_3                                         Point;
typedef K::Ray_3                                           Ray;
typedef K::Triangle_3                                      Triangle;
typedef std::vector<Triangle>::iterator                    TriangleIterator;
typedef CGAL::AABB_triangle_primitive_3<K, TriangleIterator> TrianglePrimitive;
typedef CGAL::AABB_traits_3<K, TrianglePrimitive>            TriangleTraits;
typedef CGAL::AABB_tree<TriangleTraits>                    TriangleTree;
typedef TriangleTree::Intersection_and_primitive_id<Ray>::Type RayIntersection;

/// a triangle surface with its CGAL tree
struct Surface
{
  std::vector<vec3_t>              points;
  std::vector<std::array<int,3> >  tris;
  std::vector<Triangle>            cgal;
  TriangleTree                     tree;

  void build()
  {
    cgal.clear();
    cgal.reserve(tris.size());
    for (size_t i = 0; i < tris.size(); ++i) {
      const vec3_t &a = points[tris[i][0]], &b = points[tris[i][1]], &c = points[tris[i][2]];
      cgal.push_back(Triangle(Point(a[0], a[1], a[2]), Point(b[0], b[1], b[2]), Point(c[0], c[1], c[2])));
    }
    tree.rebuild(cgal.begin(), cgal.end());
    tree.accelerate_distance_queries();
  }

  vec3_t closest(const vec3_t &x) const
  {
    Point p = tree.closest_point(Point(x[0], x[1], x[2]));
    return vec3_t(p[0], p[1], p[2]);
  }

  /// true when x is enclosed by the surface: the parity of the crossings of a ray in a fixed, slightly irrational direction
  bool inside(const vec3_t &x) const
  {
    vec3_t dir(0.57735026919, 0.57735026919 + 0.0137, 0.57735026919 - 0.0291);
    dir.normalise();
    vec3_t x2 = x + dir;
    Ray ray(Point(x[0], x[1], x[2]), Point(x2[0], x2[1], x2[2]));
    return (tree.number_of_intersected_primitives(ray) % 2) == 1;
  }

  /// first hit of the ray x + t*d (d a unit vector, t > 0) closer than t_max, ignoring the triangles in skip
  bool firstHit(const vec3_t &x, const vec3_t &d, double t_max, double &t, const std::vector<int> *skip = NULL) const
  {
    vec3_t x2 = x + d;
    Ray ray(Point(x[0], x[1], x[2]), Point(x2[0], x2[1], x2[2]));
    std::list<RayIntersection> hits;
    tree.all_intersections(ray, std::back_inserter(hits));
    bool found = false;
    t = t_max;
    for (std::list<RayIntersection>::iterator i = hits.begin(); i != hits.end(); ++i) {
      int id = int(i->second - cgal.begin());
      if (skip && std::find(skip->begin(), skip->end(), id) != skip->end()) {
        continue;
      }
      vec3_t xh;
      if (const Point *p = std::get_if<Point>(&(i->first))) {
        xh = vec3_t(p->x(), p->y(), p->z());
      } else if (const K::Segment_3 *s = std::get_if<K::Segment_3>(&(i->first))) {
        // the ray runs in the plane of the triangle: the nearer end of the common segment
        vec3_t x1(s->source().x(), s->source().y(), s->source().z());
        vec3_t x2s(s->target().x(), s->target().y(), s->target().z());
        xh = ((x1 - x)*d < (x2s - x)*d) ? x1 : x2s;
      } else {
        continue;
      }
      double th = (xh - x)*d;
      if (th > 1e-12 && th < t) {
        t = th;
        found = true;
      }
    }
    return found;
  }
};

double tetVolume(const vec3_t &a, const vec3_t &b, const vec3_t &c, const vec3_t &d)
{
  vec3_t u = b - a, v = c - a, w = d - a;
  vec3_t vw = v.cross(w);
  return (u*vw)/6.0;
}

vec3_t faceNormalVector(const vec3_t &a, const vec3_t &b, const vec3_t &c)
{
  vec3_t u = b - a, v = c - a;
  return u.cross(v);
}

/**
 * OpenFOAM's face pyramids of a wedge (checkMesh's test, and the cell_face_pyramid_min array of every saved grid):
 * the volume of the pyramid from each face to the centre of the cell, as a fraction of the cell's volume, the
 * smallest of the five. The base is wound so that its normal points away from the top (the VTK winding the layer
 * is written with); the five faces then face outward. Face centres, cell centre and pyramid volumes are computed
 * as primitiveMesh does (area-weighted fan about the mean of the corners; the centre is the volume-weighted centre
 * of the pyramids about the mean of the face centres). A right prism reads 1/6, and so does every affine image of
 * it -- a prism whose top is a translated copy of its base, however sheared, thin or stretched -- because volumes
 * scale alike under an affine map. The fraction falls when the top differs in shape from the base (rotated,
 * tapered: a frustum of area ratio 0 reads 0) and is negative when the centre lies outside a face: an inverted
 * cell. Measured on the review mesh of ConcaveConvexKnife S1 (2026-10-19, 14072 prisms): median 0.153; the
 * folded prism -0.014, the 1.4 degree top 0.016, the 3.6 degree top 0.027, the fin prisms 0.05 .. 0.07.
 */
double wedgeFacePyramidMin(vec3_t a, vec3_t b, vec3_t c, vec3_t A, vec3_t B, vec3_t C)
{
  vec3_t up = (A + B + C) - (a + b + c);
  if (faceNormalVector(a, b, c)*up > 0) {
    std::swap(b, c);
    std::swap(B, C);
  }
  const vec3_t *p[6] = { &a, &b, &c, &A, &B, &C };
  static const int faces[5][4] = { {0,1,2,-1}, {3,5,4,-1}, {0,3,4,1}, {1,4,5,2}, {2,5,3,0} };
  vec3_t fc[5], fn[5], c_est(0, 0, 0);
  for (int f = 0; f < 5; ++f) {
    int n = (faces[f][3] < 0) ? 3 : 4;
    vec3_t mean(0, 0, 0);
    for (int k = 0; k < n; ++k) mean += *p[faces[f][k]];
    mean *= 1.0/n;
    vec3_t sum_n(0, 0, 0), sum_ac(0, 0, 0);
    double sum_a = 0;
    for (int k = 0; k < n; ++k) {
      const vec3_t &p1 = *p[faces[f][k]], &p2 = *p[faces[f][(k + 1) % n]];
      vec3_t u1 = p1 - mean, u2 = p2 - mean;
      vec3_t nf = 0.5*u1.cross(u2);
      double area = nf.abs();
      sum_n  += nf;
      sum_a  += area;
      sum_ac += area*((1.0/3.0)*(p1 + p2 + mean));
    }
    fn[f] = sum_n;
    fc[f] = (sum_a > 1e-300) ? (1.0/sum_a)*sum_ac : mean;
    c_est += fc[f];
  }
  c_est *= 0.2;
  vec3_t c_vol(0, 0, 0);
  double v3 = 0;
  for (int f = 0; f < 5; ++f) {
    double pyr3 = fn[f]*(fc[f] - c_est);
    c_vol += pyr3*(0.75*fc[f] + 0.25*c_est);
    v3 += pyr3;
  }
  vec3_t cc = (fabs(v3) > 1e-300) ? (1.0/v3)*c_vol : c_est;
  double v3_total = 0, pyr3_min = 1e300;
  for (int f = 0; f < 5; ++f) {
    double pyr3 = fn[f]*(fc[f] - cc);
    v3_total += pyr3;
    pyr3_min = std::min(pyr3_min, pyr3);
  }
  if (fabs(v3_total) < 1e-300) return (pyr3_min < 0) ? -1.0 : 0.0;
  return pyr3_min/fabs(v3_total);
}

/// true if the smallest face pyramid of the wedge holds more than min_fraction of its volume (0 = the plain test)
bool wedgeFacePyramidsPositive(vec3_t a, vec3_t b, vec3_t c, vec3_t A, vec3_t B, vec3_t C, double min_fraction)
{
  return wedgeFacePyramidMin(a, b, c, A, B, C) > min_fraction;
}

double percentile(std::vector<double> v, double p)
{
  if (v.empty()) return 0;
  std::sort(v.begin(), v.end());
  size_t i = size_t(p*(v.size() - 1) + 0.5);
  return v[std::min(i, v.size() - 1)];
}

enum cause_t { Fine = 0, NoHit = 1, WallHit = 2, Inverted = 4, AreaRatio = 8, Angle = 16, TopInWall = 32, TopCross = 64, Thin = 128, Shape = 256 };

vec3_t bestColumn(const std::vector<vec3_t> &normals, double &margin);

/// the smallest of v.n over the unit normals n
double marginOf(const vec3_t &v, const std::vector<vec3_t> &normals)
{
  double m = 1;
  for (size_t i = 0; i < normals.size(); ++i) m = std::min(m, v*normals[i]);
  return m;
}

/**
 * The smallest number of sector columns which keep the margin sin_split to their faces at wall node i, or 1 if a
 * single column does or no valid partition exists. The triangles around the node are walked in their cyclic
 * order (an open fan at a border of the wall is walked from end to end); consecutive triangles joined by a
 * concave or flat edge are one block; a sector is a run of consecutive blocks; every partition of the cycle into
 * two or more sectors (boundaries on the convex edges only) is tried, fewest sectors first.
 */
int sectorsOf(int i, const Surface &wall, const std::vector<std::vector<int> > &n2t, double fluid_sign, double cos_flat, double sin_split)
{
  const std::vector<int> &tris = n2t[i];
  int k = int(tris.size());
  if (k < 2) return 1;
  // the two other corners of every triangle at i, in the triangle's winding: (a, b) with the edge i-a before i-b
  std::vector<int> ca(k), cb(k);
  for (int t = 0; t < k; ++t) {
    const std::array<int,3> &tri = wall.tris[tris[t]];
    int pos = (tri[0] == i) ? 0 : (tri[1] == i) ? 1 : 2;
    ca[t] = tri[(pos + 1) % 3];
    cb[t] = tri[(pos + 2) % 3];
  }
  // the cyclic walk: the triangle after t is the one whose edge i-a is t's edge i-b
  std::vector<int> order;
  std::vector<char> used(k, 0);
  int start = 0;
  // an open fan starts at a triangle whose edge i-a has no predecessor
  for (int t = 0; t < k; ++t) {
    bool has_prev = false;
    for (int u = 0; u < k; ++u) if (u != t && cb[u] == ca[t]) has_prev = true;
    if (!has_prev) { start = t; break; }
  }
  int cur = start;
  while (!used[cur]) {
    used[cur] = 1;
    order.push_back(cur);
    int next = -1;
    for (int u = 0; u < k; ++u) if (!used[u] && ca[u] == cb[cur]) { next = u; break; }
    if (next < 0) break;
    cur = next;
  }
  if (int(order.size()) != k) return 1;   // a non-manifold fan: left alone
  bool closed = (ca[order.front()] == cb[order.back()]);
  // normals and centroids in walk order
  std::vector<vec3_t> n(k), c(k);
  for (int j = 0; j < k; ++j) {
    const std::array<int,3> &tri = wall.tris[tris[order[j]]];
    vec3_t nn = faceNormalVector(wall.points[tri[0]], wall.points[tri[1]], wall.points[tri[2]]);
    double l = nn.abs();
    if (l < 1e-300) return 1;
    n[j] = (fluid_sign/l)*nn;
    c[j] = (1.0/3.0)*(wall.points[tri[0]] + wall.points[tri[1]] + wall.points[tri[2]]);
  }
  // the edge after triangle j (to j+1): a possible sector boundary unless it is concave (sharper than flat, the
  // next centroid on the fluid side of this triangle's plane); a flat edge may be cut -- the fan in front of a
  // flat face is a plain fan, and the cut across the cube face at a fin root is what lets the fin's two sheets
  // continue to the root corner
  int n_edges = closed ? k : k - 1;
  std::vector<char> convex(n_edges, 0);
  int n_convex = 0;
  for (int j = 0; j < n_edges; ++j) {
    int j2 = (j + 1) % k;
    vec3_t dc = c[j2] - c[j];
    double l = dc.abs();
    bool sharp = (n[j]*n[j2] < cos_flat);
    bool concave = sharp && l > 1e-300 && dc*n[j] > 1e-6*l;
    if (!concave) { convex[j] = 1; ++n_convex; }
  }
  if (n_convex < (closed ? 2 : 1)) return 1;
  // the blocks: runs of triangles between the edges which may be cut
  std::vector<int> block(k, 0);
  int nb = 0;
  for (int j = 0; j < k; ++j) {
    if (j > 0 && convex[j - 1]) ++nb;
    block[j] = nb;
  }
  ++nb;
  if (closed && !convex[k - 1]) {
    // the last and the first block are one
    for (int j = 0; j < k; ++j) if (block[j] == nb - 1) block[j] = 0;
    --nb;
  }
  if (nb < 2) return 1;
  // the normals of every block, then every partition of the cycle of blocks into contiguous sectors
  std::vector<std::vector<vec3_t> > bn(nb);
  for (int j = 0; j < k; ++j) bn[block[j]].push_back(n[j]);
  // a partition = the set of block boundaries which are sector boundaries; boundary b sits between block b and b+1
  // (mod nb for a closed fan); an open fan has nb - 1 boundaries, a closed one nb
  int n_bound = closed ? nb : nb - 1;
  if (n_bound > 20) return 1;
  int best_sectors = 1;
  for (int target = 2; target <= 4 && best_sectors < 2; ++target) {
  for (int mask = 1; mask < (1 << n_bound); ++mask) {
    int n_sec = 0;
    for (unsigned bits = static_cast<unsigned>(mask); bits; bits &= bits - 1) {
      ++n_sec;
    }
    int sectors = closed ? n_sec : n_sec + 1;
    if (sectors != target) continue;
    // the sectors: walk the blocks, cut at the chosen boundaries
    bool ok = true;
    int first = 0;
    if (closed) { for (int b = 0; b < nb; ++b) if (mask & (1 << b)) { first = (b + 1) % nb; break; } }
    std::vector<vec3_t> sec;
    for (int step = 0; step < nb && ok; ++step) {
      int b = (first + step) % nb;
      sec.insert(sec.end(), bn[b].begin(), bn[b].end());
      bool cut = (step == nb - 1) || (mask & (1 << (closed ? b : b)));
      if (!closed && b == nb - 1) cut = true;
      if (cut) {
        double m;
        bestColumn(sec, m);
        if (m < sin_split) ok = false;
        sec.clear();
      }
    }
    if (ok) { best_sectors = sectors; break; }
  }
  }
  return best_sectors;
}

/**
 * The best single column against a set of fluid-side unit normals: the unit vector v which maximises the smallest
 * v.n. The optimum of this max-min problem on the sphere is equidistant from one, two or three of the normals, so
 * the candidates are the normals themselves, the bisectors of every pair and, for every triple, the two directions
 * at equal angle to all three (the cross product of the two difference vectors). Exact for any number of normals,
 * and cheap for the dozen faces of a node.
 */
/// the scalar products of the unit vector v with the normals, ascending
std::vector<double> sortedDots(const vec3_t &v, const std::vector<vec3_t> &normals)
{
  std::vector<double> dots(normals.size());
  for (size_t i = 0; i < normals.size(); ++i) dots[i] = v*normals[i];
  std::sort(dots.begin(), dots.end());
  return dots;
}

/**
 * Lexicographic comparison of two columns at a node by their sorted scalar products: a is better than b when its
 * smallest is larger, or equal and the next smallest larger, and so on. Equal means within the tolerance of the
 * face normals of a surface mesh: the faces of the cube of ConcaveConvexKnife carry normals tilted by 5e-7, and
 * without the tolerance the max-min at the saddle (normals +x, -y, +z, -z; every vector in the z-plane keeps zero)
 * fell to (1,0,0) with -3.6e-7 instead of the bisector (1,-1,0)/sqrt(2) with -4.2e-7, which keeps 45 degrees to
 * the x and y faces where (1,0,0) lies in the plane of the box side as well (2026-10-16: one more degenerate prism).
 */
bool lexBetter(const std::vector<double> &a, const std::vector<double> &b, double tol = 1e-6)
{
  if (b.empty()) return !a.empty();
  for (size_t i = 0; i < a.size() && i < b.size(); ++i) {
    if (a[i] > b[i] + tol) return true;
    if (a[i] < b[i] - tol) return false;
  }
  return false;
}

vec3_t bestColumn(const std::vector<vec3_t> &normals, double &margin)
{
  vec3_t best(0, 0, 0);
  margin = -2;
  std::vector<double> best_dots;
  auto consider = [&](vec3_t v) {
    double l = v.abs();
    if (l < 1e-12) return;
    v *= 1.0/l;
    std::vector<double> dots = sortedDots(v, normals);
    if (lexBetter(dots, best_dots)) { best_dots = dots; margin = dots.empty() ? -2 : dots[0]; best = v; }
  };
  size_t k = normals.size();
  for (size_t i = 0; i < k; ++i) {
    consider(normals[i]);
    for (size_t j = i + 1; j < k; ++j) {
      consider(normals[i] + normals[j]);
      for (size_t l = j + 1; l < k; ++l) {
        vec3_t d1 = normals[i] - normals[j], d2 = normals[j] - normals[l];
        vec3_t v = d1.cross(d2);
        consider(v);
        consider(-1.0*v);
      }
    }
  }
  return best;
}

}

ShellLayer::ShellLayer()
{
  m_FluidSide = 1.0;
  m_NumStartFromBest = 0;
  m_NumFloorBlends = 0;
  m_NumFloorNodes = 0;
  m_MaxFloorBlend = 0;
  EG_TYPENAME;
  m_NumFailedColumns = 0;
  m_NumFailedPrisms = 0;
  m_NumTopCrossings = 0;
  m_NumSplitNodes = 0;
}

/// a file name as given on the command line or in the dialog: next to the case when relative (a case which has not
/// been saved yet has no folder and the file goes to the temp folder)
static QString caseRelativePath(const QString &file_name)
{
  if (!QFileInfo(file_name).isRelative()) return QDir::cleanPath(file_name);
  QString case_name = GuiMainWindow::pointer()->getFilename();
  QString dir = case_name.isEmpty() ? QDir::tempPath() : QFileInfo(case_name).absolutePath();
  return QDir::cleanPath(dir + "/" + file_name);
}

void ShellLayer::operate()
{
  QString report;
  QTextStream out(&report);
  QElapsedTimer timer;
  timer.start();
  m_NumFailedColumns = 0;
  m_NumFailedPrisms = 0;
  m_NumTopCrossings = 0;
  m_NumSplitNodes = 0;
  if (m_LayerCodes.isEmpty()) {
    EG_ERR_RETURN("shell layer: no boundary codes selected");
  }
  if (m_Params.shell.offset == 0) {
    EG_ERR_RETURN("shell layer: the offset of the shell is zero");
  }

  //
  // the wall as the user sees it (the node numbers change below): degenerate edges are reported
  //
  {
    QVector<vtkIdType> wall_cells;
    getSurfaceCells(m_LayerCodes, wall_cells, m_Grid);
    int num_degenerate = reportDegenerateEdges(wall_cells, "prism layer, wall");
    if (num_degenerate > 0) {
      out << "WARNING: the wall has " << num_degenerate << " degenerate edge(s) (coincident nodes, faces without area); the prisms on them "
          << "cannot be valid -- see the list above, and run the surface mesher again\n";
    }
  }

  //
  // surface grid only, like the classical layer
  //
  m_Part.trackGrid(m_Grid);
  {
    DeleteVolumeGrid delete_volume;
    delete_volume.setGrid(m_Grid);
    delete_volume.setAllCells();
    delete_volume();
  }
  m_Part.trackGrid(m_Grid);

  //
  // The layer vectors of BoundaryLayerOperation. Its settings are read for whatever the case defines (grouping);
  // everything the vectors depend on is then set from the parameters of this operation. The heights the
  // classical code computes on the way are of no interest: one layer of a height far below the mesh size keeps
  // every height limiter idle, and the vectors are normalised afterwards.
  //
  bool has_section = !GuiMainWindow::pointer()->getXmlSection("engrid/blayer/settings").isEmpty();
  readSettings();
  setAllCells();
  m_BoundaryLayerCodes.clear();
  {
    QList<int> codes = m_LayerCodes.values();
    std::sort(codes.begin(), codes.end());
    foreach (int bc, codes) m_BoundaryLayerCodes.append(bc);
  }
  QVector<vtkIdType> cells;
  getSurfaceCells(m_LayerCodes, cells, m_Grid);
  if (cells.isEmpty()) {
    EG_ERR_RETURN("shell layer: the selected boundary codes hold no surface cells");
  }
  double L_min = 1e300;
  foreach (vtkIdType id_cell, cells) {
    if (m_Grid->GetCellType(id_cell) != VTK_TRIANGLE) {
      EG_ERR_RETURN("shell layer: the wall must consist of triangles");
    }
    EG_GET_CELL(id_cell, m_Grid);
    for (int i = 0; i < 3; ++i) {
      vec3_t a, b;
      m_Grid->GetPoint(pts[i], a.data());
      m_Grid->GetPoint(pts[(i + 1) % 3], b.data());
      L_min = std::min(L_min, (a - b).abs());
    }
  }
  if (!has_section) {
    m_UseGrouping   = true;
    m_GroupingAngle = deg2rad(5.0);
  }
  //
  // the feature tree: the node types and the one feature angle come from it (the surface mesher's); a case opened
  // with its geometry has it, the batch driver builds it at the import -- without one the working mesh itself is
  // declared the geometry, as the classical layer does
  //
  if (!GuiMainWindow::pointer()->getFeatureTree()) {
    out << "no feature tree: the working mesh is declared the geometry (open the case with its geometry for the exact features)\n";
    GuiMainWindow::pointer()->storeCadInterfaces(true);
    if (!GuiMainWindow::pointer()->getFeatureTree()) {
      EG_ERR_RETURN("shell layer: the feature tree could not be built");
    }
  }
  m_FeatureAngle                       = GuiMainWindow::pointer()->getFeatureTree()->featureAngle();
  m_NumBoundaryLayerVectorRelaxations  = m_Params.vectorRelax;
  m_NumBoundaryLayerHeightRelaxations  = 0;
  m_FirstLayerHeight                   = 1e-6*L_min;
  m_StretchingRatio                    = 1.0;
  m_NumDesiredLayers                   = 1;
  m_NumBufferLayers                    = 0;
  m_FaceSizeLowerLimit                 = 0.0;
  m_FaceSizeUpperLimit                 = 1e10;
  m_FaceAngleLimit                     = M_PI;
  m_MaxHeightInGaps                    = 0.3;
  m_GapMode                            = 0;
  m_KeepFirstLayer                     = false;
  m_SmoothShellIterations              = 0;
  m_LaplaceShellSweeps                 = 0;
  m_PolyhedralBoundaryLayer            = false;
  m_TriangulateFarfield                = false;
  m_MergeTopLayer                      = false;
  m_VectorsOnly                        = true;   // the directions only: the classical heights are not used here
  vtkIdType n_grid = m_Grid->GetNumberOfPoints();
  QVector<vec3_t> x_grid(n_grid);
  for (vtkIdType id_node = 0; id_node < n_grid; ++id_node) {
    m_Grid->GetPoint(id_node, x_grid[id_node].data());
  }
  //
  // The vectors; then no wall triangle may have all three nodes on a knife edge (Oliver 2026-10-16): its three
  // columns lie in the plane of the fin and the prism has no volume (the apex triangle of the left fin of
  // ConcaveConvexKnife on the S1 mesh: one percent of its nominal volume). The edges of such a triangle which run
  // across the face -- both ends on a knife edge, the edge itself not on a feature line -- are split at their
  // midpoint (the face is planar there, so the new node lies on the geometry), which divides the triangle on the
  // other side of the edge as well, and the vectors are computed again with the new nodes in the mesh. A node
  // inside the triangle (the centroid, tried first) has only knife neighbours: the relaxation lays its column
  // into the fin and the prism goes through the wall. The midpoint has a neighbour off the knife edge, across the
  // split edge. The prisms on the triangles with one or two knife nodes keep half to two thirds of their volume
  // and stay as they are.
  //
  // The relaxation lays the first ring of face columns over as well: see neighbourWeight().
  //
  int n_split_total = 0;
  for (int round = 0; ; ++round) {
    computeBoundaryLayerVectors();
    {
      // the height limiters move the nodes and put them back; make sure of it
      double moved = 0;
      for (vtkIdType id_node = 0; id_node < n_grid; ++id_node) {
        vec3_t x;
        m_Grid->GetPoint(id_node, x.data());
        moved = std::max(moved, (x - x_grid[id_node]).abs());
        m_Grid->GetPoints()->SetPoint(id_node, x_grid[id_node].data());
      }
      if (moved > 1e-3*L_min) {
        out << "warning: the classical height limiters left nodes displaced by up to " << moved << "; restored\n";
      }
    }
    for (vtkIdType id_node = 0; id_node < n_grid; ++id_node) {
      if (m_BoundaryLayerNode[id_node]) {
        if (m_BoundaryLayerVectors[id_node].abs() < 1e-30) {
          EG_ERR_RETURN("shell layer: a layer vector vanished");
        }
        m_BoundaryLayerVectors[id_node].normalise();
      }
    }
    typedef QPair<vtkIdType,vtkIdType> edge_t;
    QSet<edge_t> split_edges;
    int n_knife_tris = 0;
    foreach (vtkIdType id_cell, cells) {
      EG_GET_CELL(id_cell, m_Grid);
      if (num_pts != 3 || !m_KnifeNode[pts[0]] || !m_KnifeNode[pts[1]] || !m_KnifeNode[pts[2]]) continue;
      ++n_knife_tris;
      // the edges across the face: both ends on a knife edge, the edge itself not on a feature line
      int n_marked = 0;
      double l_max = 0;
      edge_t e_max;
      for (int j = 0; j < 3; ++j) {
        vtkIdType a = pts[j], b = pts[(j + 1) % 3];
        edge_t e(std::min(a, b), std::max(a, b));
        double l = (x_grid[a] - x_grid[b]).abs();
        if (l > l_max) { l_max = l; e_max = e; }
        if (!m_FeatureEdges.contains(e)) { split_edges.insert(e); ++n_marked; }
      }
      if (n_marked == 0) split_edges.insert(e_max);   // three feature lines around one triangle: take the longest edge
    }
    if (split_edges.isEmpty() || round >= 3) {
      if (n_knife_tris > 0) out << "warning: " << n_knife_tris << " wall triangle(s) with all three nodes on a knife edge left after 3 rounds of splitting\n";
      break;
    }
    //
    // the marked edges get a node at their midpoint (on a face the mesh is the geometry, and the edge lies in the
    // face); every triangle of the grid holding one, two or three marked edges is divided into two, three or four
    const int k = split_edges.size();
    QHash<edge_t, vtkIdType> mid_node;
    {
      vtkIdType id_next = n_grid;
      foreach (const edge_t &e, split_edges) mid_node[e] = id_next++;
    }
    EG_VTKSP(vtkUnstructuredGrid, grid);
    allocateGrid(grid, m_Grid->GetNumberOfCells() + 3*k, n_grid + k);
    for (vtkIdType i = 0; i < n_grid; ++i) {
      grid->GetPoints()->SetPoint(i, x_grid[i].data());
      copyNodeData(m_Grid, i, grid, i);
    }
    vtkDataArray *new_type    = grid->GetPointData()->GetArray("node_type");
    vtkDataArray *new_entity  = grid->GetPointData()->GetArray("node_feature_entity");
    vtkDataArray *new_height  = m_Params.shell.variable ? grid->GetPointData()->GetArray(qPrintable(m_Params.heightArray)) : NULL;
    vtkDataArray *old_height  = m_Params.shell.variable ? m_Grid->GetPointData()->GetArray(qPrintable(m_Params.heightArray)) : NULL;
    x_grid.resize(n_grid + k);
    foreach (const edge_t &e, split_edges) {
      vtkIdType id_node = mid_node[e];
      vec3_t xm = 0.5*(x_grid[e.first] + x_grid[e.second]);
      grid->GetPoints()->SetPoint(id_node, xm.data());
      copyNodeData(m_Grid, e.first, grid, id_node);
      if (new_type)   new_type->SetComponent(id_node, 0, EG_SIMPLE_VERTEX);
      if (new_entity) new_entity->SetComponent(id_node, 0, 0);
      if (new_height && old_height) {
        new_height->SetComponent(id_node, 0, 0.5*(old_height->GetComponent(e.first, 0) + old_height->GetComponent(e.second, 0)));
      }
      x_grid[id_node] = xm;
    }
    int n_tris_divided = 0;
    for (vtkIdType id_cell = 0; id_cell < m_Grid->GetNumberOfCells(); ++id_cell) {
      EG_GET_CELL(id_cell, m_Grid);
      vtkIdType m[3] = { -1, -1, -1 };   // m[j] = the midpoint of the edge pts[j] -- pts[j+1], or -1
      int n_marked = 0;
      for (int j = 0; j < num_pts; ++j) {
        vtkIdType a = pts[j], b = pts[(j + 1) % num_pts];
        QHash<edge_t, vtkIdType>::const_iterator it = mid_node.find(edge_t(std::min(a, b), std::max(a, b)));
        if (it != mid_node.end()) {
          if (type_cell != VTK_TRIANGLE) EG_ERR_RETURN("shell layer: a knife edge to split belongs to a cell which is not a triangle");
          m[j] = it.value();
          ++n_marked;
        }
      }
      if (n_marked == 0) {
        vtkIdType id_new = grid->InsertNextCell(type_cell, num_pts, pts);
        copyCellData(m_Grid, id_cell, grid, id_new);
        continue;
      }
      ++n_tris_divided;
      // rotate so that the marked edges come first: one marked edge = (0,1); two = (0,1) and (1,2)
      int r = 0;
      if (n_marked == 1)      { while (m[r] == -1) ++r; }
      else if (n_marked == 2) { while (!(m[r] != -1 && m[(r + 1) % 3] != -1)) ++r; }
      vtkIdType a = pts[r], b = pts[(r + 1) % 3], c = pts[(r + 2) % 3];
      vtkIdType m_ab = m[r], m_bc = m[(r + 1) % 3], m_ca = m[(r + 2) % 3];
      QList<QVector<vtkIdType> > tris;
      if (n_marked == 1) {
        tris << (QVector<vtkIdType>() << a << m_ab << c) << (QVector<vtkIdType>() << m_ab << b << c);
      } else if (n_marked == 2) {
        tris << (QVector<vtkIdType>() << m_ab << b << m_bc) << (QVector<vtkIdType>() << m_ab << m_bc << c) << (QVector<vtkIdType>() << m_ab << c << a);
      } else {
        tris << (QVector<vtkIdType>() << a << m_ab << m_ca) << (QVector<vtkIdType>() << m_ab << b << m_bc)
             << (QVector<vtkIdType>() << m_ca << m_bc << c) << (QVector<vtkIdType>() << m_ab << m_bc << m_ca);
      }
      foreach (const QVector<vtkIdType> &t, tris) {
        vtkIdType id_new = grid->InsertNextCell(VTK_TRIANGLE, 3, t.data());
        copyCellData(m_Grid, id_cell, grid, id_new);
      }
    }
    out << "round " << round + 1 << ": " << n_knife_tris << " wall triangle(s) with all three nodes on a knife edge; " << k << " edge(s) across the face split at their midpoint, " << n_tris_divided << " triangles divided\n";
    makeCopy(grid, m_Grid);
    m_Part.setGrid(m_Grid);
    setAllCells();
    n_grid += k;
    n_split_total += k;
    cells.clear();
    getSurfaceCells(m_LayerCodes, cells, m_Grid);
  }
  if (n_split_total > 0) {
    out << n_split_total << " edge(s) between knife-edge nodes split at their midpoint; the vectors were computed again with the new nodes\n";
  }
  out << "layer vectors: feature angle " << rad2deg(m_FeatureAngle) << " deg (the feature tree's), " << m_Params.vectorRelax << " relaxations, grouping "
      << (m_UseGrouping ? "on" : "off") << ", " << timer.elapsed()/1000.0 << " s\n";
  out << "relaxation: " << m_NumStartFromBest << " nodes below " << m_Params.vectorMargin << " deg started from their max-min column; "
      << m_NumFloorNodes << " nodes were lifted out of a face in " << m_NumFloorBlends << " blends over the passes, largest blend fraction " << m_MaxFloorBlend << "\n";

  //
  // the wall with its own numbering
  //
  QVector<vtkIdType> old2new(n_grid, -1);
  QVector<vtkIdType> new2old;
  foreach (vtkIdType id_cell, cells) {
    EG_GET_CELL(id_cell, m_Grid);
    for (int i = 0; i < num_pts; ++i) {
      if (old2new[pts[i]] == -1) {
        old2new[pts[i]] = new2old.size();
        new2old.append(pts[i]);
      }
    }
  }
  const int n_wall = new2old.size();
  Surface wall;
  wall.points.resize(n_wall);
  for (int i = 0; i < n_wall; ++i) {
    wall.points[i] = x_grid[new2old[i]];
  }
  wall.tris.reserve(cells.size());
  foreach (vtkIdType id_cell, cells) {
    EG_GET_CELL(id_cell, m_Grid);
    wall.tris.push_back({int(old2new[pts[0]]), int(old2new[pts[1]]), int(old2new[pts[2]])});
  }
  wall.build();
  std::vector<std::vector<int> > n2n(n_wall), n2t(n_wall);
  {
    std::vector<std::set<int> > nb(n_wall);
    for (size_t i = 0; i < wall.tris.size(); ++i) {
      for (int k = 0; k < 3; ++k) {
        int a = wall.tris[i][k], b = wall.tris[i][(k + 1) % 3];
        nb[a].insert(b);
        nb[b].insert(a);
        n2t[a].push_back(int(i));
      }
    }
    for (int i = 0; i < n_wall; ++i) n2n[i].assign(nb[i].begin(), nb[i].end());
  }
  //
  // the feature edges of the wall (the mesh edges along the lines of the feature tree, see computeNodeTypes) and the
  // neighbours of every node across them
  //
  std::vector<std::vector<int> > feature_nb(n_wall);
  std::vector<std::vector<std::array<int,2> > > feature_tris(n_wall);   // the two triangles of each of those edges
  const double cos_feature = cos(m_FeatureAngle);   // the tree's angle, for the turn of a feature line and the flat edges of a sector
  {
    std::map<std::pair<int,int>, std::vector<int> > e2t;
    for (size_t t = 0; t < wall.tris.size(); ++t) {
      for (int k = 0; k < 3; ++k) {
        int a = wall.tris[t][k], b = wall.tris[t][(k + 1) % 3];
        e2t[std::make_pair(std::min(a, b), std::max(a, b))].push_back(int(t));
      }
    }
    for (auto &e : e2t) {
      if (e.second.size() != 2) continue;
      vtkIdType g1 = new2old[e.first.first], g2 = new2old[e.first.second];
      if (m_FeatureEdges.contains(qMakePair(std::min(g1, g2), std::max(g1, g2)))) {
        feature_nb[e.first.first].push_back(e.first.second);
        feature_nb[e.first.second].push_back(e.first.first);
        feature_tris[e.first.first].push_back({e.second[0], e.second[1]});
        feature_tris[e.first.second].push_back({e.second[0], e.second[1]});
      }
    }
    //
    // The wall must not fold over itself. Across an edge on no feature line the wall turns by less than the feature
    // angle, by the tree's own definition of a feature; a turn beyond 90 degrees there is a triangle wound against
    // its neighbours. TP1078 (2026-10-24): the tip faces of the wings taper to nothing over their last 0.9 mm, below
    // the 0.1 mm mesh size, and the surface mesher left 14 triangles opposing the CAD facet they lie on at the
    // wings' and fins' corners -- 23 such edges, all at the wings' corners, 7 of them beyond 150 degrees (180 at
    // the two corners where the layer failed after 12 minutes with 1 inverted prism and 13 top edges through the
    // top, every one of the 21 failing nodes within one ring of a fold); none on the knife and concave regression
    // walls (worst 22 and 36 degrees). No prism on a folded triangle can be valid and the volume mesher refuses a self-intersecting
    // surface, so the layer stops at once where the wall folds back onto itself (beyond 150 degrees) and reports
    // the rest; the edges with their two triangles go to a file beside the margins.
    //
    {
      struct Turn { int a, b, t1, t2; double deg; };
      std::vector<Turn> turns;
      int n_fold = 0;
      for (auto &e : e2t) {
        if (e.second.size() != 2) continue;
        vtkIdType g1 = new2old[e.first.first], g2 = new2old[e.first.second];
        if (m_FeatureEdges.contains(qMakePair(std::min(g1, g2), std::max(g1, g2)))) continue;
        const std::array<int,3> &tri1 = wall.tris[e.second[0]], &tri2 = wall.tris[e.second[1]];
        vec3_t n1 = faceNormalVector(wall.points[tri1[0]], wall.points[tri1[1]], wall.points[tri1[2]]);
        vec3_t n2 = faceNormalVector(wall.points[tri2[0]], wall.points[tri2[1]], wall.points[tri2[2]]);
        double l1 = n1.abs(), l2 = n2.abs();
        if (l1 < 1e-300 || l2 < 1e-300) continue;   // faces without area are reported above as degenerate edges
        double c = (n1*n2)/(l1*l2);
        if (c >= 0) continue;
        double deg = rad2deg(acos(std::max(-1.0, c)));
        turns.push_back({e.first.first, e.first.second, e.second[0], e.second[1], deg});
        if (deg > 150) ++n_fold;
      }
      if (!turns.empty()) {
        size_t worst = 0;
        for (size_t k = 1; k < turns.size(); ++k) {
          if (turns[k].deg > turns[worst].deg) worst = k;
        }
        // the edges (lines) with their two triangles (polys); cell data: the turn in degrees
        vtkSmartPointer<vtkPolyData> pd = vtkSmartPointer<vtkPolyData>::New();
        vtkSmartPointer<vtkPoints> pts = vtkSmartPointer<vtkPoints>::New();
        vtkSmartPointer<vtkCellArray> lines = vtkSmartPointer<vtkCellArray>::New();
        vtkSmartPointer<vtkCellArray> polys = vtkSmartPointer<vtkCellArray>::New();
        vtkSmartPointer<vtkDoubleArray> a_deg = vtkSmartPointer<vtkDoubleArray>::New();
        a_deg->SetName("turn");
        std::map<int,vtkIdType> local;
        auto id = [&](int i) -> vtkIdType {
          auto it = local.find(i);
          if (it != local.end()) return it->second;
          vtkIdType n = pts->InsertNextPoint(wall.points[i][0], wall.points[i][1], wall.points[i][2]);
          local[i] = n;
          return n;
        };
        for (const Turn &t : turns) {   // the lines come first in the cell order of a poly data
          lines->InsertNextCell(2);
          lines->InsertCellPoint(id(t.a));
          lines->InsertCellPoint(id(t.b));
          a_deg->InsertNextValue(t.deg);
        }
        for (const Turn &t : turns) {
          for (int tri : { t.t1, t.t2 }) {
            polys->InsertNextCell(3);
            for (int k = 0; k < 3; ++k) polys->InsertCellPoint(id(wall.tris[tri][k]));
            a_deg->InsertNextValue(t.deg);
          }
        }
        pd->SetPoints(pts);
        pd->SetLines(lines);
        pd->SetPolys(polys);
        pd->GetCellData()->AddArray(a_deg);
        QString file_name = caseRelativePath(QFileInfo(m_Params.marginFile).path() + "/shell_layer_wall_folds.vtp");
        vtkSmartPointer<vtkXMLPolyDataWriter> writer = vtkSmartPointer<vtkXMLPolyDataWriter>::New();
        writer->SetFileName(qPrintable(file_name));
        writer->SetInputData(pd);
        writer->Write();
        const vec3_t &xw = wall.points[turns[worst].a];
        QString msg = QString("the wall turns by more than 90 deg across %1 edge(s) which lie on no feature line, %2 of them by more than 150 deg (the wall folds back onto itself); the worst %3 deg at (%4, %5, %6); the edges with their triangles are in %7")
                      .arg(turns.size()).arg(n_fold).arg(turns[worst].deg).arg(xw[0]).arg(xw[1]).arg(xw[2]).arg(file_name);
        if (n_fold > 0) {
          EG_ERR_RETURN("shell layer: " + msg + " -- no prism on a folded triangle can be valid and the volume mesher refuses a self-intersecting surface: the surface mesh must be repaired there");
        }
        out << "WARNING: " << msg << " -- triangles wound against their neighbours or a crease missing from the feature tree; the prisms there cannot be good\n";
        cout << "shell layer: WARNING: " << qPrintable(msg) << endl;
      }
    }
  }

  //
  // the local height (the offset requested at the node) and the shell
  //
  std::vector<double> h(n_wall, fabs(m_Params.shell.offset));
  vtkSmartPointer<vtkDoubleArray> height;
  if (m_Params.shell.variable) {
    vtkDataArray *field = m_Grid->GetPointData()->GetArray(qPrintable(m_Params.heightArray));
    if (!field) {
      EG_ERR_RETURN("shell layer: the grid has no point field '" + m_Params.heightArray + "'");
    }
    height = vtkSmartPointer<vtkDoubleArray>::New();
    height->SetNumberOfValues(n_wall);
    for (int i = 0; i < n_wall; ++i) {
      double v = field->GetComponent(new2old[i], 0);
      height->SetValue(i, v);
      h[i] = fabs(m_Params.shell.offset)*v;
    }
  }
  vtkSmartPointer<vtkPolyData> shell_pd = vtkSmartPointer<vtkPolyData>::New();
  Surface shell;
  //
  // Pieces of their own for the nodes whose offset the shell's voxel cannot hold (below two voxels): the shell of
  // such a node comes from a fine level set of the wall around its cluster, built without propagation from the
  // unsigned distance (VdbOffsetSurface::Parameters::direct) at a quarter of the level's smallest offset. One
  // voxel for the whole wall cannot serve both ends of TP1078 (2026-10-23): 0.1 mm layers in the 0.3 mm slots under
  // the fin roots and 2 mm layers on the fuselage. At the slots' voxel (25 um) the narrow band held 1e9 voxels,
  // 55 GB, and the propagation ran for hours; at the fuselage's (0.25 mm) the slots were closed and the rays of
  // 7825 nodes found no shell within five heights (42 columns through the wall, 1866 inverted prisms). Every query
  // of a node goes to its own piece, every other node to the shell; a piece reaches 24 voxels beyond its nodes, so
  // the tops of neighbours of different levels come from surfaces which agree to the voxel.
  //
  struct Piece { Surface surf; int level; double voxel; int nodes; };
  std::vector<std::shared_ptr<Piece> > pieces;
  std::vector<int> piece_of(n_wall, -1);
  double shell_voxel = 0;
  Surface everything;   ///< every surface triangle of the case, for the side of the fluid (built on first use)
  auto shellOf = [&](int i) -> const Surface& { return piece_of[i] >= 0 ? pieces[piece_of[i]]->surf : shell; };
  double wall_area = 0;
  for (auto &t : wall.tris) wall_area += 0.5*faceNormalVector(wall.points[t[0]], wall.points[t[1]], wall.points[t[2]]).abs();
  auto to_surface = [&](vtkPolyData *pd, Surface &s) {
    s.points.clear();
    s.tris.clear();
    s.points.resize(pd->GetNumberOfPoints());
    for (vtkIdType i = 0; i < pd->GetNumberOfPoints(); ++i) pd->GetPoint(i, s.points[i].data());
    vtkCellArray *polys = pd->GetPolys();
    vtkIdType npts;
    const vtkIdType *pts;
    polys->InitTraversal();
    while (polys->GetNextCell(npts, pts)) {
      if (npts == 3) s.tris.push_back({int(pts[0]), int(pts[1]), int(pts[2])});
    }
    if (!s.tris.empty()) s.build();
  };
  //
  // The side of the shell is the fluid side of the wall, measured against the complete closed surface of the case:
  // a point a little off a wall triangle on the side of its winding normal lies in the fluid or not (ray parity
  // against every surface triangle, a majority over the wall). Neither the winding nor the level set of the wall
  // alone can tell: the orientation stage points the normals of a body inside the domain into the fluid
  // (concave_convex -- its classical vectors had to be reversed), and the wall of a duct whose inlet, outlet and
  // fin carry no layer is an open tube with no inside for the level set's own vote (FinTest duct-only,
  // 2026-11-03: the whole layer on the far side of the wall).
  //
  auto fluid_side = [&](QTextStream *msg) -> int {
    if (everything.tris.empty()) {
      everything.points.resize(m_Grid->GetNumberOfPoints());
      for (vtkIdType id_node = 0; id_node < m_Grid->GetNumberOfPoints(); ++id_node) m_Grid->GetPoint(id_node, everything.points[id_node].data());
      for (vtkIdType id_cell = 0; id_cell < m_Grid->GetNumberOfCells(); ++id_cell) {
        if (m_Grid->GetCellType(id_cell) != VTK_TRIANGLE) continue;
        EG_GET_CELL(id_cell, m_Grid);
        everything.tris.push_back({int(pts[0]), int(pts[1]), int(pts[2])});
      }
      everything.build();
    }
    long vote = 0, n_decisive = 0, n_sampled = 0;
    const size_t stride = std::max<size_t>(1, wall.tris.size()/500);
    for (size_t t = 0; t < wall.tris.size(); t += stride) {
      const vec3_t &a = wall.points[wall.tris[t][0]], &b = wall.points[wall.tris[t][1]], &c = wall.points[wall.tris[t][2]];
      vec3_t n = faceNormalVector(a, b, c);
      if (n.abs() < 1e-300) continue;
      n.normalise();
      vec3_t centre = (1.0/3.0)*(a + b + c);
      double eps = 0.25*std::min(h[wall.tris[t][0]], std::min(h[wall.tris[t][1]], h[wall.tris[t][2]]));
      ++n_sampled;
      bool in_plus = everything.inside(centre + eps*n), in_minus = everything.inside(centre - eps*n);
      if (in_plus == in_minus) continue;   // both in or both out: a thin part, a hole, a grazing ray -- no say
      vote += in_plus ? 1 : -1;
      ++n_decisive;
    }
    if (n_decisive == 0) {
      if (msg) {
        *msg << "shell side: none of " << n_sampled << " wall samples has the fluid on one side only (the surface is not closed?); the level set's own vote decides\n";
      }
      return 0;
    }
    int orientation = (vote >= 0) ? 1 : -1;
    if (msg) {
      *msg << "shell side: the wall's winding normals point " << (orientation > 0 ? "into" : "out of") << " the fluid ("
           << (vote >= 0 ? (n_decisive + vote)/2 : (n_decisive - vote)/2) << " of " << n_decisive << " decisive samples against the closed surface); the shell is offset to the fluid side\n";
    }
    return orientation;
  };
  auto build_shell = [&]() {
    vtkSmartPointer<vtkPolyData> surface = vtkSmartPointer<vtkPolyData>::New();
    vtkSmartPointer<vtkPoints> points = vtkSmartPointer<vtkPoints>::New();
    points->SetDataTypeToDouble();
    points->SetNumberOfPoints(n_wall);
    for (int i = 0; i < n_wall; ++i) points->SetPoint(i, wall.points[i].data());
    surface->SetPoints(points);
    vtkSmartPointer<vtkCellArray> polys = vtkSmartPointer<vtkCellArray>::New();
    for (auto &t : wall.tris) {
      vtkIdType ids[3] = { t[0], t[1], t[2] };
      polys->InsertNextCell(3, ids);
    }
    surface->SetPolys(polys);
    double h_min = *std::min_element(h.begin(), h.end()), h_max = *std::max_element(h.begin(), h.end());
    VdbOffsetSurface::Parameters p = m_Params.shell;
    p.liveOutput = true;
    p.orientation = fluid_side(&out);
    if (p.voxel <= 0) {
      // a quarter of the smallest offset as long as the narrow band (four voxels on each side) stays within 1e7
      // active voxels (about 100 MB and two minutes per build); beyond that the voxel grows with the wall area and
      // the offsets it cannot hold get pieces
      p.voxel = std::max(0.25*h_min, sqrt(8*wall_area/1e7));
    }
    out << "shell voxel " << p.voxel << " (offsets " << h_min << " .. " << h_max << ", wall area " << wall_area << ")\n";
    shell_voxel = p.voxel;
    cout << "shell voxel " << p.voxel << " (offsets " << h_min << " .. " << h_max << ", wall area " << wall_area << ")" << endl;
    VdbOffsetSurface offset;
    offset.setSurface(surface, height);
    offset.setParameters(p);
    offset.run();
    shell_pd->DeepCopy(offset.getOutput());
    out << offset.getReport();
    to_surface(shell_pd, shell);
    if (shell.tris.empty()) {
      EG_ERR_RETURN("shell layer: the offset shell is empty");
    }
    out << "shell ready, " << timer.elapsed()/1000.0 << " s\n";
  };
  //
  // The shell is built once, after the cap in gaps below, whenever the sign of the vectors can be told without it:
  // the cap needs only the wall and the vectors, and the first of two builds (before the cap, the second after it)
  // served the sign alone. Where the fluid side of the wall is undecided (no closed surface) the shell is built
  // first and the sign taken from it, as before.
  //
  const bool cap_in_gaps = m_Params.gapFraction > 0 && m_Params.shell.variable;
  const int side_of_fluid = cap_in_gaps ? fluid_side(NULL) : 0;
  bool shell_built = false;
  if (side_of_fluid == 0) {
    build_shell();
    shell_built = true;
  }
  //
  // The pieces are built where the shell fails a node: after the rays, around the nodes whose ray met the wall or
  // nothing within the band (TP1078's slots). A node whose offset is below two voxels but whose ray finds the shell
  // keeps it -- the propagated shell holds an offset below the voxel well on a smooth wall (ConcaveConvex: the gap
  // cap's 125 nodes at 0.4 voxels, clean after one smoothing pass; with pieces instead the face pyramid fell from
  // 0.074 to 0.004 and the case failed).
  //
  auto build_pieces = [&](const std::vector<int> &fine) {
    pieces.clear();
    std::fill(piece_of.begin(), piece_of.end(), -1);
    const double v_c = shell_voxel;
    if (fine.empty()) return;
    const double h_min = *std::min_element(h.begin(), h.end());
    // the side of the shell relative to the wall's winding, for the pieces (they have no level set to vote against)
    long side_vote = 0;
    for (size_t t = 0; t < wall.tris.size(); t += 1 + wall.tris.size()/2000) {
      const vec3_t &a = wall.points[wall.tris[t][0]], &b = wall.points[wall.tris[t][1]], &c = wall.points[wall.tris[t][2]];
      vec3_t n = faceNormalVector(a, b, c), centre = (1.0/3.0)*(a + b + c);
      side_vote += ((shell.closest(centre) - centre)*n > 0) ? 1 : -1;
    }
    const int orientation = side_vote >= 0 ? 1 : -1;
    const double v_0 = 0.25*h_min;   // level k: the voxel v_0 2^k for the offsets in [4 v_k, 8 v_k)
    auto level_of = [&](double hv) -> int { return std::max(0, int(floor(log2(std::max(hv, h_min)/(4*v_0)) + 1e-9))); };
    int K = 0;
    for (int i : fine) K = std::max(K, level_of(h[i]));
    long n_piece_nodes = 0;
    //
    // The pieces are independent of one another: they are collected as jobs over all levels, built in parallel
    // (every level set, triangulation and search tree of a piece is its own), and appended in the order of the
    // jobs -- the pieces, their numbering and the report are those of building them one after the other; only the
    // console lines of a piece's level set are not printed live (they are in the report).
    //
    struct PieceJob {
      int k; double v_k; std::vector<int> nodes; long n_tris; double area;
      vtkSmartPointer<vtkPolyData> input; vtkSmartPointer<vtkDoubleArray> height; VdbOffsetSurface::Parameters params;
      std::shared_ptr<Piece> piece; QString report;
    };
    std::vector<PieceJob> jobs;
    for (int k = 0; k <= K; ++k) {
      const double v_k = v_0*pow(2.0, k);
      std::vector<int> nodes;
      for (int i : fine) {
        if (level_of(h[i]) == k) nodes.push_back(i);
      }
      if (nodes.empty()) continue;
      // clusters: cells of 32 voxels, connected through their 26 neighbours
      const double cell = 32*v_k;
      std::map<std::array<long,3>, int> cell_id;
      std::vector<std::array<long,3> > cell_key;
      std::vector<int> node_cell(nodes.size());
      for (size_t j = 0; j < nodes.size(); ++j) {
        const vec3_t &x = wall.points[nodes[j]];
        std::array<long,3> key = { long(floor(x[0]/cell)), long(floor(x[1]/cell)), long(floor(x[2]/cell)) };
        auto f = cell_id.find(key);
        if (f == cell_id.end()) {
          f = cell_id.emplace(key, int(cell_key.size())).first;
          cell_key.push_back(key);
        }
        node_cell[j] = f->second;
      }
      std::vector<int> parent(cell_key.size());
      for (size_t c = 0; c < parent.size(); ++c) parent[c] = int(c);
      std::function<int(int)> find = [&](int c) -> int { while (parent[c] != c) { parent[c] = parent[parent[c]]; c = parent[c]; } return c; };
      for (size_t c = 0; c < cell_key.size(); ++c) {
        for (int dx = -1; dx <= 1; ++dx) {
          for (int dy = -1; dy <= 1; ++dy) {
            for (int dz = -1; dz <= 1; ++dz) {
              std::array<long,3> nk = { cell_key[c][0] + dx, cell_key[c][1] + dy, cell_key[c][2] + dz };
              auto f = cell_id.find(nk);
              if (f != cell_id.end()) {
                int a = find(int(c)), b = find(f->second);
                if (a != b) parent[a] = b;
              }
            }
          }
        }
      }
      // the clusters' boxes, grown by the reach of the shell around the level's nodes, merged where they overlap
      struct Box { vec3_t lo, hi; std::vector<int> nodes; };
      std::map<int, int> root_box;
      std::vector<Box> boxes;
      for (size_t j = 0; j < nodes.size(); ++j) {
        int r = find(node_cell[j]);
        auto f = root_box.find(r);
        if (f == root_box.end()) {
          f = root_box.emplace(r, int(boxes.size())).first;
          boxes.push_back(Box());
          boxes.back().lo = wall.points[nodes[j]];
          boxes.back().hi = wall.points[nodes[j]];
        }
        Box &b = boxes[f->second];
        for (int m = 0; m < 3; ++m) {
          b.lo[m] = std::min(b.lo[m], wall.points[nodes[j]][m]);
          b.hi[m] = std::max(b.hi[m], wall.points[nodes[j]][m]);
        }
        b.nodes.push_back(nodes[j]);
      }
      const double margin = 24*v_k;
      for (Box &b : boxes) {
        for (int m = 0; m < 3; ++m) { b.lo[m] -= margin; b.hi[m] += margin; }
      }
      bool merged = true;
      while (merged) {
        merged = false;
        for (size_t a = 0; a < boxes.size() && !merged; ++a) {
          for (size_t c = a + 1; c < boxes.size() && !merged; ++c) {
            bool overlap = true;
            for (int m = 0; m < 3; ++m) overlap = overlap && boxes[a].lo[m] <= boxes[c].hi[m] && boxes[c].lo[m] <= boxes[a].hi[m];
            if (overlap) {
              for (int m = 0; m < 3; ++m) {
                boxes[a].lo[m] = std::min(boxes[a].lo[m], boxes[c].lo[m]);
                boxes[a].hi[m] = std::max(boxes[a].hi[m], boxes[c].hi[m]);
              }
              boxes[a].nodes.insert(boxes[a].nodes.end(), boxes[c].nodes.begin(), boxes[c].nodes.end());
              boxes.erase(boxes.begin() + c);
              merged = true;
            }
          }
        }
      }
      for (Box &b : boxes) {
        // the piece: the wall triangles touching the box, their offsets capped at twice the level's largest (an
        // offset beyond that cannot shape the shell within reach of the level's nodes)
        const double h_cap = 16*v_k;
        std::vector<int> old2new(n_wall, -1);
        vtkSmartPointer<vtkPoints> ppts = vtkSmartPointer<vtkPoints>::New();
        ppts->SetDataTypeToDouble();
        vtkSmartPointer<vtkDoubleArray> ph = vtkSmartPointer<vtkDoubleArray>::New();
        vtkSmartPointer<vtkCellArray> ppolys = vtkSmartPointer<vtkCellArray>::New();
        double piece_area = 0;
        long n_tris = 0;
        for (auto &t : wall.tris) {
          bool inside = false;
          for (int k3 = 0; k3 < 3 && !inside; ++k3) {
            const vec3_t &x = wall.points[t[k3]];
            inside = x[0] >= b.lo[0] && x[0] <= b.hi[0] && x[1] >= b.lo[1] && x[1] <= b.hi[1] && x[2] >= b.lo[2] && x[2] <= b.hi[2];
          }
          if (!inside) continue;
          vtkIdType ids[3];
          for (int k3 = 0; k3 < 3; ++k3) {
            if (old2new[t[k3]] < 0) {
              old2new[t[k3]] = int(ppts->InsertNextPoint(wall.points[t[k3]].data()));
              ph->InsertNextValue(std::min(h[t[k3]], h_cap)/fabs(m_Params.shell.offset));
            }
            ids[k3] = old2new[t[k3]];
          }
          ppolys->InsertNextCell(3, ids);
          piece_area += 0.5*faceNormalVector(wall.points[t[0]], wall.points[t[1]], wall.points[t[2]]).abs();
          ++n_tris;
        }
        vtkSmartPointer<vtkPolyData> ppd = vtkSmartPointer<vtkPolyData>::New();
        ppd->SetPoints(ppts);
        ppd->SetPolys(ppolys);
        VdbOffsetSurface::Parameters pp = m_Params.shell;
        pp.direct = true;
        pp.liveOutput = false;
        pp.orientation = orientation;
        pp.smooth = 0;
        pp.meshSmooth = 0;   // the layer asks a piece only for ray hits and nearest points: the triangulation's regularity does not matter, its five sweeps over 10^5 vertices did (37 pieces, 13 min)
        // the band holds the capped offset plus two voxels on both sides of the wall: about 36 sheets; within 3e8
        // voxels per piece, else the voxel grows
        pp.voxel = std::max(v_k, sqrt(piece_area*36/3e8));
        PieceJob job;
        job.k = k; job.v_k = v_k; job.nodes = b.nodes; job.n_tris = n_tris; job.area = piece_area;
        job.input = ppd; job.height = ph; job.params = pp;
        jobs.push_back(job);
      }
    }
    auto build_job = [&](size_t j) {
      PieceJob &job = jobs[j];
      VdbOffsetSurface po;
      po.setSurface(job.input, job.height);
      po.setParameters(job.params);
      po.run();
      job.piece.reset(new Piece);
      job.piece->level = job.k;
      job.piece->voxel = job.params.voxel;
      job.piece->nodes = int(job.nodes.size());
      to_surface(po.getOutput(), job.piece->surf);
      job.report = po.getReport();
    };
#ifdef ENGRID_USE_OPENVDB
    tbb::parallel_for(size_t(0), jobs.size(), build_job);
#else
    for (size_t j = 0; j < jobs.size(); ++j) build_job(j);
#endif
    for (PieceJob &job : jobs) {
      cout << "shell piece (level " << job.k << ", voxel " << job.params.voxel << "): " << job.nodes.size() << " nodes with offsets "
           << 4*job.v_k << " .. " << 8*job.v_k << ", " << job.n_tris << " wall triangles, area " << job.area << endl;
      out << "shell piece (level " << job.k << ", voxel " << job.params.voxel << "): " << job.nodes.size() << " nodes with offsets "
          << 4*job.v_k << " .. " << 8*job.v_k << ", " << job.n_tris << " wall triangles, area " << job.area << "\n";
      out << job.report;
      if (job.piece->surf.tris.empty()) {
        out << "  the piece is empty: its nodes use the shell\n";
        continue;
      }
      pieces.push_back(job.piece);
      for (int i : job.nodes) piece_of[i] = int(pieces.size()) - 1;
      n_piece_nodes += long(job.nodes.size());
    }
    out << "shell pieces: " << pieces.size() << " for " << n_piece_nodes << " nodes with offsets below two voxels (" << 2*v_c << "), "
        << timer.elapsed()/1000.0 << " s\n";
    cout << "shell pieces: " << pieces.size() << " for " << n_piece_nodes << " nodes with offsets below two voxels (" << 2*v_c << "), "
         << timer.elapsed()/1000.0 << " s" << endl;
  };

  //
  // the side of the shell: the directions must point toward it (the winding of the wall decides the sign of
  // the classical vectors; an inward offset or a reversed wall flips all of them)
  //
  double sgn = 1.0;
  {
    // the shell lies on the fluid side of the wall: from a normal node (a smooth wall around it) along side x its
    // normal, where the closest point of the shell is -- the same vote, without the shell when it is not built yet
    std::vector<vec3_t> n_node;
    if (!shell_built) {
      n_node.assign(n_wall, vec3_t(0, 0, 0));
      for (auto &t : wall.tris) {
        vec3_t n = faceNormalVector(wall.points[t[0]], wall.points[t[1]], wall.points[t[2]]);
        for (int k = 0; k < 3; ++k) n_node[t[k]] += n;
      }
    }
    long vote = 0;
    for (int i = 0; i < n_wall; ++i) {
      if (m_NodeTypes[new2old[i]] != NormalNode) continue;
      if (shell_built) {
        vec3_t p = shellOf(i).closest(wall.points[i]);
        vote += ((p - wall.points[i])*m_BoundaryLayerVectors[new2old[i]] > 0) ? 1 : -1;
      } else {
        vote += (side_of_fluid*(n_node[i]*m_BoundaryLayerVectors[new2old[i]]) > 0) ? 1 : -1;
      }
    }
    if (vote < 0) {
      sgn = -1.0;
      out << "the layer vectors point away from the shell: reversed\n";
    }
  }
  std::vector<vec3_t> d(n_wall);
  auto read_directions = [&]() {
    for (int i = 0; i < n_wall; ++i) {
      vec3_t v = m_BoundaryLayerVectors[new2old[i]];
      v.normalise();
      m_BoundaryLayerVectors[new2old[i]] = v;
      d[i] = sgn*v;
    }
  };
  read_directions();
  //
  // the columns held by the termination (prepareBoundaryLayerVectors): in the plane of a patch without a layer, or
  // on the line of two; their tops are held there as well, after every move
  //
  std::vector<char> constrained(n_wall, 0);
  for (int i = 0; i < n_wall; ++i) constrained[i] = !m_ConstraintNormals[new2old[i]].empty();
  auto constrain_point = [&](int i, const vec3_t &x) -> vec3_t { return constrained[i] ? constrainPoint(new2old[i], wall.points[i], x) : x; };
  if (m_NumPlaneNodes + m_NumLineNodes > 0) {
    out << "termination: " << m_NumPlaneNodes << " columns held in the plane of a patch without a layer, " << m_NumLineNodes
        << " on the line of two such planes; start vectors turned by up to " << m_MaxConstraintTurn << " deg\n";
  }

  //
  // The cap in gaps: the exact distance function of the wall is sampled along every column; the nearest wall
  // point stays near the column's foot until the column crosses the medial surface, where it jumps to another
  // part of the wall. Where the wall met there faces the column (within the meeting angle; an oblique meeting
  // at a 90 degree corner is left alone) the height is limited to the gap fraction of the way to the medial
  // surface, and the shell is built again with the capped heights. Without the cap the sheets of the shell
  // merge into a ridge inside an acute wedge, the rays of the one wall pass the ridge and end among the tops
  // of the other wall, and the top folds over itself in the plane of the far sheet: ConcaveConvex, lid
  // underside over the cube top (opening about 11 degrees), 2026-10-03 -- columns 5 x the local height, 11
  // edges of the top through its own faces, TetGen stopped on the fold.
  //
  if (cap_in_gaps) {
    const double cos_meet = cos(deg2rad(m_Params.gapMeetingAngle));
    int n_capped = 0;
    double h_cut_max = 0, ratio_min = 1;
    for (int i = 0; i < n_wall; ++i) {
      double h_req = h[i];
      if (h_req <= 0) continue;
      double l_min = 1e99;
      for (size_t k = 0; k < n2n[i].size(); ++k) l_min = std::min(l_min, (wall.points[n2n[i][k]] - wall.points[i]).abs());
      double step = std::min(0.25*l_min, 0.1*h_req);
      if (step <= 0) continue;
      double s_max = h_req/m_Params.gapFraction;   // beyond this length a cap would not bite
      const vec3_t &x0 = wall.points[i];
      const vec3_t &v = d[i];
      vec3_t p_prev = x0;
      double d_prev = 0;
      for (double s = step; s <= s_max + step; s += step) {
        vec3_t x = x0 + s*v;
        TriangleTree::Point_and_primitive_id pp = wall.tree.closest_point_and_primitive(Point(x[0], x[1], x[2]));
        vec3_t p(pp.first[0], pp.first[1], pp.first[2]);
        double dist = (x - p).abs();
        bool jump = ((p - p_prev).abs() > 3*step + 0.5*dist) || (dist < d_prev - 0.1*step);
        if (jump) {
          // the wall met: its normal line against the column, taken a few steps on where the nearest point has
          // settled on the wall the column runs into (right at the medial surface it is ambiguous)
          double nv = 0;
          for (int k = 0; k <= 3; ++k) {
            vec3_t x_ahead = x0 + (s + k*step)*v;
            TriangleTree::Point_and_primitive_id pa = wall.tree.closest_point_and_primitive(Point(x_ahead[0], x_ahead[1], x_ahead[2]));
            int t = int(pa.second - wall.cgal.begin());
            vec3_t n = faceNormalVector(wall.points[wall.tris[t][0]], wall.points[wall.tris[t][1]], wall.points[wall.tris[t][2]]);
            n.normalise();
            nv = std::max(nv, fabs(n*v));
          }
          if (nv > cos_meet) {
            double s_free = s - 0.5*step;
            double h_cap = m_Params.gapFraction*s_free;
            if (h_cap < h[i]) {
              h_cut_max = std::max(h_cut_max, h[i] - h_cap);
              ratio_min = std::min(ratio_min, h_cap/h[i]);
              h[i] = h_cap;
              height->SetValue(i, h_cap/fabs(m_Params.shell.offset));
              ++n_capped;
            }
          }
          break;
        }
        p_prev = p;
        d_prev = dist;
      }
    }
    out << "cap in gaps (fraction " << m_Params.gapFraction << " of the way to the medial surface, meeting angle " << m_Params.gapMeetingAngle << " deg): "
        << n_capped << " of " << n_wall << " heights capped";
    if (n_capped > 0) {
      out << ", largest cut " << h_cut_max << ", smallest remaining fraction " << ratio_min
          << (shell_built ? "; the shell is built again\n" : "; the shell is built with the capped heights\n");
      if (shell_built) build_shell();
    } else {
      out << "\n";
    }
  }
  if (!shell_built) {
    build_shell();
    shell_built = true;
  }

  //
  // The margin of every column against the faces of its wall node: the smallest angle between the direction and
  // the planes of the adjacent wall faces (fluid side). A direction below zero dips into a face and the prism there
  // is folded. The best single column of the node is computed as well: where even that keeps less than the split
  // margin, no single column can serve the node (a knife edge: 0.7 deg, the box corner of ConcaveConvexKnife with
  // four normals 90 deg apart: 0 deg; a cube corner: 35 deg, a cube edge: 45 deg) and the node is marked for
  // splitting into sector columns. Reported and written with the wall to the margin file; not yet acted on.
  //
  std::vector<int> split_mark(n_wall, 0);
  {
    double fluid_sign = 0;
    for (size_t t = 0; t < wall.tris.size(); ++t) {
      const std::array<int,3> &tri = wall.tris[t];
      vec3_t n = faceNormalVector(wall.points[tri[0]], wall.points[tri[1]], wall.points[tri[2]]);
      fluid_sign += (n*(d[tri[0]] + d[tri[1]] + d[tri[2]]) >= 0) ? 1 : -1;
    }
    fluid_sign = (fluid_sign >= 0) ? 1.0 : -1.0;
    const double sin_split = sin(deg2rad(m_Params.splitMargin));
    const double cos_feature_split = cos(m_FeatureAngle);
    std::vector<double> margin(n_wall, 1.0), margin_best(n_wall, 1.0), margin_initial(n_wall, 1.0);
    std::vector<vec3_t> best(n_wall), initial(n_wall);
    int n_dip = 0, n_split = 0, n_concave = 0, i_worst = -1, i_worst_best = -1;
    for (int i = 0; i < n_wall; ++i) {
      std::vector<vec3_t> normals;
      for (size_t k = 0; k < n2t[i].size(); ++k) {
        const std::array<int,3> &tri = wall.tris[n2t[i][k]];
        vec3_t n = faceNormalVector(wall.points[tri[0]], wall.points[tri[1]], wall.points[tri[2]]);
        double l = n.abs();
        if (l < 1e-300) continue;
        normals.push_back((fluid_sign/l)*n);
      }
      if (normals.empty()) continue;
      margin[i] = marginOf(d[i], normals);
      best[i] = bestColumn(normals, margin_best[i]);
      // the vector the smoothing started from (the group normals combined, the knife rule applied), same sign as d
      initial[i] = m_InitialLayerVectors[new2old[i]];
      if (initial[i].abs() > 1e-300) initial[i].normalise();
      initial[i] *= sgn;
      margin_initial[i] = marginOf(initial[i], normals);
      if (margin[i] <= 0) ++n_dip;
      if (margin_best[i] < sin_split) {
        //
        // Can sector columns serve the node? The triangles around the node are walked in their cyclic order, and
        // every edge between two consecutive triangles is convex (the next triangle's centroid on the solid side
        // of the plane of the previous one), concave, or flat (within the feature angle). A concave or flat edge
        // never separates two sectors: prisms extruded from its two faces along different columns would overlap.
        // So the triangles joined by such edges form blocks, a sector is a run of consecutive blocks, and the
        // node is marked when some partition of the cycle into two or more sectors keeps the split margin in
        // every sector. The pipe foot of ConcaveConvexKnife (a 42 degree concave wedge, margin 21) is not
        // marked; the knife edges, the apex, the fin root corners and the box corner are.
        //
        int n_sectors = sectorsOf(i, wall, n2t, fluid_sign, cos_feature_split, sin_split);
        if (n_sectors >= 2) {
          ++n_split;
          split_mark[i] = n_sectors;
        } else {
          ++n_concave;
        }
      }
      if (i_worst < 0 || margin[i] < margin[i_worst]) i_worst = i;
      if (i_worst_best < 0 || margin_best[i] < margin_best[i_worst_best]) i_worst_best = i;
    }
    m_NumSplitNodes = n_split;
    out << "columns against the faces of their nodes: " << n_dip << " directions dip into a face";
    auto xyz = [](const vec3_t &x) { return QString("(%1, %2, %3)").arg(x[0]).arg(x[1]).arg(x[2]); };
    if (i_worst >= 0) out << " (worst " << rad2deg(asin(std::max(-1.0, std::min(1.0, margin[i_worst])))) << " deg at " << xyz(wall.points[i_worst]) << ")";
    out << "; " << n_split << " nodes where no single column keeps " << m_Params.splitMargin << " deg to all faces and sector columns would, marked for splitting (" << n_concave << " more below the margin in concave wedges, not marked)";
    if (i_worst_best >= 0) out << " (least possible " << rad2deg(asin(std::max(-1.0, std::min(1.0, margin_best[i_worst_best])))) << " deg at " << xyz(wall.points[i_worst_best]) << ")";
    out << "\n";
    // the wall with the margins: point fields margin, margin_best (degrees), split (0/1), direction, best column
    vtkSmartPointer<vtkPolyData> pd = vtkSmartPointer<vtkPolyData>::New();
    vtkSmartPointer<vtkPoints> points = vtkSmartPointer<vtkPoints>::New();
    points->SetDataTypeToDouble();
    points->SetNumberOfPoints(n_wall);
    for (int i = 0; i < n_wall; ++i) points->SetPoint(i, wall.points[i].data());
    vtkSmartPointer<vtkCellArray> polys = vtkSmartPointer<vtkCellArray>::New();
    for (size_t t = 0; t < wall.tris.size(); ++t) {
      vtkIdType ids[3] = { wall.tris[t][0], wall.tris[t][1], wall.tris[t][2] };
      polys->InsertNextCell(3, ids);
    }
    pd->SetPoints(points);
    pd->SetPolys(polys);
    vtkSmartPointer<vtkDoubleArray> a_margin = vtkSmartPointer<vtkDoubleArray>::New();
    vtkSmartPointer<vtkDoubleArray> a_best = vtkSmartPointer<vtkDoubleArray>::New();
    vtkSmartPointer<vtkIntArray> a_split = vtkSmartPointer<vtkIntArray>::New();
    vtkSmartPointer<vtkDoubleArray> a_dir = vtkSmartPointer<vtkDoubleArray>::New();
    vtkSmartPointer<vtkDoubleArray> a_bdir = vtkSmartPointer<vtkDoubleArray>::New();
    vtkSmartPointer<vtkDoubleArray> a_idir = vtkSmartPointer<vtkDoubleArray>::New();
    vtkSmartPointer<vtkDoubleArray> a_imargin = vtkSmartPointer<vtkDoubleArray>::New();
    a_margin->SetName("margin"); a_best->SetName("margin_best"); a_split->SetName("split"); a_dir->SetName("direction"); a_bdir->SetName("best_column");
    a_idir->SetName("initial_vector"); a_imargin->SetName("margin_initial");
    a_dir->SetNumberOfComponents(3); a_bdir->SetNumberOfComponents(3); a_idir->SetNumberOfComponents(3);
    auto deg = [](double s) { return rad2deg(asin(std::max(-1.0, std::min(1.0, s)))); };
    for (int i = 0; i < n_wall; ++i) {
      a_margin->InsertNextValue(deg(margin[i]));
      a_best->InsertNextValue(deg(margin_best[i]));
      a_imargin->InsertNextValue(deg(margin_initial[i]));
      a_split->InsertNextValue(split_mark[i]);
      a_dir->InsertNextTuple3(d[i][0], d[i][1], d[i][2]);
      a_bdir->InsertNextTuple3(best[i][0], best[i][1], best[i][2]);
      a_idir->InsertNextTuple3(initial[i][0], initial[i][1], initial[i][2]);
    }
    pd->GetPointData()->AddArray(a_margin);
    pd->GetPointData()->AddArray(a_best);
    pd->GetPointData()->AddArray(a_imargin);
    pd->GetPointData()->AddArray(a_split);
    pd->GetPointData()->AddArray(a_idir);
    pd->GetPointData()->AddArray(a_dir);
    pd->GetPointData()->AddArray(a_bdir);
    //
    // the classification of the node (Oliver 2026-10-16: the extrusion vector needs reliable node types): the
    // layer's type, the feature edges at the node and how many of them are convex, the turn of the feature line
    // at a node with two feature edges, the surface mesher's type, and the grid's node id for the picker
    //
    {
      vtkSmartPointer<vtkIntArray> a_type = vtkSmartPointer<vtkIntArray>::New();
      vtkSmartPointer<vtkIntArray> a_nfe = vtkSmartPointer<vtkIntArray>::New();
      vtkSmartPointer<vtkIntArray> a_conv = vtkSmartPointer<vtkIntArray>::New();
      vtkSmartPointer<vtkDoubleArray> a_turn = vtkSmartPointer<vtkDoubleArray>::New();
      vtkSmartPointer<vtkIntArray> a_mtype = vtkSmartPointer<vtkIntArray>::New();
      vtkSmartPointer<vtkIntArray> a_knife = vtkSmartPointer<vtkIntArray>::New(); a_knife->SetName("knife");
      vtkSmartPointer<vtkIntArray> a_id = vtkSmartPointer<vtkIntArray>::New();
      a_type->SetName("layer_node_type"); a_nfe->SetName("feature_edges"); a_conv->SetName("convex_edges");
      a_turn->SetName("line_turn"); a_mtype->SetName("mesher_node_type"); a_id->SetName("node_id");
      vtkDataArray *mesher_type = m_Grid->GetPointData()->GetArray("node_type");
      auto centroid = [&](int t) -> vec3_t { vec3_t c = wall.points[wall.tris[t][0]] + wall.points[wall.tris[t][1]] + wall.points[wall.tris[t][2]]; c *= 1.0/3.0; return c; };
      for (int i = 0; i < n_wall; ++i) {
        vtkIdType id_node = new2old[i];
        int t = (m_NodeTypes[id_node] == CornerNode) ? 3 : ((m_NodeTypes[id_node] == EdgeNode) ? 2 : 1);
        int n_convex = 0;
        for (size_t e = 0; e < feature_tris[i].size(); ++e) {
          // the edge is convex when the centroid of the second face lies on the solid side of the first
          int t1 = feature_tris[i][e][0], t2 = feature_tris[i][e][1];
          const std::array<int,3> &tri = wall.tris[t1];
          vec3_t n1 = fluid_sign*faceNormalVector(wall.points[tri[0]], wall.points[tri[1]], wall.points[tri[2]]);
          vec3_t c1 = centroid(t1), c2 = centroid(t2);
          double dot = n1[0]*(c2[0] - c1[0]) + n1[1]*(c2[1] - c1[1]) + n1[2]*(c2[2] - c1[2]);
          if (dot < 0) ++n_convex;
        }
        double turn = -1;
        if (feature_nb[i].size() == 2) {
          vec3_t u1 = wall.points[i] - wall.points[feature_nb[i][0]], u2 = wall.points[feature_nb[i][1]] - wall.points[i];
          double l1 = u1.abs(), l2 = u2.abs();
          if (l1 > 1e-300 && l2 > 1e-300) turn = rad2deg(acos(std::max(-1.0, std::min(1.0, (u1*u2)/(l1*l2)))));
        }
        a_type->InsertNextValue(t);
        a_nfe->InsertNextValue(int(feature_nb[i].size()));
        a_conv->InsertNextValue(n_convex);
        a_turn->InsertNextValue(turn);
        a_mtype->InsertNextValue(mesher_type ? int(mesher_type->GetComponent(id_node, 0)) : -1);
        a_knife->InsertNextValue(m_KnifeNode[id_node] ? 1 : 0);
        a_id->InsertNextValue(int(id_node));
      }
      pd->GetPointData()->AddArray(a_type);
      pd->GetPointData()->AddArray(a_nfe);
      pd->GetPointData()->AddArray(a_conv);
      pd->GetPointData()->AddArray(a_turn);
      pd->GetPointData()->AddArray(a_mtype);
      pd->GetPointData()->AddArray(a_knife);
      pd->GetPointData()->AddArray(a_id);
    }
    QString file_name = caseRelativePath(m_Params.marginFile);
    vtkSmartPointer<vtkXMLPolyDataWriter> writer = vtkSmartPointer<vtkXMLPolyDataWriter>::New();
    writer->SetFileName(qPrintable(file_name));
    writer->SetInputData(pd);
    writer->Write();
    out << "the wall with the vectors of every node (initial_vector = before the smoothing, direction = after it, best_column = the max-min column; margin_initial, margin, margin_best in degrees, split = number of sectors or 0) and the node classification (layer_node_type 1 normal / 2 edge / 3 corner, feature_edges, convex_edges, line_turn, mesher_node_type, node_id) written to " << file_name << "\n";
  }
  if (m_Params.typesOnly) {
    out << "node types only: the classification is in the grid (node_layer_type, node_feature_edges) and in the margin file; the layer is not built\n";
    m_Report = report;
    cout << qPrintable(m_Report);
    return;
  }

  //
  // first tops: the ray onto the shell; a ray without a usable hit (none within the limit, or the wall first)
  // takes the point of the shell nearest to where it would have ended, so every top lies on the shell
  //
  const double cos_angle = cos(deg2rad(m_Params.maxAngle));
  std::vector<vec3_t> top(n_wall);
  std::vector<double> length(n_wall, 0.0);
  std::vector<int>    node_cause(n_wall, Fine), tri_cause(wall.tris.size(), Fine);
  long n_nohit = 0, n_wallhit = 0, n_inverted = 0, n_area = 0, n_angle = 0, n_topwall = 0, n_cross = 0, n_thin = 0, n_shape = 0;
  double thin_min = 1, top_angle_min = 180;
  // the ray of node i onto its shell: 0 = hit within the band, 1 = hit beyond the band's upper bound, 2 = no hit within
  // the limit, 3 = the wall first
  const double band_hi = m_Params.shell.bandHi > 0 ? m_Params.shell.bandHi : 2.0;
  auto cast = [&](int i) -> int {
    double limit = m_Params.rayLimit*h[i];
    double t_shell, t_wall;
    const Surface &sh = shellOf(i);
    bool hit_shell = sh.firstHit(wall.points[i], d[i], limit, t_shell);
    bool hit_wall  = wall.firstHit(wall.points[i], d[i], hit_shell ? t_shell : limit, t_wall, &n2t[i]);
    if (hit_wall) {
      top[i] = sh.closest(wall.points[i] + 0.5*t_wall*d[i]);
      return 3;
    } else if (!hit_shell) {
      top[i] = sh.closest(wall.points[i] + h[i]*d[i]);
      return 2;
    }
    top[i] = wall.points[i] + t_shell*d[i];
    return t_shell > band_hi*h[i] ? 1 : 0;
  };
  std::vector<int> ray_result(n_wall, 0);
  for (int i = 0; i < n_wall; ++i) {
    ray_result[i] = cast(i);
    top[i] = constrain_point(i, top[i]);
    if (ray_result[i] == 3) ++n_wallhit;
    if (ray_result[i] == 2) ++n_nohit;
  }
  out << "rays: " << n_nohit << " without a hit within " << m_Params.rayLimit << " x the height, " << n_wallhit
      << " into the wall; these tops take the nearest point of the shell\n";
  //
  // the check of the layer: a column must not pass through the wall, a prism must not be inverted or twisted
  // (validity); the area ratio and the angle of its top and bottom face are quality bounds
  //
  // the edges of the wall (= of the top) with their triangles, for the self-intersection test of the top
  std::vector<std::array<int,4> > edges;   // a, b, t1, t2 (t2 = -1 on a free edge)
  {
    std::map<std::pair<int,int>, int> e2i;
    for (size_t t = 0; t < wall.tris.size(); ++t) {
      for (int k = 0; k < 3; ++k) {
        int a = wall.tris[t][k], b = wall.tris[t][(k + 1) % 3];
        std::pair<int,int> key(std::min(a, b), std::max(a, b));
        std::map<std::pair<int,int>, int>::iterator i = e2i.find(key);
        if (i == e2i.end()) {
          e2i[key] = int(edges.size());
          edges.push_back({key.first, key.second, int(t), -1});
        } else {
          edges[i->second][3] = int(t);
        }
      }
    }
  }
  Surface top_surface;
  top_surface.tris = wall.tris;
  double fp_min = 1;
  auto check = [&](QString label) -> long {
    n_wallhit = n_inverted = n_area = n_angle = n_topwall = n_cross = n_thin = n_shape = 0;
    thin_min = 1;
    top_angle_min = 180;
    fp_min = 1;
    for (int i = 0; i < n_wall; ++i) {
      node_cause[i] = Fine;
      vec3_t c = top[i] - wall.points[i];
      double l = c.abs();
      length[i] = l;
      if (l < 1e-300) {
        node_cause[i] = WallHit;
        ++n_wallhit;
        continue;
      }
      c *= 1.0/l;
      double t_wall;
      if (wall.firstHit(wall.points[i], c, l, t_wall, &n2t[i])) {
        node_cause[i] = WallHit;
        ++n_wallhit;
      }
    }
    for (size_t t = 0; t < wall.tris.size(); ++t) {
      tri_cause[t] = Fine;
      const std::array<int,3> &tri = wall.tris[t];
      const vec3_t &a = wall.points[tri[0]], &b = wall.points[tri[1]], &c = wall.points[tri[2]];
      const vec3_t &A = top[tri[0]], &B = top[tri[1]], &C = top[tri[2]];
      vec3_t n_b = faceNormalVector(a, b, c), n_t = faceNormalVector(A, B, C);
      vec3_t d_sum = d[tri[0]] + d[tri[1]] + d[tri[2]];
      double s = (n_b*d_sum >= 0) ? 1.0 : -1.0;
      //
      // Validity is what checkMesh asks of the cell (Oliver, 2026-10-16: a column in the plane of its face still
      // gives a valid cell as long as the prism keeps its volume): the volume is positive and the centre of the
      // cell lies on the inner side of each of its five faces -- OpenFOAM's face pyramids, the centre computed as
      // OpenFOAM does and a quad taken as the fan about its centre. The sub-tet tests used before rejected a
      // sheared prism whose base node lies beyond the extended plane of its tilted top (the ring around the
      // box-cube saddle of ConcaveConvexKnife: closed cells of positive volume, 1 .. 4 of them).
      //
      double v_sum = s*(tetVolume(a, b, c, A) + tetVolume(b, c, A, B) + tetVolume(c, A, B, C));
      double fp = (v_sum > 0) ? wedgeFacePyramidMin(a, b, c, A, B, C) : -1.0;
      fp_min = std::min(fp_min, fp);
      bool inverted = (fp <= 1e-6);
      double area_b = n_b.abs(), area_t = n_t.abs();
      if (wall.tree.do_intersect(Triangle(Point(A[0], A[1], A[2]), Point(B[0], B[1], B[2]), Point(C[0], C[1], C[2])))) {
        tri_cause[t] |= TopInWall;
        ++n_topwall;
      }
      if (inverted) {
        tri_cause[t] |= Inverted;
        ++n_inverted;
      } else {
        double ratio = area_t/std::max(area_b, 1e-300);
        if (ratio > m_Params.maxAreaRatio || ratio < 1.0/m_Params.maxAreaRatio) {
          tri_cause[t] |= AreaRatio;
          ++n_area;
        }
        if (n_b*n_t < cos_angle*area_b*area_t) {
          tri_cause[t] |= Angle;
          ++n_angle;
        }
        //
        // Thin: the smallest height of a top vertex above the plane of the base against the longest base edge. A
        // sliver passes the face pyramids (positive volume, closed) and the area ratio, and its face angle can be
        // small too when all three columns lie almost in the base plane. Every prism touching a knife edge of
        // ConcaveConvexKnife is one (Oliver 2026-10-16, review mesh on the S1 surface: 371 of the 418 prisms on the
        // fins which touch the edge are below 0.05, 0.02 .. 0.05, none of the 1859 others): the edge column lies
        // within a degree of both faces of a fin 0.001 .. 0.0015 thick.
        //
        if (area_b > 1e-300) {
          vec3_t nb_unit = (s/area_b)*n_b;
          double h_min = std::min((A - a)*nb_unit, std::min((B - b)*nb_unit, (C - c)*nb_unit));
          double e_max = std::max((b - a).abs(), std::max((c - b).abs(), (a - c).abs()));
          double ratio = (e_max > 1e-300) ? h_min/e_max : 1;
          thin_min = std::min(thin_min, ratio);
          if (ratio < m_Params.minHeightRatio) {
            tri_cause[t] |= Thin;
            ++n_thin;
          }
        }
        //
        // Shape of the top triangle: its smallest angle. The wall's triangles come from the surface mesher with
        // angles of 24 degrees and more (ConcaveConvexKnife S1); the top is what the columns make of them, and a
        // top of 1.4 degrees on a base of 51.8 (Oliver 2026-10-16, the pipe foot of the review mesh) is the
        // layer's doing. Below topMinAngle the prism is reported and, with the shape trigger, its neighbourhood
        // is smoothed -- the local smoothing had no criterion which saw it (global smoothing: 1.4 -> 9.1 degrees).
        //
        {
          double a_min = 180;
          const vec3_t *T[3] = { &A, &B, &C };
          for (int i = 0; i < 3; ++i) {
            vec3_t u = *T[(i + 1) % 3] - *T[i], v = *T[(i + 2) % 3] - *T[i];
            if (u.abs() > 1e-300 && v.abs() > 1e-300) a_min = std::min(a_min, rad2deg(GeometryTools::angle(u, v)));
          }
          top_angle_min = std::min(top_angle_min, a_min);
          if (a_min < m_Params.topMinAngle) {
            tri_cause[t] |= Shape;
            ++n_shape;
          }
        }
      }
    }
    //
    // The top must not cross itself: every edge of the top against the top's own triangles, those sharing a node
    // with the edge left out. A fold is invisible to the prism checks when the folded prisms are not inverted: on
    // the acute wedge of ConcaveConvex (2026-10-03, surface mesh of the batch chain) one edge of the top ran
    // through one triangle of the opposite sheet of the shell's ridge, and TetGen stopped with "a segment and a
    // subface intersect". The nodes of the three triangles are the failing region of the smoothing.
    //
    top_surface.points = top;
    top_surface.build();
    for (size_t e = 0; e < edges.size(); ++e) {
      int a = edges[e][0], b = edges[e][1];
      const vec3_t &A = top[a], &B = top[b];
      if ((B - A).abs() < 1e-12) continue;
      std::vector<TriangleTree::Primitive_id> hits;
      top_surface.tree.all_intersected_primitives(K::Segment_3(Point(A[0], A[1], A[2]), Point(B[0], B[1], B[2])), std::back_inserter(hits));
      for (size_t h = 0; h < hits.size(); ++h) {
        int t2 = int(hits[h] - top_surface.cgal.begin());
        const std::array<int,3> &tri = wall.tris[t2];
        if (tri[0] == a || tri[1] == a || tri[2] == a || tri[0] == b || tri[1] == b || tri[2] == b) continue;
        tri_cause[t2] |= TopCross;
        if (getenv("ENGRID_TOPCROSS_DEBUG")) {
          const vec3_t &P0 = top[tri[0]], &P1 = top[tri[1]], &P2 = top[tri[2]];
          vec3_t n = faceNormalVector(P0, P1, P2);
          double area = n.abs();
          double da = (A - P0)*n/std::max(area, 1e-300), db = (B - P0)*n/std::max(area, 1e-300);
          cout << "TOPCROSS edge " << a << "-" << b << " len " << (B - A).abs() << " tri " << t2 << " [" << tri[0] << "," << tri[1] << "," << tri[2] << "] area " << area
               << " dist of A,B to its plane " << da << "," << db << " A=" << A << " B=" << B << endl;
        }
        for (int k = 2; k < 4; ++k) {
          if (edges[e][k] >= 0) tri_cause[edges[e][k]] |= TopCross;
        }
        ++n_cross;
      }
    }
    out << label << ": " << n_wallhit << " columns through the wall, " << n_topwall << " top faces intersecting the wall, " << n_inverted
        << " inverted or twisted prisms (smallest face pyramid " << fp_min << " of the cell volume), " << n_cross << " edges of the top through its own faces (validity); "
        << n_area << " area ratios, " << n_angle << " face angles out of bounds, " << n_thin << " thin prisms (top closer to the base plane than " << m_Params.minHeightRatio
        << " of the longest base edge; thinnest " << thin_min << "), " << n_shape << " top triangles with an angle below " << m_Params.topMinAngle << " deg (smallest " << top_angle_min << ") (quality); " << timer.elapsed()/1000.0 << " s\n";
    return n_wallhit + n_topwall + n_inverted + n_cross;
  };
  {
    // Nodes with offsets below two voxels whose column or top face passes through the wall after the rays -- the
    // shell has no surface for them on their side of the wall (TP1078: the fin root strips 0.3 mm over the boat tail,
    // whose nearest shell points lie beyond either side of the fin) -- and their neighbourhood within 16 voxels along
    // the wall get pieces, and their rays are cast again onto them. A ray which merely missed the shell is no
    // trigger: in ConcaveConvex's wedge every such top goes to the one opening and the smoothing settles them
    // (clean after one pass); pieces there made the layer worse (face pyramid 0.074 -> 0.004).
    check("on the shell");
    std::vector<int> crossing;
    for (int i = 0; i < n_wall; ++i) {
      if (h[i] >= 2*shell_voxel) continue;
      bool through = (node_cause[i] & WallHit) != 0;
      for (size_t k = 0; k < n2t[i].size() && !through; ++k) through = (tri_cause[n2t[i][k]] & TopInWall) != 0;
      if (through) crossing.push_back(i);
    }
    if (!crossing.empty()) {
      // the neighbourhood of a set of nodes along the wall, within 16 voxels (the pieces' own reach)
      const double reach = 16*shell_voxel;
      auto neighbourhood = [&](const std::vector<int> &seeds) -> std::vector<char> {
        std::vector<char> marked(n_wall, 0);
        for (int seed : seeds) {
          if (marked[seed]) continue;
          std::vector<int> front(1, seed);
          marked[seed] = 1;
          while (!front.empty()) {
            std::vector<int> next;
            for (int i : front) {
              for (int j : n2n[i]) {
                if (marked[j] || (wall.points[j] - wall.points[seed]).abs() > reach) continue;
                marked[j] = 1;
                next.push_back(j);
              }
            }
            front.swap(next);
          }
        }
        return marked;
      };
      // Seeds: the crossing nodes and, once there is any crossing, every node whose ray missed the shell (met the
      // wall or nothing within the band). The crossings mark the fallbacks which went through a wall; the missed
      // rays elsewhere have fallbacks as wrong (TP1078: 922 crossing nodes, 8629 missed rays; pieces for the
      // crossings' reach alone, 25975 nodes, left 964 inverted prisms before the smoothing and 1 after it with 44
      // crossing edges, pieces for every missed ray, 35570 nodes, 58 and 2 with 17, those at the wing tips' knife
      // corners). Without a crossing a missed ray is no trigger: in ConcaveConvex's wedge the fallbacks all go to
      // its one opening and the smoothing settles them. The pieces cover the seeds' reach, among the nodes with
      // offsets below two voxels.
      std::vector<int> seeds = crossing;
      long n_missed = 0;
      for (int i = 0; i < n_wall; ++i) {
        if (ray_result[i] != 0 && h[i] < 2*shell_voxel && !((node_cause[i] & WallHit) != 0)) {
          seeds.push_back(i);
          ++n_missed;
        }
      }
      std::vector<char> marked = neighbourhood(seeds);
      std::vector<int> fine;
      for (int i = 0; i < n_wall; ++i) {
        if (marked[i] && h[i] < 2*shell_voxel) fine.push_back(i);
      }
      out << "shell pieces for " << crossing.size() << " nodes with offsets below two voxels (" << 2*shell_voxel
          << ") whose column or top face passes through the wall and " << n_missed << " missed rays, with "
          << fine.size() << " nodes within " << reach << " of those\n";
      cout << "shell pieces for " << crossing.size() << " nodes with offsets below two voxels (" << 2*shell_voxel
           << ") whose column or top face passes through the wall and " << n_missed << " missed rays, with "
           << fine.size() << " nodes within " << reach << " of those" << endl;
      build_pieces(fine);
      long n2_nohit = 0, n2_wallhit = 0, n2_beyond = 0, n2_cast = 0;
      for (int i : fine) {
        if (piece_of[i] < 0) continue;
        ray_result[i] = cast(i);
        top[i] = constrain_point(i, top[i]);
        ++n2_cast;
        if (ray_result[i] == 3) ++n2_wallhit;
        if (ray_result[i] == 2) ++n2_nohit;
        if (ray_result[i] == 1) ++n2_beyond;
      }
      out << "rays onto the pieces: " << n2_cast << " cast again, " << n2_nohit << " without a hit, " << n2_wallhit << " into the wall, "
          << n2_beyond << " beyond " << band_hi << " x the offset\n";
      cout << "rays onto the pieces: " << n2_cast << " cast again, " << n2_nohit << " without a hit, " << n2_wallhit << " into the wall, "
           << n2_beyond << " beyond " << band_hi << " x the offset" << endl;
    }
  }

  long n_invalid = check("before the smoothing");

  //
  // Laplacian smoothing of the outer surface on the shell, with the stencil of the wall: a node on a feature edge
  // is averaged with its neighbours along the edge only (it stays in the crease or on the ridge of the shell), a
  // corner stays where it is, every other node is averaged with all its neighbours. Gauss-Seidel; after every move
  // the node is put back onto the shell (nearest point).
  //
  std::vector<int> top_optimised(n_wall, 0), top_released(n_wall, 0);   // per wall node: the sweeps in which the search placed it / moved it along its feature edges
  const std::vector<vec3_t> top0 = top;                                  // the tops the rays gave, the tether of a released corner
  if (m_Params.topSmooth > 0) {
    //
    // The stencil of a node on a feature edge is its two neighbours ACROSS FEATURE EDGES, whatever their type.
    // The snap points of BoundaryLayerOperation leave out a neighbour which is typed normal, and the last node
    // of a feature line which fades inside a patch is typed normal (it has one feature edge): its neighbour on
    // the line was left with a single node in its stencil, moved onto it, and sweep by sweep the tops of the
    // whole line gathered at the fixed corner (ConcaveConvex, 2026-09-29: wall nodes 0.01 .. 0.027 apart along
    // the sharp edges below the lid corners, their tops 0.007 .. 0.0000 apart, columns 0.007 .. 0.18 long). A
    // node on a feature edge which does not have two such neighbours stays where it is.
    //
    std::vector<std::vector<int> > stencil(n_wall);
    std::vector<std::vector<int> > line_nb(n_wall);   // the neighbours along the feature line(s) a node may move along: a line node's two, a pinned corner's (released by the optimiser only when its own prisms fail); empty for a free node and a knife node
    int n_edge = 0, n_corner = 0, n_edge_fixed = 0, n_knife_line = 0;
    //
    // The shadow of a knife-root corner. Where a knife edge ends on a wall whose layer is thicker than the knife's
    // (TP1078: the trailing edges of the wings, 0.5 mm, on the fuselage, 0.74 mm at the corner after the band), the
    // corner's top is the junction of the knife's ridge with the wall's offset surface, displaced along the knife
    // line by that offset: D = 0.74 mm outboard, with the knife nodes 0.33 .. 0.39 mm apart. The ray tops of the
    // knife nodes within D of the corner lie inboard of the corner's top (y− wing: 0.58 against 0.75; z− wing: 0.58
    // and 0.68 against 0.73), the ridge of the top runs backwards there and the prisms of the face triangles at the
    // corner twist -- 35 fatal nodes at the four corners, 2026-10-25. Averaging the one node whose ray missed along
    // its line put its top between the corner's and the next node's (0.70 between 0.75 and 0.80: still crowded
    // twenty-fold against the base spacing, the face pyramids below the cap) and left the z− corner with two
    // inverted prisms. The displacement is spread along the line instead: the knife nodes within three times D of
    // such a corner are line nodes, and the line Laplacian between the pinned corner top and the first pinned node
    // beyond lays the shift out linearly (five nodes on the y− wing: shears 52 .. 15 degrees, spacing two thirds of
    // the base's). D is the component of the corner's column along the line into the line; an apex of two knife
    // edges or a fin tip has its column pointing away from both lines (D < 0) and is left alone.
    //
    std::vector<char> knife_release(n_wall, 0);
    int n_shadow_corners = 0;
    double D_max = 0;
    for (int i = 0; i < n_wall; ++i) {
      if (split_mark[i] == 0 || m_NodeTypes[new2old[i]] != CornerNode || feature_nb[i].size() < 2) continue;
      const vec3_t col = top[i] - wall.points[i];
      bool shadow = false;
      foreach (int nb0, feature_nb[i]) {
        vec3_t t = wall.points[nb0] - wall.points[i];
        const double l0 = t.abs();
        if (l0 < 1e-300) continue;
        t *= 1.0/l0;
        const double D = col*t;
        if (D <= 0.5*l0) continue;   // the corner's top is not displaced into this line by more than half its first edge
        const double L_s = 3*D;
        shadow = true;
        D_max = std::max(D_max, D);
        int prev = i, cur = nb0;
        double s = 0;
        while (split_mark[cur] > 0 && m_NodeTypes[new2old[cur]] == EdgeNode && feature_nb[cur].size() == 2) {
          s += (wall.points[cur] - wall.points[prev]).abs();
          if (s >= L_s) break;
          knife_release[cur] = 1;
          int next = (feature_nb[cur][0] == prev) ? feature_nb[cur][1] : feature_nb[cur][0];
          prev = cur;
          cur = next;
        }
      }
      if (shadow) ++n_shadow_corners;
    }
    for (int i = 0; i < n_wall; ++i) {
      vtkIdType id_node = new2old[i];
      //
      // A node marked for splitting (no single column keeps the split margin to all its faces: a knife edge, an
      // apex, a fin root) keeps the top its ray gave it. Its column has the best margin the geometry allows (the
      // fin tip of ConcaveConvexKnife: 0.2 .. 1 degree, the fin opening 1.6 degrees), and a sweep along the edge
      // followed by the nearest point of the shell's ridge turns the column by 35 .. 60 degrees in the plane of the
      // fin and lands it on the far side of a face by 0.19 degrees (2026-10-15: the inverted prism at the apex).
      //
      // ... unless its ray missed the shell: then there is no ray top to keep. The bisector of a knife edge which
      // ends on another wall runs inside that wall's offset band (TP1078: the trailing edges of the wings within
      // the fuselage's 0.74 mm offset), the fallback takes the shell point nearest to the ray's end, and that lay
      // inboard of the root corner's top for the first knife node of the line (0.39 mm from the corner: top at
      // y -15.61 mm against the corner's -15.76), so the ridge of the top ran backwards between them and the
      // prisms of the face triangles at the corner twisted -- 35 fatal nodes at the four wing-root corners,
      // 2026-10-25. Such a node is a line node here: averaged along its line (its two line neighbours' tops
      // average to the crest beyond the corner's top) and put back onto the shell.
      //
      if (split_mark[i] > 0) {
        if ((knife_release[i] || ray_result[i] == 2) && m_NodeTypes[id_node] == EdgeNode && feature_nb[i].size() == 2) {
          ++n_knife_line;
        } else {
          ++n_corner;
          continue;
        }
      }
      //
      // The stencil follows the feature structure the MESH resolves: the feature edges are the mesh edges along
      // the lines of the tree, and a corner or a line node with fewer than two of them has no line in the mesh
      // to move along -- it is averaged with all its neighbours like a normal node. Pinned or held to a single
      // neighbour, such a node shears against the averaged columns around it (ConcaveConvex and the knife,
      // 2026-10-16, the junction where the pipe pierces the lid's side: a vertex of the tree with one or no
      // resolved feature edge and a line node with one; pinned: 2 inverted prisms beside each of them, averaged
      // with all neighbours: none). A corner with two or more stays put.
      //
      if (m_NodeTypes[id_node] == CornerNode && feature_nb[i].size() >= 2) {
        ++n_corner;
        line_nb[i] = feature_nb[i];
        continue;
      }
      if (m_NodeTypes[id_node] == EdgeNode && feature_nb[i].size() == 2) {
        //
        // A node where the feature line turns by more than the feature angle is a corner of that line, whatever
        // the node types say, and stays put: averaged with its two neighbours it would move onto the chord
        // between them. At the apex of a delta fin (ConcaveConvexKnife, 2026-10-09: the two knife edges meet at
        // 82 degrees) the chord lies over the fin, the nearest point of the shell is then above the fin, and
        // the sweeps dragged the apex top and the edge tops next to it over the fin: the apex column pointed
        // 152 degrees away from its vector, the next six edge columns 123 .. 100 degrees, while the vectors
        // themselves were right at every stage.
        //
        vec3_t u1 = wall.points[i] - wall.points[feature_nb[i][0]];
        vec3_t u2 = wall.points[feature_nb[i][1]] - wall.points[i];
        double l1 = u1.abs(), l2 = u2.abs();
        if (l1 > 1e-300 && l2 > 1e-300 && u1*u2 < cos_feature*l1*l2) {
          ++n_corner;
          line_nb[i] = feature_nb[i];
          continue;
        }
        ++n_edge;
        stencil[i] = feature_nb[i];
        std::sort(stencil[i].begin(), stencil[i].end());
        line_nb[i] = feature_nb[i];
      } else {
        if (m_NodeTypes[id_node] != NormalNode) ++n_edge_fixed;   // counted: a feature node whose line the mesh does not resolve
        stencil[i] = n2n[i];
      }
    }
    double moved_max = 0;
    auto put_on_shell = [&](int i, const vec3_t &x) -> vec3_t {
      vec3_t y = shellOf(i).closest(x);   // the nearest point of the shell (along the column it drifted toward the lower side of a varying shell, 2026-09-29)
      if (constrained[i]) {
        // held in the plane of a patch without a layer: the nearest point leaves the plane by a few percent of the
        // height where the wall meets the plane off the right angle; one more round lands within a fraction of that
        y = constrain_point(i, shellOf(i).closest(constrain_point(i, y)));
      }
      return y;
    };
    //
    // Every move is judged by the cells it makes (Oliver 2026-10-19, after the folded prism at the pipe foot of
    // the S1 review mesh). A Laplacian has no notion of a cell: it moves a top to the mean of its neighbours'
    // columns, and the two lid nodes beside the pinned crevice vertex sat at that mean -- own column against the
    // mean of six within 0.5 percent -- with the prism between them and the vertex folded over (face pyramid
    // -0.014 of the volume, top triangle 6.2 / 167.1 degrees on a base of 64 / 65 / 51). Six passes of fifty
    // sweeps left it: the fold is the converged state. So the Laplacian step is the proposal, and a node whose
    // proposed position leaves a prism which is not clearly sound is placed instead by a search on the shell
    // which maximises the worst prism at the node (Freitag's combined Laplacian / optimisation smoothing).
    // The quality is lexicographic, three terms: first the smallest face-pyramid fraction of the prisms at the
    // node -- checkMesh's own measure, 1/6 for a right prism and for every sheared, thin or stretched translate of
    // it, negative for a fold -- capped at topPyramidMin; then the smallest angle of their top triangles, capped
    // at topMinAngle; then the distance from the Laplacian position, negated. So the search moves a node away
    // from where the Laplacian puts it only as far as validity and an acceptable top triangle require, and no
    // farther: the two caps are constraints in order of priority, the Laplacian position is the objective. What
    // calls the search is validity alone: a node whose Laplacian position leaves a prism below the face-pyramid
    // cap. The top angle is not a trigger. Where it cannot reach the cap -- the line nodes of the lid edge of
    // ConcaveConvex and the knife case, whose top triangles are stretched by the rounded shell of the convex
    // edge -- a search called by the angle improves it a little every sweep, up to the boundary of its region,
    // the Laplacian follows along the line, and the node slides: 0.11 along the edge with the uncapped angle,
    // 0.087 with the cap and the region (local height 0.04, 2026-10-19); the prisms leaned over and the
    // division's step pyramids there came out concave. A corner-Jacobian term in place of the angle (sine of
    // the angle times the cosine of the lean) stopped the slide but traded top angles for lean (47 instead of
    // 32 tops below 20 degrees on ConcaveConvex) and left the pipe-foot vertex of the knife case folded. The
    // search is confined to one mean top edge around its reference (the Laplacian position; the ray top for a
    // released corner), and it starts from the better of the old and the proposed position, so a node the
    // search has placed stays while its neighbours adapt to it. A column through the wall is out of the
    // question; a top face through the wall is left to the check and the restore of the best state. A corner
    // is pinned as before; it is released along its feature edges when one of its own prisms is invalid (the
    // crevice vertex: the shell's corner line is the only place it keeps the corner).
    //
    const double fp_cap   = m_Params.topPyramidMin;
    const bool   optimise = fp_cap > 0;
    struct quality_t { double validity, angle, dist; };   // the worst prism at the node: face pyramid (capped), smallest top angle (capped); minus the distance from the reference position
    auto better = [](const quality_t &q1, const quality_t &q2) -> bool {
      if (q1.validity > q2.validity + 1e-9) return true;
      if (q1.validity < q2.validity - 1e-9) return false;
      if (q1.angle > q2.angle + 1e-6) return true;
      if (q1.angle < q2.angle - 1e-6) return false;
      return q1.dist > q2.dist + 1e-15;
    };
    auto node_quality = [&](int i) -> quality_t {
      // the prisms at wall node i with the tops as they are: the smallest face pyramid (capped) and top angle
      quality_t q = { fp_cap, m_Params.topMinAngle, 0.0 };
      vec3_t col = top[i] - wall.points[i];
      double l = col.abs();
      if (l < 1e-300) { q.validity = -3; return q; }
      col *= 1.0/l;
      double t_wall;
      if (wall.firstHit(wall.points[i], col, l, t_wall, &n2t[i])) { q.validity = -3; return q; }
      {
        // The floor of the relaxation holds in the search as well: a column laid into one of the node's faces is
        // not a valid position, however sound its prisms' face pyramids (a sheared prism has the pyramids of a
        // right one). FinTest 2026-11-03: the search turned the face nodes at the knife apex to 7 .. 18 degrees
        // from their own face, parallel to the apex column 0.0001 .. 0.0009 away; the apex column's dual cells
        // came out 4e-5 thick for a layer step of 0.002 and DrNUM died there in 400 iterations.
        // Only with a floor asked for: at the default 0 the search keeps its old freedom (ConcaveConvex, 2026-11-03: the
        // test at 0 cost the search the positions it needs at the concave features -- 237 twisted prisms, 1210 top edges).
        const vtkIdType id_node = new2old[i];
        if (m_Params.vectorFloor > 0 && id_node < vtkIdType(m_MarginFloor.size()) && m_MarginFloor[id_node] < 1.5) {
          const double m = marginOf(col, m_FaceNormals[id_node]);
          if (m < m_MarginFloor[id_node] - 1e-12) { q.validity = -2.0 + std::max(-1.0, m); return q; }
        }
      }
      for (int t : n2t[i]) {
        const std::array<int,3> &tri = wall.tris[t];
        const vec3_t &a = wall.points[tri[0]], &b = wall.points[tri[1]], &c = wall.points[tri[2]];
        const vec3_t &A = top[tri[0]], &B = top[tri[1]], &C = top[tri[2]];
        vec3_t n_b = faceNormalVector(a, b, c);
        vec3_t d_sum = d[tri[0]] + d[tri[1]] + d[tri[2]];
        double s = (n_b*d_sum >= 0) ? 1.0 : -1.0;
        double v_sum = s*(tetVolume(a, b, c, A) + tetVolume(b, c, A, B) + tetVolume(c, A, B, C));
        double fp;
        if (v_sum > 0) {
          fp = std::min(wedgeFacePyramidMin(a, b, c, A, B, C), fp_cap);
        } else {
          // no volume or turned over: below every fold, the more so the more volume it lacks
          fp = -1.0 + v_sum/std::max(n_b.abs()*h[i], 1e-300);
        }
        q.validity = std::min(q.validity, fp);
        double a_min = 180;
        const vec3_t *T[3] = { &A, &B, &C };
        for (int k = 0; k < 3; ++k) {
          vec3_t u = *T[(k + 1) % 3] - *T[k], v = *T[(k + 2) % 3] - *T[k];
          if (u.abs() > 1e-300 && v.abs() > 1e-300) a_min = std::min(a_min, rad2deg(GeometryTools::angle(u, v)));
          else a_min = 0;
        }
        q.angle = std::min(q.angle, a_min);
      }
      return q;
    };
    auto acceptable = [&](const quality_t &q) -> bool { return q.validity >= fp_cap - 1e-9; };
    // the directions of the search: a node on a feature line (or a released corner) along the line, toward and
    // away from each neighbour on it; a free node eight directions in the plane of its top
    auto search_directions = [&](int i, std::vector<vec3_t> &dirs) {
      dirs.clear();
      if (!line_nb[i].empty()) {
        for (int k : line_nb[i]) {
          vec3_t u = top[k] - top[i];
          if (u.abs() > 1e-300) {
            u.normalise();
            vec3_t u_back = -1.0*u;
            dirs.push_back(u);
            dirs.push_back(u_back);
          }
        }
        return;
      }
      vec3_t n(0, 0, 0);
      for (int t : n2t[i]) {
        const std::array<int,3> &tri = wall.tris[t];
        n += faceNormalVector(top[tri[0]], top[tri[1]], top[tri[2]]);
      }
      if (n.abs() < 1e-300) n = d[i];
      n.normalise();
      vec3_t u = GeometryTools::orthogonalVector(n);
      u.normalise();
      vec3_t v = n.cross(u);
      for (int k = 0; k < 8; ++k) {
        double phi = k*M_PI/4;
        vec3_t dir = cos(phi)*u + sin(phi)*v;
        dirs.push_back(dir);
      }
    };
    // the search itself: a pattern search on the shell from x0 (quality q0) within one mean top edge of the
    // reference x_ref; the step starts at half that edge and is halved three times; at every step size the node
    // moves to the best of the directions as long as one of them gains. The top of node i is left at the result.
    auto search = [&](int i, vec3_t x0, quality_t q0, vec3_t x_ref) -> vec3_t {
      std::vector<vec3_t> dirs;
      double e_mean = 0;
      for (int k : n2n[i]) e_mean += (top[k] - x_ref).abs();
      e_mean /= std::max<size_t>(size_t(1), n2n[i].size());
      const double r_trust = e_mean;
      double step = 0.5*e_mean;
      vec3_t x_best = x0;
      quality_t q_best = q0;
      q_best.dist = -(x0 - x_ref).abs();
      for (int level = 0; level < 4 && step > 1e-12; ++level, step *= 0.5) {
        for (int round = 0; round < 3; ++round) {
          vec3_t x_c = x_best;
          top[i] = x_c;
          search_directions(i, dirs);
          for (size_t k = 0; k < dirs.size(); ++k) {
            vec3_t x_try = x_c + step*dirs[k];
            vec3_t x = put_on_shell(i, x_try);
            if ((x - x_ref).abs() > r_trust) continue;
            top[i] = x;
            quality_t q = node_quality(i);
            q.dist = -(x - x_ref).abs();
            if (better(q, q_best)) {
              q_best = q;
              x_best = x;
            }
          }
          if ((x_best - x_c).abs() < 1e-15) break;
        }
      }
      top[i] = x_best;
      return x_best;
    };
    long n_opt_tries = 0, n_opt_moves = 0, n_released = 0;
    auto sweeps = [&](const std::vector<char> &active) {
      for (int sweep = 0; sweep < m_Params.topSmooth; ++sweep) {
        moved_max = 0;
        for (int i = 0; i < n_wall; ++i) {
          if (!active[i]) continue;
          vec3_t x_old = top[i];
          if (stencil[i].empty()) {
            // a pinned node: a corner with feature edges is released along them when one of its prisms is invalid
            if (!optimise || line_nb[i].empty()) continue;
            quality_t q_old = node_quality(i);
            if (q_old.validity > 1e-6) continue;
            ++n_released;
            ++top_released[i];
            vec3_t x_new = search(i, x_old, q_old, top0[i]);
            moved_max = std::max(moved_max, (x_new - x_old).abs());
            continue;
          }
          // The columns are averaged with the knife weight of the relaxation (knifeWeight): a knife column lies in
          // the plane of the faces beside it and must not pull the first ring down. The plateau here is topKnifeAngle,
          // 5 degrees (the relaxation's, vectorKnifeAngle, is 15): the fin's knife columns keep 0.6 .. 0.7 degrees to the plate and count for
          // 0.13, the 22 degree bisectors at the lip of ConcaveConvex count in full. Measured on the S1 review
          // mesh of ConcaveConvexKnife (2026-10-19): the fin prisms with one / two knife nodes from 0.76 / 0.70 to
          // 0.88 / 0.79 of base area times column (median); ConcaveConvex and the knife batch case unchanged to
          // the last search move. With the plateau at 15 degrees the lip's step pyramids flipped (3 face tets,
          // 1 concave cell at (-0.29, -0.18, 0.54)): the weight must not reach the lip.
          vec3_t mean(0, 0, 0);
          double sum_w = 0;
          for (int k : stencil[i]) {
            double wk = knifeWeight(new2old[i], new2old[k], m_Params.topKnifeAngle);
            if (wk <= 0) continue;
            sum_w += wk;
            // the columns (top - wall) are averaged, not the positions: equal columns leave the top a copy of the wall
            // (a sheared prism keeps its top parallel to its base; the positions inverted 3 prisms at the pipe foot, 2026-10-15)
            mean += wk*(top[k] - wall.points[k]);
          }
          if (sum_w > 0) {
            mean *= 1.0/sum_w;
            mean += wall.points[i];
          } else {
            mean = x_old;   // no template among the neighbours (knife columns in the faces): the top stays, the check below still applies
          }
          vec3_t x_new = put_on_shell(i, mean);
          if (optimise) {
            top[i] = x_new;
            quality_t q_new = node_quality(i);
            if (!acceptable(q_new)) {
              ++n_opt_tries;
              top[i] = x_old;
              quality_t q_old = node_quality(i);
              q_old.dist = -(x_old - x_new).abs();
              vec3_t    x0 = x_new;
              quality_t q0 = q_new;
              if (better(q_old, q_new)) {
                x0 = x_old;
                q0 = q_old;
              }
              vec3_t x_opt = search(i, x0, q0, x_new);
              if ((x_opt - x_new).abs() > 1e-15) {
                ++n_opt_moves;
                ++top_optimised[i];
              }
              x_new = x_opt;
            }
          }
          moved_max = std::max(moved_max, (x_new - x_old).abs());
          top[i] = x_new;
        }
      }
    };
    auto optimiser_report = [&]() -> QString {
      if (!optimise) return QString("; the plain Laplacian (no face-pyramid cap)");
      long n_opt_nodes = 0, n_rel_nodes = 0;
      for (int i = 0; i < n_wall; ++i) { n_opt_nodes += (top_optimised[i] > 0); n_rel_nodes += (top_released[i] > 0); }
      return QString("; the search placed %1 of %2 node moves whose Laplacian position left a face pyramid below %3 of the volume (%4 nodes), and moved %5 pinned corners along their feature edges (%6 corner moves)")
          .arg(n_opt_moves).arg(n_opt_tries).arg(fp_cap).arg(n_opt_nodes).arg(n_rel_nodes).arg(n_released);
    };
    //
    // Where. A sweep over the whole outer surface leans every column a little more, and goes on doing so: on the
    // flank of the pipe next to the obtuse corner of ConcaveConvex the mean lean is 10 degrees without smoothing,
    // 25 after 10 sweeps and 49 after 50 (2026-09-29). So the sweeps are confined to where they are needed: the
    // nodes of the columns and prisms which fail the check, and a few rings around them. Everything else keeps the
    // top its ray gave it. The check is repeated after every pass; a failure which stays widens its region.
    //
    {
      //
      // What fails: invalid columns and prisms, an area ratio out of bounds (the tops of an acute concave region are
      // crowded: 343 prisms with an area ratio below 0.5 in the wedge of ConcaveConvex with validity alone, 50 with
      // the area ratio as trigger at 2.5) and a top triangle below topMinAngle. Not a face angle out of bounds: it is
      // out of bounds along every convex edge and spreads the smoothing over most of the wall, and a trigger a node
      // cannot satisfy slides it along its line (2026-10-19).
      // The progress is not monotonic (failing nodes per pass with the area ratio at 2.5: 533, 159, 167, 107, 90 ..),
      // so the best state is remembered -- fewest invalid prisms first, then fewest failing nodes -- and restored
      // at the end; three passes in a row without a new best end the loop. The region of a failure which stays is
      // widened by one ring per pass, up to twice the number of rings: without that limit twenty passes reached
      // the whole wall and left 247 invalid prisms.
      //
      const int trigger_bits = Inverted | TopInWall | TopCross | AreaRatio | Shape;
      auto failing = [&](std::vector<char> &region) -> long {
        std::fill(region.begin(), region.end(), 0);
        long n_flag = 0;
        for (int i = 0; i < n_wall; ++i) {
          if (node_cause[i] != Fine) { region[i] = 1; ++n_flag; }
        }
        for (size_t t = 0; t < wall.tris.size(); ++t) {
          if ((tri_cause[t] & trigger_bits) != Fine) {
            for (int k = 0; k < 3; ++k) {
              if (!region[wall.tris[t][k]]) { region[wall.tris[t][k]] = 1; ++n_flag; }
            }
          }
        }
        return n_flag;
      };
      std::vector<char> region(n_wall, 0);
      std::vector<vec3_t> best_top = top;
      long best_invalid = n_invalid, best_failing = failing(region);
      int pass = 0, stalled = 0, n_passes = 0, best_pass = 0;
      long n_active_max = 0;
      QString ended = "no failing node left";
      for (pass = 0; pass < m_Params.topPasses; ++pass) {
        long n_flag = failing(region);
        if (n_flag == 0) break;
        int rings = std::min(m_Params.topRings + pass, 2*m_Params.topRings);
        for (int ring = 0; ring < rings; ++ring) {
          std::vector<char> wider = region;
          for (int i = 0; i < n_wall; ++i) if (region[i]) for (int k : n2n[i]) wider[k] = 1;
          region = wider;
        }
        long n_active = 0;
        for (int i = 0; i < n_wall; ++i) n_active += region[i];
        sweeps(region);
        n_invalid = check(QString("pass %1 (%2 nodes failing, %3 smoothed)").arg(pass + 1).arg(n_flag).arg(n_active));
        ++n_passes;
        long n_now = failing(region);
        n_active_max = std::max(n_active_max, n_active);
        bool better = (n_invalid < best_invalid) || (n_invalid == best_invalid && n_now < best_failing);
        if (better) {
          best_top = top;
          best_invalid = n_invalid;
          best_failing = n_now;
          best_pass = pass + 1;
          stalled = 0;
        } else {
          ++stalled;
        }
        if (n_invalid == 0 && n_now == 0) break;
        if (stalled >= 3) { ended = "three passes in a row brought no gain"; break; }
        if (pass + 1 == m_Params.topPasses) ended = "the number of passes is used up";
      }
      if (best_pass < n_passes) {
        // the progress is not monotonic; the best state is what stays
        top = best_top;
        n_invalid = check(QString("state after pass %1 restored").arg(best_pass));
      }
      out << "smoothing around failing prisms: " << n_passes << " pass(es) of " << m_Params.topSmooth << " sweeps on the columns ("
          << m_Params.topRings << " rings; failing: invalid, area ratio, top triangle angle), at most " << n_active_max << " of " << n_wall
          << " nodes smoothed; best state after pass " << best_pass << " with " << best_failing << " failing nodes; ended because " << ended << optimiser_report();
      if (n_knife_line > 0) {
        out << "; " << n_knife_line << " knife node(s) averaged along their line (" << n_shadow_corners << " knife-root corner(s) with the top displaced along the line by up to "
            << D_max << ", the knife nodes within three times that, and the nodes whose ray missed the shell)";
      }
      out << "\n";
    }
  }
  m_NumFailedColumns = int(n_wallhit);
  m_NumFailedPrisms  = int(n_inverted + n_topwall);
  m_NumTopCrossings  = int(n_cross);

  //
  // every wall node with its final column and what the smoothing did to it (the diagnostic companion of the failed
  // file; the arrays optimised / released count the sweeps in which the search placed the node)
  //
  if (m_Params.topSmooth > 0) {
    vtkSmartPointer<vtkPolyData> tops = vtkSmartPointer<vtkPolyData>::New();
    vtkSmartPointer<vtkPoints> points = vtkSmartPointer<vtkPoints>::New();
    vtkSmartPointer<vtkCellArray> verts = vtkSmartPointer<vtkCellArray>::New();
    vtkSmartPointer<vtkDoubleArray> col = vtkSmartPointer<vtkDoubleArray>::New();
    vtkSmartPointer<vtkDoubleArray> ray = vtkSmartPointer<vtkDoubleArray>::New();
    vtkSmartPointer<vtkIntArray> opt = vtkSmartPointer<vtkIntArray>::New();
    vtkSmartPointer<vtkIntArray> rel = vtkSmartPointer<vtkIntArray>::New();
    vtkSmartPointer<vtkIntArray> typ = vtkSmartPointer<vtkIntArray>::New();
    vtkSmartPointer<vtkIntArray> cse = vtkSmartPointer<vtkIntArray>::New();
    vtkSmartPointer<vtkIntArray> nid = vtkSmartPointer<vtkIntArray>::New();
    col->SetName("column");
    col->SetNumberOfComponents(3);
    ray->SetName("ray_column");
    ray->SetNumberOfComponents(3);
    opt->SetName("optimised");
    rel->SetName("released");
    typ->SetName("layer_node_type");
    cse->SetName("cause");
    nid->SetName("node_id");
    std::vector<int> cause(n_wall, Fine);
    for (int i = 0; i < n_wall; ++i) cause[i] = node_cause[i];
    for (size_t t = 0; t < wall.tris.size(); ++t) {
      for (int k = 0; k < 3; ++k) cause[wall.tris[t][k]] |= tri_cause[t];
    }
    for (int i = 0; i < n_wall; ++i) {
      vtkIdType id = points->InsertNextPoint(wall.points[i].data());
      verts->InsertNextCell(1, &id);
      vec3_t c = top[i] - wall.points[i];
      col->InsertNextTuple3(c[0], c[1], c[2]);
      vec3_t c0 = top0[i] - wall.points[i];
      ray->InsertNextTuple3(c0[0], c0[1], c0[2]);
      opt->InsertNextValue(top_optimised[i]);
      rel->InsertNextValue(top_released[i]);
      typ->InsertNextValue(m_NodeTypes[new2old[i]] == CornerNode ? 3 : (m_NodeTypes[new2old[i]] == EdgeNode ? 2 : 1));
      cse->InsertNextValue(cause[i]);
      nid->InsertNextValue(int(new2old[i]));
    }
    tops->SetPoints(points);
    tops->SetVerts(verts);
    tops->GetPointData()->AddArray(col);
    tops->GetPointData()->AddArray(ray);
    tops->GetPointData()->AddArray(opt);
    tops->GetPointData()->AddArray(rel);
    tops->GetPointData()->AddArray(typ);
    tops->GetPointData()->AddArray(cse);
    tops->GetPointData()->AddArray(nid);
    QString file_name = caseRelativePath(QFileInfo(m_Params.failedFile).path() + "/shell_layer_tops.vtp");
    vtkSmartPointer<vtkXMLPolyDataWriter> writer = vtkSmartPointer<vtkXMLPolyDataWriter>::New();
    writer->SetFileName(qPrintable(file_name));
    writer->SetInputData(tops);
    writer->Write();
    out << "every wall node with its column, the column its ray gave (ray_column), the sweeps in which the search placed it (optimised) or moved it along its feature edges (released), its type and cause written to " << file_name << "\n";
  }

  //
  // the nodes of everything out of bounds, with their columns and causes; invalid prisms or columns stop the
  // operation unless the layer is to be kept for inspection
  //
  {
    std::vector<int> cause(n_wall, Fine);
    for (int i = 0; i < n_wall; ++i) cause[i] = node_cause[i];
    for (size_t t = 0; t < wall.tris.size(); ++t) {
      for (int k = 0; k < 3; ++k) cause[wall.tris[t][k]] |= tri_cause[t];
    }
    vtkSmartPointer<vtkPolyData> failed = vtkSmartPointer<vtkPolyData>::New();
    vtkSmartPointer<vtkPoints> points = vtkSmartPointer<vtkPoints>::New();
    vtkSmartPointer<vtkCellArray> verts = vtkSmartPointer<vtkCellArray>::New();
    vtkSmartPointer<vtkDoubleArray> col = vtkSmartPointer<vtkDoubleArray>::New();
    vtkSmartPointer<vtkIntArray> cse = vtkSmartPointer<vtkIntArray>::New();
    col->SetName("column");
    col->SetNumberOfComponents(3);
    cse->SetName("cause");
    for (int i = 0; i < n_wall; ++i) {
      if (cause[i] == Fine) continue;
      vtkIdType id = points->InsertNextPoint(wall.points[i].data());
      verts->InsertNextCell(1, &id);
      vec3_t c = top[i] - wall.points[i];
      col->InsertNextTuple3(c[0], c[1], c[2]);
      cse->InsertNextValue(cause[i]);
    }
    if (points->GetNumberOfPoints() > 0) {
      failed->SetPoints(points);
      failed->SetVerts(verts);
      failed->GetPointData()->AddArray(col);
      failed->GetPointData()->AddArray(cse);
      QString file_name = caseRelativePath(m_Params.failedFile);
      vtkSmartPointer<vtkXMLPolyDataWriter> writer = vtkSmartPointer<vtkXMLPolyDataWriter>::New();
      writer->SetFileName(qPrintable(file_name));
      writer->SetInputData(failed);
      writer->Write();
      out << points->GetNumberOfPoints() << " nodes of columns and prisms out of bounds written to " << file_name
          << " (cause: 2 column through the wall, 4 inverted or twisted, 8 area ratio, 16 face angle, 32 top face in the wall, 64 top crossing itself, 128 thin, 256 top triangle angle; summed)\n";
      if (n_invalid > 0 && !m_Params.keepFailed) {
        m_Report = report;
        cout << qPrintable(m_Report);
        EG_ERR_RETURN(QString("shell layer: %1 columns through the wall, %2 top faces intersecting the wall, %3 inverted or twisted prisms and %4 edges of the top through its own faces; their nodes are in %5")
                      .arg(n_wallhit).arg(n_topwall).arg(n_inverted).arg(n_cross).arg(file_name));
      }
    }
  }


  //
  // what the layer looks like
  //
  {
    std::vector<double> lean, rel_len, ratio, ang;
    lean.reserve(3*wall.tris.size());
    for (size_t t = 0; t < wall.tris.size(); ++t) {
      const std::array<int,3> &tri = wall.tris[t];
      vec3_t n_b = faceNormalVector(wall.points[tri[0]], wall.points[tri[1]], wall.points[tri[2]]);
      vec3_t n_t = faceNormalVector(top[tri[0]], top[tri[1]], top[tri[2]]);
      double area_b = n_b.abs(), area_t = n_t.abs();
      if (area_b < 1e-300) continue;
      ratio.push_back(area_t/area_b);
      if (area_t > 1e-300) {
        ang.push_back(rad2deg(acos(std::max(-1.0, std::min(1.0, (n_b*n_t)/(area_b*area_t))))));
      }
      for (int k = 0; k < 3; ++k) {
        vec3_t col = top[tri[k]] - wall.points[tri[k]];
        double c = fabs(col*n_b)/(area_b*std::max(col.abs(), 1e-300));
        lean.push_back(rad2deg(acos(std::max(-1.0, std::min(1.0, c)))));
      }
    }
    for (int i = 0; i < n_wall; ++i) rel_len.push_back(length[i]/h[i]);
    out << "column length / local height: min " << percentile(rel_len, 0) << ", median " << percentile(rel_len, 0.5) << ", p99 " << percentile(rel_len, 0.99)
        << ", max " << percentile(rel_len, 1) << "\n";
    out << "lean of the side edges against the wall face normal: median " << percentile(lean, 0.5) << ", p90 " << percentile(lean, 0.9) << ", p99 "
        << percentile(lean, 0.99) << ", max " << percentile(lean, 1) << " deg\n";
    out << "top/bottom area ratio: min " << percentile(ratio, 0) << ", median " << percentile(ratio, 0.5) << ", p99 " << percentile(ratio, 0.99) << ", max "
        << percentile(ratio, 1) << "\n";
    out << "angle between top and bottom face: median " << percentile(ang, 0.5) << ", p99 " << percentile(ang, 0.99) << ", max " << percentile(ang, 1) << " deg\n";
  }

  //
  // into the grid: the original cells, one prism per wall triangle, the top patch and (optionally) the shell
  //
  {
    BoundaryCondition bc_top = GuiMainWindow::pointer()->getBC(BoundaryCondition(m_Params.topName, "patch"));
    int code_top = bc_top.getCode();
    int code_shell = -1;
    bool add_shell = !m_Params.shellName.trimmed().isEmpty();
    if (add_shell) {
      BoundaryCondition bc_shell = GuiMainWindow::pointer()->getBC(BoundaryCondition(m_Params.shellName.trimmed(), "patch"));
      code_shell = bc_shell.getCode();
    }
    vtkIdType n_shell_pts = add_shell ? vtkIdType(shell.points.size()) : 0;
    vtkIdType n_shell_tris = add_shell ? vtkIdType(shell.tris.size()) : 0;
    EG_VTKSP(vtkUnstructuredGrid, grid);
    allocateGrid(grid, m_Grid->GetNumberOfCells() + 2*wall.tris.size() + n_shell_tris, n_grid + n_wall + n_shell_pts);
    //
    // The nodes of the mesh keep their data (node type, feature reference, mesh density): the surface mesher
    // and the feature tree rely on them when the case is worked on afterwards. A node of the top takes the data
    // of its wall node, a node of the shell that of the first wall node; both are plain surface nodes which
    // belong to no feature.
    //
    vtkDataArray *new_type   = grid->GetPointData()->GetArray("node_type");
    vtkDataArray *new_entity = grid->GetPointData()->GetArray("node_feature_entity");
    auto plain_node = [&](vtkIdType id_new) {
      if (new_type)   new_type->SetComponent(id_new, 0, EG_SIMPLE_VERTEX);
      if (new_entity) new_entity->SetComponent(id_new, 0, 0);
    };
    for (vtkIdType i = 0; i < n_grid; ++i) {
      grid->GetPoints()->SetPoint(i, x_grid[i].data());
      copyNodeData(m_Grid, i, grid, i);
    }
    for (int i = 0; i < n_wall; ++i) {
      grid->GetPoints()->SetPoint(n_grid + i, top[i].data());
      copyNodeData(m_Grid, new2old[i], grid, n_grid + i);
      plain_node(n_grid + i);
    }
    for (vtkIdType i = 0; i < n_shell_pts; ++i) {
      grid->GetPoints()->SetPoint(n_grid + n_wall + i, shell.points[i].data());
      copyNodeData(m_Grid, new2old[0], grid, n_grid + n_wall + i);
      plain_node(n_grid + n_wall + i);
    }
    for (vtkIdType id_cell = 0; id_cell < m_Grid->GetNumberOfCells(); ++id_cell) {
      EG_GET_CELL(id_cell, m_Grid);
      vtkIdType id_new = grid->InsertNextCell(type_cell, num_pts, pts);
      copyCellData(m_Grid, id_cell, grid, id_new);
    }
    EG_VTKDCC(vtkIntArray, cell_code, grid, "cell_code");
    EG_VTKDCC(vtkIntArray, cell_orgdir, grid, "cell_orgdir");
    EG_VTKDCC(vtkIntArray, cell_curdir, grid, "cell_curdir");
    EG_VTKDCC(vtkIntArray, cell_voldir, grid, "cell_voldir");
    // the generic fields of a new cell are set, not left as allocated (the vtkDoubleArray is not zeroed)
    vtkDataArray *cell_subres = grid->GetCellData()->GetArray("cell_subres");
    vtkDataArray *cell_quality = grid->GetCellData()->GetArray("cell_mesh_quality");
    auto plain_cell = [&](vtkIdType id_cell) {
      if (cell_subres)  cell_subres->SetComponent(id_cell, 0, 0.0);
      if (cell_quality) cell_quality->SetComponent(id_cell, 0, 0.0);
    };
    //
    // A wedge is wound like the classical layer: the base triangle in the order which makes its normal point
    // AWAY from the top (176 120 of 176 120 wedges of the pipe layer; checkMesh on a layer wound the other way:
    // every cell of negative volume, every face pyramid wrong, 2026-09-30). The wall's own winding cannot be
    // relied on for that.
    //
    long n_flipped = 0;
    for (int t = 0; t < cells.size(); ++t) {
      EG_GET_CELL(cells[t], m_Grid);
      vtkIdType ids[6];
      for (int k = 0; k < 3; ++k) {
        ids[k]     = pts[k];
        ids[k + 3] = n_grid + old2new[pts[k]];
      }
      {
        int a = old2new[pts[0]], b = old2new[pts[1]], c = old2new[pts[2]];
        vec3_t n_b = faceNormalVector(wall.points[a], wall.points[b], wall.points[c]);
        vec3_t up  = (top[a] + top[b] + top[c]) - (wall.points[a] + wall.points[b] + wall.points[c]);
        if (n_b*up > 0) {
          std::swap(ids[1], ids[2]);
          std::swap(ids[4], ids[5]);
          ++n_flipped;
        }
      }
      vtkIdType id_pri = grid->InsertNextCell(VTK_WEDGE, 6, ids);
      cell_code->SetValue(id_pri, 0);
      cell_orgdir->SetValue(id_pri, 0);
      cell_curdir->SetValue(id_pri, 0);
      cell_voldir->SetValue(id_pri, 0);
      plain_cell(id_pri);
      vtkIdType top_ids[3] = { ids[3], ids[4], ids[5] };
      vtkIdType id_top = grid->InsertNextCell(VTK_TRIANGLE, 3, top_ids);
      copyCellData(m_Grid, cells[t], grid, id_top);
      cell_code->SetValue(id_top, code_top);
    }
    for (vtkIdType t = 0; t < n_shell_tris; ++t) {
      vtkIdType ids[3];
      for (int k = 0; k < 3; ++k) ids[k] = n_grid + n_wall + shell.tris[t][k];
      vtkIdType id_tri = grid->InsertNextCell(VTK_TRIANGLE, 3, ids);
      cell_code->SetValue(id_tri, code_shell);
      cell_orgdir->SetValue(id_tri, 0);
      cell_curdir->SetValue(id_tri, 0);
      cell_voldir->SetValue(id_tri, 0);
      plain_cell(id_tri);
    }
    makeCopy(grid, m_Grid);
    createIndices(m_Grid);
    GuiMainWindow::pointer()->updateBoundaryCodes(true);
    out << "grid: " << m_Grid->GetNumberOfPoints() << " points, " << m_Grid->GetNumberOfCells() << " cells (" << n_flipped << " of " << cells.size()
        << " wedges wound against the wall's winding); top patch '" << m_Params.topName
        << "' (code " << code_top << ")";
    if (add_shell) out << ", shell patch '" << m_Params.shellName.trimmed() << "' (code " << code_shell << ")";
    out << "; " << timer.elapsed()/1000.0 << " s\n";
  }
  m_Report = report;
  cout << qPrintable(m_Report);
}

void ShellLayer::prepareBoundaryLayerVectors()
{
  EG_VTKDCC(vtkIntArray, cell_code, m_Grid, "cell_code");
  const vtkIdType n_grid = m_Grid->GetNumberOfPoints();
  m_FaceNormals.assign(n_grid, std::vector<vec3_t>());
  m_BestColumn.fill(vec3_t(0,0,0), n_grid);
  m_MarginFloor.fill(2.0, n_grid);
  m_FloorBlended.fill(false, n_grid);
  m_NumStartFromBest = 0;
  m_NumFloorBlends = 0;
  m_NumFloorNodes = 0;
  m_MaxFloorBlend = 0;
  //
  // the unit normals of the layer faces at every layer node, on the fluid side: the start vectors point the way the
  // face normals of the classical computation point (a normal node's vector is its face normal), so the side is
  // the sign of their scalar product, taken by a vote over the normal nodes
  //
  double vote = 0;
  for (vtkIdType id_node = 0; id_node < n_grid; ++id_node) {
    if (!m_BoundaryLayerNode[id_node]) continue;
    for (int i = 0; i < m_Part.n2cGSize(id_node); ++i) {
      vtkIdType id_cell = m_Part.n2cGG(id_node, i);
      if (!isSurface(id_cell, m_Grid) || !m_BoundaryLayerCodes.contains(cell_code->GetValue(id_cell))) continue;
      vec3_t n = GeometryTools::cellNormal(m_Grid, id_cell);
      if (n.abs() < 1e-300) continue;
      n.normalise();
      m_FaceNormals[id_node].push_back(n);
      if (m_NodeTypes[id_node] == NormalNode) vote += n*m_BoundaryLayerVectors[id_node];
    }
  }
  const double side = (vote >= 0) ? 1.0 : -1.0;
  m_FluidSide = side;
  //
  // The constraint planes of the termination: the faces of patches without a layer at a layer node, grouped by
  // direction within the feature angle. One plane holds the column in it, two hold it on their line; three or
  // more leave no direction (a corner of three unlayered faces), and a curved patch gives more than one plane
  // per patch -- both are errors here: a patch which touches the layer must be planar where it meets it, or
  // carry the layer itself (2026-11-03).
  //
  m_ConstraintNormals.assign(n_grid, std::vector<vec3_t>());
  m_NumPlaneNodes = 0;
  m_NumLineNodes = 0;
  m_MaxConstraintTurn = 0;
  {
    const double cos_feature = cos(m_FeatureAngle);
    int n_many = 0;
    vtkIdType id_many = -1;
    for (vtkIdType id_node = 0; id_node < n_grid; ++id_node) {
      if (!m_BoundaryLayerNode[id_node]) continue;
      std::vector<vec3_t> &planes = m_ConstraintNormals[id_node];
      for (int i = 0; i < m_Part.n2cGSize(id_node); ++i) {
        vtkIdType id_cell = m_Part.n2cGG(id_node, i);
        if (!isSurface(id_cell, m_Grid) || m_BoundaryLayerCodes.contains(cell_code->GetValue(id_cell))) continue;
        vec3_t n = GeometryTools::cellNormal(m_Grid, id_cell);
        if (n.abs() < 1e-300) continue;
        n.normalise();
        bool known = false;
        for (size_t k = 0; k < planes.size(); ++k) {
          // signed: the two faces of a knife edge meeting the layer at a root corner have nearly opposite normals and
          // are two planes (the column follows the knife line), not one plane seen from both sides
          if (n*planes[k] > cos_feature) { known = true; break; }
        }
        if (!known) planes.push_back(n);
      }
      if      (planes.size() == 1) ++m_NumPlaneNodes;
      else if (planes.size() == 2) ++m_NumLineNodes;
      else if (planes.size() >  2) { ++n_many; if (id_many < 0) id_many = id_node; }
    }
    if (n_many > 0) {
      vec3_t x;
      m_Grid->GetPoint(id_many, x.data());
      EG_ERR_RETURN(QString("shell layer: %1 layer node(s) lie on three or more faces of patches without a layer which are not in one plane (first at %2, %3, %4): "
                            "a patch which touches the layer must be planar where it meets it, or carry the layer itself").arg(n_many).arg(x[0]).arg(x[1]).arg(x[2]));
    }
  }
  const double sin_margin = sin(deg2rad(m_Params.vectorMargin));
  QVector<double> start_margin(n_grid, 2.0);
  for (vtkIdType id_node = 0; id_node < n_grid; ++id_node) {
    std::vector<vec3_t> &normals = m_FaceNormals[id_node];
    if (normals.empty()) continue;
    for (size_t i = 0; i < normals.size(); ++i) normals[i] *= side;
    vec3_t v = m_BoundaryLayerVectors[id_node];
    if (v.abs() < 1e-300) continue;
    v.normalise();
    double margin_best = 1;
    m_BestColumn[id_node] = bestColumn(normals, margin_best);
    if (!m_ConstraintNormals[id_node].empty()) {
      // held in the plane of a patch without a layer: the start vector and the max-min column turned into it
      vec3_t vc = constrainVector(id_node, v);
      if (vc.abs() < 0.5) {
        vec3_t x;
        m_Grid->GetPoint(id_node, x.data());
        EG_ERR_RETURN(QString("shell layer: the layer vector at (%1, %2, %3) is normal to the face of a patch without a layer and cannot be held in its plane").arg(x[0]).arg(x[1]).arg(x[2]));
      }
      m_MaxConstraintTurn = std::max(m_MaxConstraintTurn, rad2deg(acos(std::max(-1.0, std::min(1.0, v*vc)))));
      v = vc;
      m_BoundaryLayerVectors[id_node] = v;
      vec3_t bc = constrainVector(id_node, m_BestColumn[id_node]);
      if (bc.abs() < 0.5) bc = v;
      m_BestColumn[id_node] = bc;
      margin_best = marginOf(bc, normals);
    }
    double margin = marginOf(v, normals);
    if (margin < sin_margin && lexBetter(sortedDots(m_BestColumn[id_node], normals), sortedDots(v, normals))) {
      m_BoundaryLayerVectors[id_node] = m_BestColumn[id_node];
      margin = margin_best;
      ++m_NumStartFromBest;
    }
    start_margin[id_node] = margin;
  }
  //
  // The floor: no vector may dip into a face (Oliver 2026-10-16: the scalar product must not be negative, zero is
  // allowed). A positive floor was measured and rejected the same day on the knife: the node's own start margin
  // capped at 30 degrees held the nodes beside the pipe-foot corners and the saddle at 30 while those columns keep
  // 21.5 and 0, and the prisms between them inverted (3, none with the free relaxation); the floor lowered to the
  // start margin of any neighbour gave the same 3. Compatibility of neighbouring columns is what the prisms need,
  // and the relaxation provides it; the floor only keeps it from folding a prism at the wall.
  //
  for (vtkIdType id_node = 0; id_node < n_grid; ++id_node) {
    if (start_margin[id_node] > 1.5) continue;
    // a start below the floor (a knife node, a split node; none below zero after the max-min start) keeps what it has
    m_MarginFloor[id_node] = std::min(start_margin[id_node], sin(deg2rad(m_Params.vectorFloor)));
  }
}

void ShellLayer::constrainBoundaryLayerVectors()
{
  const vtkIdType n_grid = m_Grid->GetNumberOfPoints();
  if (m_MarginFloor.size() != n_grid) return;   // not prepared (the classical path)
  if (vtkIdType(m_ConstraintNormals.size()) == n_grid) {
    // the columns of the termination stay in their plane (on their line) through every relaxation pass
    for (vtkIdType id_node = 0; id_node < n_grid; ++id_node) {
      if (m_ConstraintNormals[id_node].empty()) continue;
      vec3_t v = m_BoundaryLayerVectors[id_node];
      if (v.abs() < 1e-300) continue;
      vec3_t vc = constrainVector(id_node, v);
      if (vc.abs() > 0.5) m_BoundaryLayerVectors[id_node] = vc;
    }
  }
  for (vtkIdType id_node = 0; id_node < n_grid; ++id_node) {
    if (m_MarginFloor[id_node] > 1.5) continue;
    const std::vector<vec3_t> &normals = m_FaceNormals[id_node];
    vec3_t v = m_BoundaryLayerVectors[id_node];
    if (v.abs() < 1e-300) continue;
    v.normalise();
    const double floor = m_MarginFloor[id_node];
    if (marginOf(v, normals) >= floor - 1e-12) continue;
    //
    // the smallest blend toward the max-min column which restores the floor; the max-min column itself keeps at
    // least the floor (the floor is at most the margin of the start vector, which is at most the best margin), so
    // the fraction 1 always does, and the bisection narrows it from there
    //
    const vec3_t &best = m_BestColumn[id_node];
    auto blend = [&](double t) -> vec3_t { vec3_t w = (1 - t)*v + t*best; if (w.abs() > 1e-300) w.normalise(); return w; };
    double lo = 0, hi = 1;
    for (int k = 0; k < 40; ++k) {
      double mid = 0.5*(lo + hi);
      if (marginOf(blend(mid), normals) >= floor - 1e-12) hi = mid; else lo = mid;
    }
    m_BoundaryLayerVectors[id_node] = blend(hi);
    if (vtkIdType(m_ConstraintNormals.size()) == n_grid && !m_ConstraintNormals[id_node].empty()) {
      vec3_t vc = constrainVector(id_node, m_BoundaryLayerVectors[id_node]);
      if (vc.abs() > 0.5) m_BoundaryLayerVectors[id_node] = vc;
    }
    ++m_NumFloorBlends;
    m_MaxFloorBlend = std::max(m_MaxFloorBlend, hi);
    if (!m_FloorBlended[id_node]) {
      m_FloorBlended[id_node] = true;
      ++m_NumFloorNodes;
    }
  }
}

vec3_t ShellLayer::constrainVector(vtkIdType id_node, vec3_t v) const
{
  const std::vector<vec3_t> &N = m_ConstraintNormals[id_node];
  if (N.empty()) return v;
  if (N.size() == 1) {
    v -= (v*N[0])*N[0];
  } else if (N.size() == 2) {
    vec3_t t = N[0].cross(N[1]);
    if (t.abs() < 1e-300) return vec3_t(0, 0, 0);
    t.normalise();
    v = (v*t)*t;
  } else {
    return vec3_t(0, 0, 0);
  }
  double l = v.abs();
  if (l < 1e-300) return vec3_t(0, 0, 0);
  v *= 1.0/l;
  return v;
}

vec3_t ShellLayer::constrainPoint(vtkIdType id_node, const vec3_t &x0, const vec3_t &x) const
{
  const std::vector<vec3_t> &N = m_ConstraintNormals[id_node];
  if (N.empty()) return x;
  vec3_t d = x - x0;
  if (N.size() == 1) {
    d -= (d*N[0])*N[0];
  } else if (N.size() == 2) {
    vec3_t t = N[0].cross(N[1]);
    if (t.abs() < 1e-300) return x0;
    t.normalise();
    d = (d*t)*t;
  } else {
    return x0;
  }
  return x0 + d;
}

double ShellLayer::neighbourWeight(vtkIdType id_node, vtkIdType id_snap)
{
  return knifeWeight(id_node, id_snap, m_Params.vectorKnifeAngle);
}

double ShellLayer::knifeWeight(vtkIdType id_node, vtkIdType id_snap, double full_angle)
{
  //
  // A knife-edge column lies in the plane of the fin, which is the plane of the faces around its neighbours: as a
  // template for their columns it is worthless, and averaged in like any other it lays the first ring over
  // (ConcaveConvexKnife S1, 2026-10-16: median margin of the first ring 19.6 degrees against the plate, 7 face
  // nodes below 10; the fin prisms with two knife nodes at 0.43 of base area times column, with one at 0.50,
  // with none at 0.79). Weighted by the margin it keeps to the node's faces the first ring stands at 80 degrees
  // and those prisms at 0.68, 0.76 and 0.97 after the top smoothing; the counts of the check do not move.
  // The weight is full from 15 degrees up (vectorKnifeAngle): the lip where the pipe of ConcaveConvex leaves the box top is a knife
  // by the rule (a 44 degree solid wedge) and its bisector keeps 22 degrees to the faces beside it; the columns
  // there must count in full, because the pyramid bases of the division at that lip are marginal -- with the
  // weight 0.74 (saturation at the vector margin, 30 degrees) or 0.97 (at 22.5) the chain lost 2 face tets at
  // (-0.30, -0.18, 0.55), with 0 the layer 38 prisms. The top smoothing averages the columns with the same
  // weight at a plateau of 5 degrees (topKnifeAngle, see operate): there the lip must count in full too, and the fin's
  // knife columns, at 0.6 .. 0.7 degrees, still count for 0.13.
  //
  const vtkIdType n_grid = m_Grid->GetNumberOfPoints();
  if (m_KnifeNode.size() != n_grid || m_KnifeNode[id_node] || !m_KnifeNode[id_snap]) return 1.0;
  if (m_FaceNormals.size() != size_t(n_grid) || m_FaceNormals[id_node].empty()) return 1.0;
  vec3_t v = m_BoundaryLayerVectors[id_snap];
  if (v.abs() < 1e-300) return 1.0;
  v.normalise();
  const double s_full = sin(deg2rad(full_angle));
  return std::max(0.0, std::min(1.0, marginOf(v, m_FaceNormals[id_node])/s_full));
}

void ShellLayer::computeNodeTypes()
{
  FeatureTree *tree = GuiMainWindow::pointer()->getFeatureTree();
  if (!tree) {
    EG_BUG;   // operate() made sure of it
  }
  const vtkIdType n_grid = m_Grid->GetNumberOfPoints();
  m_NodeTypes.fill(NormalNode, n_grid);
  m_SnapPoints.clear();
  m_SnapPoints.resize(n_grid);
  m_FeatureEdges.clear();
  //
  // the entity of every surface node, validated: a node which has left its entity (a tolerance of half its shortest
  // edge, as the imprint after loading uses) is an ordinary node here -- nothing is adopted on proximity
  //
  QVector<int> entity(n_grid, 0);
  int n_vertex = 0, n_line = 0, n_cleared = 0;
  for (vtkIdType id_node = 0; id_node < n_grid; ++id_node) {
    if (m_Part.n2cGSize(id_node) == 0 || FeatureTree::nodeEntity(m_Grid, id_node) == 0) continue;
    double tol = 0.5*m_Part.getMinSurfaceStencilEdgeLength(id_node);
    entity[id_node] = tree->validateNodeEntity(m_Grid, id_node, tol);
    if (entity[id_node] == 0) {
      ++n_cleared;
    } else if (tree->entityType(entity[id_node]) == FeatureTree::VertexEntity) {
      m_NodeTypes[id_node] = CornerNode;
      ++n_vertex;
    } else if (tree->entityType(entity[id_node]) == FeatureTree::LineEntity) {
      m_NodeTypes[id_node] = EdgeNode;
      ++n_line;
    }
  }
  //
  // a mesh edge runs along a feature line when its two nodes are on the same line, or one is a vertex where the
  // other's line ends, or both are vertices joined by a line of a single edge; such an edge is a feature edge of
  // the layer whatever its dihedral angle, and no other edge is
  //
  // the tree's definition, shared with the surface mesher since 2026-10-22; the references were validated above,
  // and a chord of a sliver triangle with three nodes on one line does not count (see FeatureTree::edgeAlongLine)
  auto along_a_line = [&](vtkIdType a, vtkIdType b) -> bool {
    if (entity[a] == 0 || entity[b] == 0) return false;
    return tree->edgeAlongLine(m_Grid, a, b, m_Part);
  };
  QVector<int> num_feature_edges(n_grid, 0);
  for (vtkIdType id_cell1 = 0; id_cell1 < m_Grid->GetNumberOfCells(); ++id_cell1) {
    if (!isSurface(id_cell1, m_Grid)) continue;
    for (int i = 0; i < m_Part.c2cGSize(id_cell1); ++i) {
      vtkIdType id_cell2 = m_Part.c2cGG(id_cell1, i);
      if (id_cell2 <= id_cell1 || !isSurface(id_cell2, m_Grid)) continue;
      QVector<vtkIdType> nodes;
      m_Part.getCommonNodes(id_cell1, id_cell2, nodes);
      if (nodes.size() != 2) continue;
      if (along_a_line(nodes[0], nodes[1])) {
        m_FeatureEdges.insert(qMakePair(std::min(nodes[0], nodes[1]), std::max(nodes[0], nodes[1])));
        ++num_feature_edges[nodes[0]];
        ++num_feature_edges[nodes[1]];
        addToSnapPoints(nodes[0], nodes[1]);
        addToSnapPoints(nodes[1], nodes[0]);
      } else {
        if (m_NodeTypes[nodes[0]] == NormalNode) m_SnapPoints[nodes[0]].insert(nodes[1]);
        if (m_NodeTypes[nodes[1]] == NormalNode) m_SnapPoints[nodes[1]].insert(nodes[0]);
      }
    }
  }
  storeNodeTypeFields(num_feature_edges);
  cout << "shell layer: node types from the feature tree (" << tree->numVertices() << " vertices, " << tree->numLines() << " lines): "
       << n_vertex << " corner and " << n_line << " edge nodes, " << m_FeatureEdges.size() << " feature edges; "
       << n_cleared << " node(s) had left their entity and count as normal" << endl;
}

QString ShellLayer::usageText()
{
  QString txt;
  txt += "usage: engrid --shell-layer CASE.egc --bc CODES --offset D [options]\n";
  txt += "  --bc CODES              comma-separated boundary codes of the closed wall\n";
  txt += "the shell (the options of --offset-surface):\n";
  txt += "  --offset D              the offset; > 0 outside the closed surface, < 0 inside; with --height-array the factor of the field\n";
  txt += "  --height-array NAME     variable offset: D x the point field NAME (e.g. node_meshdensity_desired)\n";
  txt += "  --voxel H               voxel of the shell (default: a quarter of the smallest offset, grown until the band stays within 1e7 voxels); offsets below two voxels get fine level sets of their own around their nodes\n";
  txt += "  --band LO,HI            bound the shell between LO and HI times the offset\n";
  txt += "  --smooth N              mean-curvature iterations on the level set (default 0)\n";
  txt += "  --adaptivity A          adaptivity of the triangulation of the shell (default 0)\n";
  txt += "  --max-slope S           largest growth of a variable offset per unit surface distance (default 0.5)\n";
  txt += "  --min-component N       shell fragments with fewer triangles are dropped (default 100)\n";
  txt += "  --mesh-smooth N         Laplacian sweeps on the triangulated shell, clamped by the exact distance (default 0)\n";
  txt += "  --mesh-relax W          relaxation of those sweeps (default 0.5)\n";
  txt += "  --no-exact-distance     leave vertices which are closer to the input than requested where the level set put them\n";
  txt += "the layer:\n";
  txt += "  --vector-relax N        relaxations of all layer vectors (default 10)\n";
  txt += "  --vector-margin DEG     a node keeping less than DEG to its faces starts the relaxation from its max-min column (default 30); no vector is relaxed into a face\n";
  txt += "  --vector-floor DEG      a vector keeps at least DEG to its faces through the relaxation and the optimiser where its start had it (default 0: only not into a face)\n";
  txt += "  --top-smooth N          Laplacian sweeps per pass on the columns of the outer surface of the layer, every node put back onto the shell (default 50)\n";
  txt += "  --top-rings N           rings of neighbours around a failing node which are smoothed with it: the reach of the smoothing (default 3)\n";
  txt += "expert settings of the layer (the defaults are the measured values):\n";
  txt += "  --top-passes P          passes of check and smoothing around failing prisms (default 10)\n";
  txt += "  --top-min-angle DEG     smallest acceptable angle of a top triangle; below it the prism is reported and its node smoothed (default 20)\n";
  txt += "  --top-pyramid F         a node whose Laplacian position leaves a prism with a face pyramid below F of its volume (1/6 = a right prism) is placed by a search on the shell instead: validity up to F, then a top angle up to the minimum, then the least distance from the Laplacian position (default 0.05; 0 = the plain Laplacian)\n";
  txt += "  --top-knife-angle DEG   the plateau of the knife weight in the smoothing: a knife neighbour's column counts in full from DEG above the node's faces (default 5)\n";
  txt += "  --vector-knife-angle DEG the same plateau in the vector relaxation (default 15)\n";
  txt += "  --ray-limit F           a ray farther than F x the local height from the shell takes the nearest point of the shell (default 5)\n";
  txt += "  --gap-fraction F        in a gap the height is at most F of the way to the medial surface, the shell rebuilt with the capped heights (default 0.5; 0 = off)\n";
  txt += "  --gap-angle DEG         the cap applies where the wall met is within DEG of facing the column (default 60)\n";
  txt += "  --types-only            stop after the node classification and the margin file (the layer is not built)\n";
  txt += "  --split-margin DEG      a node where no single column keeps DEG to all its faces is marked for splitting (default 30; reported, not yet split)\n";
  txt += "  --margin-file FILE      the wall with the vectors of every node (initial, smoothed, best), their margins and the marks (default shell_layer_margins.vtp)\n";
  txt += "  --area-ratio R          top/bottom area of a prism within [1/R, R]; out of bounds the prism's nodes are smoothed (default 3)\n";
  txt += "  --angle A               largest angle between top and bottom face in degrees (default 45; reported)\n";
  txt += "  --height-ratio R        a prism whose top lies closer to the plane of its base than R x its longest base edge is thin, a sliver (default 0.05; reported)\n";
  txt += "  --keep                  build the layer even if columns or prisms are invalid\n";
  txt += "  --name NAME             name of the top patch (default layer_top)\n";
  txt += "  --shell-name NAME       also add the shell as a patch of this name\n";
  txt += "  --failed FILE           file for the failing nodes (default shell_layer_failed.vtp)\n";
  txt += "  --out CASE_OUT.egc      save the case with the layer (default: not saved)\n";
  txt += "exit codes: 0 success, 1 usage error, 2 failure\n";
  return txt;
}

int ShellLayer::runCommandLine(const QStringList &args)
{
  QString case_file, out_file;
  QSet<int> bcs;
  Parameters p;
  bool have_offset = false;
  for (int i = 0; i < args.size(); ++i) {
    QString a = args[i];
    auto next = [&](QString &v) -> bool { if (i + 1 >= args.size()) { cerr << "engrid --shell-layer: " << qPrintable(a) << " needs a value\n"; return false; } v = args[++i]; return true; };
    QString v;
    if      (a == "--bc")            { if (!next(v)) return 1; foreach (QString s, v.split(",", Qt::SkipEmptyParts)) bcs.insert(s.toInt()); }
    else if (a == "--offset")        { if (!next(v)) return 1; p.shell.offset = v.toDouble(); have_offset = true; }
    else if (a == "--height-array")  { if (!next(v)) return 1; p.heightArray = v; p.shell.variable = true; }
    else if (a == "--voxel")         { if (!next(v)) return 1; p.shell.voxel = v.toDouble(); }
    else if (a == "--band")          { if (!next(v)) return 1; QStringList lh = v.split(","); if (lh.size() != 2) { cerr << "engrid --shell-layer: --band expects LO,HI\n"; return 1; } p.shell.bandLo = lh[0].toDouble(); p.shell.bandHi = lh[1].toDouble(); }
    else if (a == "--smooth")        { if (!next(v)) return 1; p.shell.smooth = v.toInt(); }
    else if (a == "--adaptivity")    { if (!next(v)) return 1; p.shell.adaptivity = v.toDouble(); }
    else if (a == "--max-slope")     { if (!next(v)) return 1; p.shell.maxSlope = v.toDouble(); }
    else if (a == "--min-component") { if (!next(v)) return 1; p.shell.minComponent = v.toInt(); }
    else if (a == "--mesh-smooth")   { if (!next(v)) return 1; p.shell.meshSmooth = v.toInt(); }
    else if (a == "--mesh-relax")    { if (!next(v)) return 1; p.shell.meshRelax = v.toDouble(); }
    else if (a == "--no-exact-distance") { p.shell.exactSnap = false; }
    else if (a == "--vector-relax")  { if (!next(v)) return 1; p.vectorRelax = v.toInt(); }
    else if (a == "--vector-margin") { if (!next(v)) return 1; p.vectorMargin = v.toDouble(); }
    else if (a == "--vector-floor")  { if (!next(v)) return 1; p.vectorFloor = v.toDouble(); }
    else if (a == "--top-smooth")    { if (!next(v)) return 1; p.topSmooth = v.toInt(); }
    else if (a == "--top-rings")     { if (!next(v)) return 1; p.topRings = v.toInt(); }
    else if (a == "--top-passes")    { if (!next(v)) return 1; p.topPasses = v.toInt(); }
    else if (a == "--top-min-angle") { if (!next(v)) return 1; p.topMinAngle = v.toDouble(); }
    else if (a == "--top-pyramid")   { if (!next(v)) return 1; p.topPyramidMin = v.toDouble(); }
    else if (a == "--top-knife-angle")    { if (!next(v)) return 1; p.topKnifeAngle = v.toDouble(); }
    else if (a == "--vector-knife-angle") { if (!next(v)) return 1; p.vectorKnifeAngle = v.toDouble(); }
    else if (a == "--ray-limit")     { if (!next(v)) return 1; p.rayLimit = v.toDouble(); }
    else if (a == "--gap-fraction")  { if (!next(v)) return 1; p.gapFraction = v.toDouble(); }
    else if (a == "--gap-angle")     { if (!next(v)) return 1; p.gapMeetingAngle = v.toDouble(); }
    else if (a == "--types-only")    { p.typesOnly = true; }
    else if (a == "--split-margin")  { if (!next(v)) return 1; p.splitMargin = v.toDouble(); }
    else if (a == "--margin-file")   { if (!next(v)) return 1; p.marginFile = v; }
    else if (a == "--area-ratio")    { if (!next(v)) return 1; p.maxAreaRatio = v.toDouble(); }
    else if (a == "--angle")         { if (!next(v)) return 1; p.maxAngle = v.toDouble(); }
    else if (a == "--height-ratio")  { if (!next(v)) return 1; p.minHeightRatio = v.toDouble(); }
    else if (a == "--keep")          { p.keepFailed = true; }
    else if (a == "--name")          { if (!next(v)) return 1; p.topName = v; }
    else if (a == "--shell-name")    { if (!next(v)) return 1; p.shellName = v; }
    else if (a == "--failed")        { if (!next(v)) return 1; p.failedFile = v; }
    else if (a == "--out")           { if (!next(v)) return 1; out_file = v; }
    else if (a.startsWith("-"))      { cerr << "engrid --shell-layer: unknown option " << qPrintable(a) << "\n" << qPrintable(usageText()); return 1; }
    else if (case_file.isEmpty())    { case_file = a; }
    else                             { cerr << "engrid --shell-layer: unexpected argument " << qPrintable(a) << "\n" << qPrintable(usageText()); return 1; }
  }
  if (case_file.isEmpty() || bcs.isEmpty() || !have_offset) {
    cerr << qPrintable(usageText());
    return 1;
  }
  int exit_code = 0;
  try {
    GuiMainWindow *mw = GuiMainWindow::pointer();
    QFileInfo file_info(case_file);
    if (!file_info.exists()) {
      EG_ERR_RETURN("case file not found: " + case_file);
    }
    mw->open(file_info.absoluteFilePath(), false);
    mw->updateBoundaryCodes(true);
    ShellLayer op;
    op.setGrid(mw->getGrid());
    op.setBoundaryCodes(bcs);
    op.setParameters(p);
    op();
    if (!out_file.isEmpty()) {
      QString saved = mw->saveAs(out_file, false);
      cout << "case saved as " << qPrintable(saved) << endl;
    }
  } catch (Error err) {
    // in batch mode Error::display() throws; the text goes to the terminal and the exit code tells the caller
    cout.flush();
    cerr << "\nengrid --shell-layer: ERROR\n" << qPrintable(err.getText()) << endl;
    exit_code = 2;
  }
  return exit_code;
}
