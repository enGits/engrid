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
#ifdef ENGRID_USE_OPENVDB
#include <openvdb/openvdb.h>
#include <openvdb/tools/MeshToVolume.h>
#include <openvdb/tools/Interpolation.h>
#include <openvdb/tools/Composite.h>
#endif

#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/Surface_mesh.h>
#include <CGAL/Polygon_mesh_processing/corefinement.h>
#include <CGAL/Polygon_mesh_processing/orient_polygon_soup.h>
#include <CGAL/Polygon_mesh_processing/polygon_soup_to_polygon_mesh.h>
#include <CGAL/Polygon_mesh_processing/orientation.h>
#include <CGAL/Polygon_mesh_processing/measure.h>
#include <CGAL/Polygon_mesh_processing/self_intersections.h>
#include <CGAL/AABB_tree.h>
#include <CGAL/AABB_traits_3.h>
#include <CGAL/AABB_triangle_primitive_3.h>

#include "surfacerepair.h"
#include "guimainwindow.h"
#include "geometrytools.h"

#include <QElapsedTimer>
#include <QHash>

#include <algorithm>
#include <functional>
#include <memory>
#include <vector>

typedef QPair<vtkIdType, vtkIdType> edge_t;

static inline edge_t edgeKey(vtkIdType a, vtkIdType b)
{
  return edge_t(std::min(a, b), std::max(a, b));
}

// ---------------------------------------------------------------------------------------------------------------------
// the level sets (OpenVDB types stay out of the header)
// ---------------------------------------------------------------------------------------------------------------------

#ifdef ENGRID_USE_OPENVDB
struct RepairLevelSets
{
  openvdb::math::Transform::Ptr        xform;
  QMap<int, openvdb::FloatGrid::Ptr>   of_shell;   ///< shell index -> its level set (closed shells only)
  openvdb::FloatGrid::Ptr              joined;     ///< the CSG union of all of them

  openvdb::FloatGrid::Ptr levelSet(const QVector<vec3_t> &X, const QVector<SurfaceRepair::Triangle> &tris, const QVector<int> &subset)
  {
    QHash<vtkIdType, int> local;
    std::vector<openvdb::Vec3s> pts;
    std::vector<openvdb::Vec3I> tri;
    tri.reserve(subset.size());
    foreach (int t, subset) {
      openvdb::Vec3I id;
      for (int j = 0; j < 3; ++j) {
        vtkIdType n = tris[t].node[j];
        auto it = local.find(n);
        if (it == local.end()) {
          it = local.insert(n, int(pts.size()));
          pts.push_back(openvdb::Vec3s(float(X[n][0]), float(X[n][1]), float(X[n][2])));
        }
        id[j] = it.value();
      }
      tri.push_back(id);
    }
    return openvdb::tools::meshToLevelSet<openvdb::FloatGrid>(*xform, pts, tri, std::vector<openvdb::Vec4I>(), 3.0f);
  }
};
#endif

// ---------------------------------------------------------------------------------------------------------------------

SurfaceRepair::SurfaceRepair()
{
  m_Grid         = NULL;
  m_Impl         = NULL;
  m_Voxel        = 0;
  m_FeatureAngle = 20;
  m_AnythingToDo = false;
  m_NumBuried    = 0;
  m_NumAmbiguous = 0;
}

void SurfaceRepair::recordLine(QString line)
{
  cout << "[repair] " << qPrintable(line) << endl;
  m_Record += line + "\n";
}

int SurfaceRepair::numShells() const
{
  int n = 0;
  foreach (const Shell &s, m_Shells) {
    if (s.alive) ++n;
  }
  return n;
}

int SurfaceRepair::newCode(QString name)
{
  int code = 1;
  foreach (int c, m_Names.keys()) {
    code = std::max(code, c + 1);
  }
  m_Names[code] = name;
  m_NewCodes.insert(code);
  GuiMainWindow::pointer()->setBC(code, BoundaryCondition(name, "patch", code));
  return code;
}

// ---------------------------------------------------------------------------------------------------------------------
// grid <-> triangles
// ---------------------------------------------------------------------------------------------------------------------

void SurfaceRepair::readGrid(vtkUnstructuredGrid *grid, QVector<vec3_t> &x, QVector<Triangle> &tris)
{
  x.resize(grid->GetNumberOfPoints());
  for (vtkIdType id_node = 0; id_node < grid->GetNumberOfPoints(); ++id_node) {
    grid->GetPoint(id_node, x[id_node].data());
  }
  EG_VTKDCC(vtkIntArray, cell_code, grid, "cell_code");
  tris.clear();
  for (vtkIdType id_cell = 0; id_cell < grid->GetNumberOfCells(); ++id_cell) {
    if (!isSurface(id_cell, grid)) {
      continue;
    }
    EG_GET_CELL(id_cell, grid);
    for (int i = 1; i + 1 < num_pts; ++i) {   // polygons fanned from the first corner
      Triangle t;
      t.node[0] = pts[0];
      t.node[1] = pts[i];
      t.node[2] = pts[i + 1];
      t.code    = cell_code->GetValue(id_cell);
      if (t.node[0] == t.node[1] || t.node[1] == t.node[2] || t.node[2] == t.node[0]) {
        continue;
      }
      tris.append(t);
    }
  }
}

void SurfaceRepair::buildGrid(const QVector<vec3_t> &x, const QVector<Triangle> &tris, vtkUnstructuredGrid *grid)
{
  allocateGrid(grid, tris.size(), x.size());
  for (int i = 0; i < x.size(); ++i) {
    vec3_t p = x[i];
    grid->GetPoints()->SetPoint(i, p.data());
  }
  EG_VTKDCC(vtkIntArray, cell_code, grid, "cell_code");
  EG_VTKDCC(vtkIntArray, orgdir,    grid, "cell_orgdir");
  EG_VTKDCC(vtkIntArray, voldir,    grid, "cell_voldir");
  EG_VTKDCC(vtkIntArray, curdir,    grid, "cell_curdir");
  foreach (const Triangle &t, tris) {
    vtkIdType pts[3] = { t.node[0], t.node[1], t.node[2] };
    vtkIdType id_cell = grid->InsertNextCell(VTK_TRIANGLE, 3, pts);
    cell_code->SetValue(id_cell, t.code);
    orgdir->SetValue(id_cell, 0);
    voldir->SetValue(id_cell, 0);
    curdir->SetValue(id_cell, 0);
  }
}

void SurfaceRepair::loadTriangles()
{
  readGrid(m_Grid, m_X, m_Tris);
  m_Names.clear();
  GuiMainWindow *mw = GuiMainWindow::pointer();
  foreach (int bc, mw->getAllBoundaryCodes()) {
    m_Names[bc] = mw->getBC(bc).getName();
  }
  if (m_Voxel <= 0) {
    vec3_t x_min(1e99, 1e99, 1e99), x_max(-1e99, -1e99, -1e99);
    foreach (const vec3_t &p, m_X) {
      for (int d = 0; d < 3; ++d) {
        x_min[d] = std::min(x_min[d], p[d]);
        x_max[d] = std::max(x_max[d], p[d]);
      }
    }
    m_Voxel = (x_max - x_min).abs()/3000.0;
    recordLine(QString("voxel size %1 (the bounding box diagonal %2 / 3000)").arg(m_Voxel).arg((x_max - x_min).abs()));
  } else {
    recordLine(QString("voxel size %1").arg(m_Voxel));
  }
}

void SurfaceRepair::edgeMap(const QVector<Triangle> &tris, QHash<edge_t, QVector<int> > &e2t) const
{
  e2t.clear();
  e2t.reserve(3*tris.size());
  for (int t = 0; t < tris.size(); ++t) {
    for (int j = 0; j < 3; ++j) {
      e2t[edgeKey(tris[t].node[j], tris[t].node[(j + 1) % 3])].append(t);
    }
  }
}

double SurfaceRepair::signedVolume(const QVector<vec3_t> &x, const QVector<Triangle> &tris, const QVector<int> &subset) const
{
  double V = 0;
  foreach (int t, subset) {
    V += x[tris[t].node[0]]*(x[tris[t].node[1]].cross(x[tris[t].node[2]]))/6.0;
  }
  return V;
}

// ---------------------------------------------------------------------------------------------------------------------
// shells
// ---------------------------------------------------------------------------------------------------------------------

void SurfaceRepair::buildShells()
{
  QHash<edge_t, QVector<int> > e2t;
  edgeMap(m_Tris, e2t);
  QVector<int> parent(m_Tris.size());
  for (int i = 0; i < parent.size(); ++i) parent[i] = i;
  std::function<int(int)> find = [&](int a) {
    while (parent[a] != a) { parent[a] = parent[parent[a]]; a = parent[a]; }
    return a;
  };
  auto unite = [&](int a, int b) { a = find(a); b = find(b); if (a != b) parent[a] = b; };
  for (auto i = e2t.begin(); i != e2t.end(); ++i) {
    const QVector<int> &faces = i.value();
    if (faces.size() == 2) {
      unite(faces[0], faces[1]);
    } else if (faces.size() > 2) {
      // a non-manifold edge: two coincident caps share their rim with the walls they belong to; only faces of the
      // same code connect across it
      for (int a = 0; a < faces.size(); ++a) {
        for (int b = a + 1; b < faces.size(); ++b) {
          if (m_Tris[faces[a]].code == m_Tris[faces[b]].code) {
            unite(faces[a], faces[b]);
          }
        }
      }
    }
  }
  QMap<int, int> shell_of_root;
  m_Shells.clear();
  m_ShellOfTri.resize(m_Tris.size());
  for (int t = 0; t < m_Tris.size(); ++t) {
    int r = find(t);
    if (!shell_of_root.contains(r)) {
      shell_of_root[r] = m_Shells.size();
      m_Shells.append(Shell());
    }
    int s = shell_of_root[r];
    m_ShellOfTri[t] = s;
    m_Shells[s].tris.append(t);
    m_Shells[s].codes.insert(m_Tris[t].code);
  }
  for (int s = 0; s < m_Shells.size(); ++s) {
    Shell &shell = m_Shells[s];
    // closed: every edge of the shell on exactly two of its faces
    QHash<edge_t, int> count;
    foreach (int t, shell.tris) {
      for (int j = 0; j < 3; ++j) {
        count[edgeKey(m_Tris[t].node[j], m_Tris[t].node[(j + 1) % 3])] += 1;
      }
    }
    int num_open = 0, num_multi = 0;
    for (auto i = count.begin(); i != count.end(); ++i) {
      if (i.value() == 1) ++num_open;
      if (i.value() > 2) ++num_multi;
    }
    shell.closed = (num_open == 0 && num_multi == 0);
    shell.x_min = vec3_t(1e99, 1e99, 1e99);
    shell.x_max = vec3_t(-1e99, -1e99, -1e99);
    foreach (int t, shell.tris) {
      for (int j = 0; j < 3; ++j) {
        const vec3_t &p = m_X[m_Tris[t].node[j]];
        for (int d = 0; d < 3; ++d) {
          shell.x_min[d] = std::min(shell.x_min[d], p[d]);
          shell.x_max[d] = std::max(shell.x_max[d], p[d]);
        }
      }
    }
    orientShell(shell);
    QStringList names;
    foreach (int c, shell.codes) names << m_Names.value(c, QString::number(c));
    names.sort();
    recordLine(QString("shell %1 {%2}: %3 faces, %4%5").arg(s).arg(names.join(", ")).arg(shell.tris.size())
               .arg(shell.closed ? QString("closed, volume %1").arg(shell.volume) : QString("open (%1 open edges, %2 edges with more than two faces)").arg(num_open).arg(num_multi))
               .arg(shell.closed ? "" : " -- left as it is: no level set, nothing is buried in it or taken from it, its touching and"
                                     " overlapping neighbours stay unresolved; close it first (--fill-holes, or the dialog's option)"));
  }
}

void SurfaceRepair::orientShell(Shell &shell)
{
  // a consistent winding over the shell's own adjacency (the same rule as the shell itself), then outward if closed
  QHash<edge_t, QVector<int> > e2t;
  foreach (int t, shell.tris) {
    for (int j = 0; j < 3; ++j) {
      e2t[edgeKey(m_Tris[t].node[j], m_Tris[t].node[(j + 1) % 3])].append(t);
    }
  }
  auto runs = [&](const Triangle &tri, vtkIdType a, vtkIdType b) {   // does the triangle traverse a -> b?
    for (int j = 0; j < 3; ++j) {
      if (tri.node[j] == a && tri.node[(j + 1) % 3] == b) return true;
    }
    return false;
  };
  QSet<int> visited;
  foreach (int t0, shell.tris) {
    if (visited.contains(t0)) continue;
    QList<int> queue;
    queue.append(t0);
    visited.insert(t0);
    while (!queue.isEmpty()) {
      int t = queue.takeFirst();
      for (int j = 0; j < 3; ++j) {
        vtkIdType a = m_Tris[t].node[j], b = m_Tris[t].node[(j + 1) % 3];
        const QVector<int> &faces = e2t[edgeKey(a, b)];
        foreach (int n, faces) {
          if (n == t || visited.contains(n)) continue;
          if (faces.size() > 2 && m_Tris[n].code != m_Tris[t].code) continue;
          if (runs(m_Tris[n], a, b)) {
            std::swap(m_Tris[n].node[1], m_Tris[n].node[2]);
          }
          visited.insert(n);
          queue.append(n);
        }
      }
    }
  }
  shell.volume = signedVolume(m_X, m_Tris, shell.tris);
  if (shell.closed && shell.volume < 0) {
    foreach (int t, shell.tris) {
      std::swap(m_Tris[t].node[1], m_Tris[t].node[2]);
    }
    shell.volume = -shell.volume;
  }
}

// ---------------------------------------------------------------------------------------------------------------------
// classification by the level sets
// ---------------------------------------------------------------------------------------------------------------------

void SurfaceRepair::classifyPairs()
{
#ifdef ENGRID_USE_OPENVDB
  RepairLevelSets *ls = static_cast<RepairLevelSets*>(m_Impl);
  QElapsedTimer timer;
  timer.start();
  ls->of_shell.clear();
  for (int s = 0; s < m_Shells.size(); ++s) {
    Shell &shell = m_Shells[s];
    if (!shell.alive || !shell.closed) continue;
    bool excluded = false;
    foreach (int c, shell.codes) {
      if (m_Excluded.contains(c)) excluded = true;
    }
    if (excluded) continue;
    ls->of_shell[s] = ls->levelSet(m_X, m_Tris, shell.tris);
  }
  recordLine(QString("%1 level set(s) of the closed shells in %2 s").arg(ls->of_shell.size()).arg(timer.elapsed()/1000.0));
  m_Pairs.clear();
  int num_apart = 0;
  QList<int> keys = ls->of_shell.keys();
  for (int i = 0; i < keys.size(); ++i) {
    for (int j = i + 1; j < keys.size(); ++j) {
      const Shell &A = m_Shells[keys[i]];
      const Shell &B = m_Shells[keys[j]];
      bool boxes_apart = false;
      for (int d = 0; d < 3; ++d) {
        if (A.x_max[d] + 5*m_Voxel < B.x_min[d] || B.x_max[d] + 5*m_Voxel < A.x_min[d]) boxes_apart = true;
      }
      if (boxes_apart) {
        ++num_apart;
        continue;
      }
      openvdb::FloatGrid::Ptr GA = ls->of_shell[keys[i]], GB = ls->of_shell[keys[j]];
      double dist = 1e99;
      openvdb::Vec3d where(0, 0, 0);
      auto sweep = [&](openvdb::FloatGrid::Ptr P, openvdb::FloatGrid::Ptr Q) {
        openvdb::tools::GridSampler<openvdb::FloatGrid, openvdb::tools::BoxSampler> sq(*Q);
        for (auto it = P->cbeginValueOn(); it; ++it) {
          openvdb::Vec3d x = P->indexToWorld(it.getCoord());
          double m = std::max(double(*it), double(sq.wsSample(x)));
          if (m < dist) { dist = m; where = x; }
        }
      };
      sweep(GA, GB);
      sweep(GB, GA);
      Pair p;
      p.a = keys[i];
      p.b = keys[j];
      p.distance = dist;
      p.where = vec3_t(where[0], where[1], where[2]);
      p.cls = (dist < -0.5*m_Voxel) ? Overlap : ((dist <= 1.5*m_Voxel) ? Touching : Apart);
      if (p.cls == Apart) {
        ++num_apart;
        continue;
      }
      m_Pairs.append(p);
      QStringList na, nb;
      foreach (int c, A.codes) na << m_Names.value(c);
      foreach (int c, B.codes) nb << m_Names.value(c);
      na.sort(); nb.sort();
      recordLine(QString("{%1} | {%2}: %3, closest approach %4 (%5 voxels) at (%6, %7, %8)").arg(na.join(", ")).arg(nb.join(", "))
                 .arg(p.cls == Overlap ? "OVERLAP" : "TOUCHING").arg(dist).arg(dist/m_Voxel).arg(where[0]).arg(where[1]).arg(where[2]));
    }
  }
  recordLine(QString("%1 pair(s) apart, %2 touching or overlapping, classified in %3 s").arg(num_apart).arg(m_Pairs.size()).arg(timer.elapsed()/1000.0));
#endif
}

// ---------------------------------------------------------------------------------------------------------------------
// the exact union of every overlap group
// ---------------------------------------------------------------------------------------------------------------------

namespace {
  typedef CGAL::Exact_predicates_inexact_constructions_kernel EK;
  typedef CGAL::Surface_mesh<EK::Point_3>                      EMesh;
  typedef std::vector<EK::Triangle_3>::iterator                ETriIterator;
  typedef CGAL::AABB_triangle_primitive_3<EK, ETriIterator>    EPrimitive;
  typedef CGAL::AABB_traits_3<EK, EPrimitive>                  ETraits;
  typedef CGAL::AABB_tree<ETraits>                             ETree;
  namespace PMP = CGAL::Polygon_mesh_processing;
}

void SurfaceRepair::uniteGroups()
{
  QVector<int> parent(m_Shells.size());
  for (int i = 0; i < parent.size(); ++i) parent[i] = i;
  std::function<int(int)> find = [&](int a) {
    while (parent[a] != a) { parent[a] = parent[parent[a]]; a = parent[a]; }
    return a;
  };
  foreach (const Pair &p, m_Pairs) {
    if (p.cls == Overlap) {
      int a = find(p.a), b = find(p.b);
      if (a != b) parent[a] = b;
    }
  }
  QMap<int, QVector<int> > groups;
  for (int s = 0; s < m_Shells.size(); ++s) {
    if (m_Shells[s].alive && m_Shells[s].closed) {
      groups[find(s)].append(s);
    }
  }
  foreach (QVector<int> members, groups) {
    if (members.size() < 2) continue;
    // the largest shell first (the body), the parts united into it
    // (three equal nozzles: the tie goes by the shell index, so the union sequence -- and its triangulation -- is the same from run to run)
    std::sort(members.begin(), members.end(), [&](int a, int b) { return m_Shells[a].volume != m_Shells[b].volume ? m_Shells[a].volume > m_Shells[b].volume : a < b; });
    QStringList names;
    std::vector<EK::Triangle_3> input_tris;
    std::vector<int>            input_codes;
    QElapsedTimer timer;
    timer.start();
    EMesh acc;
    bool first = true;
    foreach (int s, members) {
      const Shell &shell = m_Shells[s];
      QStringList sn;
      foreach (int c, shell.codes) sn << m_Names.value(c);
      sn.sort();
      names << "{" + sn.join(", ") + "}";
      QHash<vtkIdType, std::size_t> local;
      std::vector<EK::Point_3> pts;
      std::vector<std::vector<std::size_t> > polys;
      foreach (int t, shell.tris) {
        std::vector<std::size_t> poly(3);
        for (int j = 0; j < 3; ++j) {
          vtkIdType n = m_Tris[t].node[j];
          auto it = local.find(n);
          if (it == local.end()) {
            it = local.insert(n, pts.size());
            pts.push_back(EK::Point_3(m_X[n][0], m_X[n][1], m_X[n][2]));
          }
          poly[j] = it.value();
        }
        polys.push_back(poly);
        input_tris.push_back(EK::Triangle_3(EK::Point_3(m_X[m_Tris[t].node[0]][0], m_X[m_Tris[t].node[0]][1], m_X[m_Tris[t].node[0]][2]),
                                            EK::Point_3(m_X[m_Tris[t].node[1]][0], m_X[m_Tris[t].node[1]][1], m_X[m_Tris[t].node[1]][2]),
                                            EK::Point_3(m_X[m_Tris[t].node[2]][0], m_X[m_Tris[t].node[2]][1], m_X[m_Tris[t].node[2]][2])));
        input_codes.push_back(m_Tris[t].code);
      }
      PMP::orient_polygon_soup(pts, polys);
      EMesh m;
      PMP::polygon_soup_to_polygon_mesh(pts, polys, m);
      if (!CGAL::is_closed(m)) {
        EG_ERR_RETURN("repair: the shell " + sn.join(", ") + " is not a closed polygon mesh for the union");
      }
      if (!PMP::does_bound_a_volume(m)) {
        PMP::orient_to_bound_a_volume(m);
      }
      if (PMP::does_self_intersect(m)) {
        EG_ERR_RETURN("repair: the shell " + sn.join(", ") + " intersects itself; the exact union needs shells without self-intersections");
      }
      if (first) {
        acc = m;
        first = false;
        continue;
      }
      EMesh out;
      bool ok = false;
      try {
        ok = PMP::corefine_and_compute_union(acc, m, out);
      } catch (std::exception &e) {
        EG_ERR_RETURN("repair: the union with " + sn.join(", ") + " failed: " + QString(e.what()));
      }
      if (!ok) {
        EG_ERR_RETURN("repair: the union with " + sn.join(", ") + " is not a valid volume (CGAL corefinement refused it)");
      }
      acc = out;
    }
    // the union's faces into the triangle list, each with the code of the input face it lies on
    ETree tree(input_tris.begin(), input_tris.end());
    tree.accelerate_distance_queries();
    // The order CGAL emits the faces in is not the same from run to run (measured 2026-11-13: two runs of the
    // same command gave the same triangle set in a different order, and the mesher's result with it); the faces
    // are sorted by their centroid and the vertices numbered in the order of their first use.
    struct UnionFace { double key[6]; EMesh::Vertex_index v[3]; int code; };   // the centroid, then the first corner
    std::vector<UnionFace> ufaces;
    Shell united;
    united.closed = true;
    double shortest = 1e99;
    for (auto f : acc.faces()) {
      UnionFace uf;
      int k = 0;
      vec3_t c(0, 0, 0);
      for (auto v : CGAL::vertices_around_face(acc.halfedge(f), acc)) {
        if (k >= 3) {
          EG_ERR_RETURN("repair: the union returned a face with more than three corners");
        }
        uf.v[k++] = v;
        EK::Point_3 p = acc.point(v);
        c += vec3_t(CGAL::to_double(p.x()), CGAL::to_double(p.y()), CGAL::to_double(p.z()));
      }
      if (k != 3) {
        EG_ERR_RETURN("repair: the union returned a face with " + QString::number(k) + " corners");
      }
      c *= 1.0/3.0;
      // the corners rotated so that the lexicographically smallest point comes first (the halfedge CGAL starts a
      // face with is not the same from run to run either; the winding is kept)
      {
        vec3_t q[3];
        for (int j = 0; j < 3; ++j) {
          EK::Point_3 p = acc.point(uf.v[j]);
          q[j] = vec3_t(CGAL::to_double(p.x()), CGAL::to_double(p.y()), CGAL::to_double(p.z()));
        }
        auto less = [](const vec3_t &a, const vec3_t &b) {
          for (int d = 0; d < 3; ++d) {
            if (a[d] != b[d]) return a[d] < b[d];
          }
          return false;
        };
        int j_min = 0;
        for (int j = 1; j < 3; ++j) {
          if (less(q[j], q[j_min])) j_min = j;
        }
        EMesh::Vertex_index rotated[3] = { uf.v[j_min], uf.v[(j_min + 1) % 3], uf.v[(j_min + 2) % 3] };
        for (int j = 0; j < 3; ++j) uf.v[j] = rotated[j];
        for (int d = 0; d < 3; ++d) uf.key[3 + d] = q[j_min][d];
      }
      ETree::Point_and_primitive_id hit = tree.closest_point_and_primitive(EK::Point_3(c[0], c[1], c[2]));
      uf.code = input_codes[int(hit.second - input_tris.begin())];
      for (int d = 0; d < 3; ++d) uf.key[d] = c[d];
      ufaces.push_back(uf);
    }
    std::sort(ufaces.begin(), ufaces.end(), [](const UnionFace &a, const UnionFace &b) {
      for (int d = 0; d < 6; ++d) {
        if (a.key[d] != b.key[d]) return a.key[d] < b.key[d];
      }
      return a.code < b.code;
    });
    QHash<EMesh::Vertex_index, vtkIdType> id_of;
    foreach (const UnionFace &uf, ufaces) {
      Triangle t;
      for (int j = 0; j < 3; ++j) {
        auto it = id_of.find(uf.v[j]);
        if (it == id_of.end()) {
          EK::Point_3 p = acc.point(uf.v[j]);
          it = id_of.insert(uf.v[j], m_X.size());
          m_X.append(vec3_t(CGAL::to_double(p.x()), CGAL::to_double(p.y()), CGAL::to_double(p.z())));
        }
        t.node[j] = it.value();
      }
      t.code = uf.code;
      for (int j = 0; j < 3; ++j) {
        shortest = std::min(shortest, (m_X[t.node[j]] - m_X[t.node[(j + 1) % 3]]).abs());
      }
      united.tris.append(m_Tris.size());
      united.codes.insert(t.code);
      m_Tris.append(t);
      m_ShellOfTri.append(m_Shells.size());
    }
    united.x_min = vec3_t(1e99, 1e99, 1e99);
    united.x_max = vec3_t(-1e99, -1e99, -1e99);
    foreach (int t, united.tris) {
      for (int j = 0; j < 3; ++j) {
        const vec3_t &p = m_X[m_Tris[t].node[j]];
        for (int d = 0; d < 3; ++d) {
          united.x_min[d] = std::min(united.x_min[d], p[d]);
          united.x_max[d] = std::max(united.x_max[d], p[d]);
        }
      }
    }
    orientShell(united);
    foreach (int s, members) {
      m_Shells[s].alive = false;
    }
    m_Shells.append(united);
    recordLine(QString("union of %1: %2 faces, volume %3, shortest edge %4, %5 s").arg(names.join(" + ")).arg(united.tris.size())
               .arg(united.volume).arg(shortest).arg(timer.elapsed()/1000.0));
    m_AnythingToDo = true;
  }
}

// ---------------------------------------------------------------------------------------------------------------------
// the buried faces by the offset probe in the joined field
// ---------------------------------------------------------------------------------------------------------------------

void SurfaceRepair::probeBuried()
{
#ifdef ENGRID_USE_OPENVDB
  RepairLevelSets *ls = static_cast<RepairLevelSets*>(m_Impl);
  QElapsedTimer timer;
  timer.start();
  // the joined field: the CSG union of one clean level set per closed shell (one meshToLevelSet over two coincident
  // caps leaves sign pockets at their rim, measured 2026-11-10: 4 of 5900 cap faces probed positive)
  ls->joined.reset();
  int num_fields = 0;
  for (int s = 0; s < m_Shells.size(); ++s) {
    const Shell &shell = m_Shells[s];
    if (!shell.alive || !shell.closed) continue;
    bool excluded = false;
    foreach (int c, shell.codes) {
      if (m_Excluded.contains(c)) excluded = true;
    }
    if (excluded) continue;
    openvdb::FloatGrid::Ptr g = ls->of_shell.contains(s) ? ls->of_shell[s] : ls->levelSet(m_X, m_Tris, shell.tris);
    ls->of_shell[s] = g;
    openvdb::FloatGrid::Ptr copy = g->deepCopy();
    if (!ls->joined) {
      ls->joined = copy;
    } else {
      openvdb::tools::csgUnion(*ls->joined, *copy);
    }
    ++num_fields;
  }
  if (!ls->joined) {
    recordLine("no closed shell: nothing can be buried");
    return;
  }
  openvdb::tools::GridSampler<openvdb::FloatGrid, openvdb::tools::BoxSampler> sampler(*ls->joined);
  double delta = m_Voxel;
  // state per triangle: -1 buried, +1 exposed, 0 within 0.2 voxel of the zero level (decided by the neighbours)
  QVector<int> state(m_Tris.size(), 1);
  QVector<int> alive_tris;
  int num_thin = 0;
  for (int s = 0; s < m_Shells.size(); ++s) {
    const Shell &shell = m_Shells[s];
    if (!shell.alive) continue;
    // an open shell is left as it is: it has no level set, so nothing of its neighbours is buried in it, and
    // it was not united -- a face of its own which reads buried would be removed one-sidedly and leave a rim
    // without a partner (measured 2026-11-13, a launcher with a 3-edge hole in its first stage and no --fill-holes:
    // the two base-plate faces inside a nozzle's footprint read buried from both sides, the remeshed S1 lost
    // them, the assembly refused with "a pinched rim")
    if (!shell.closed) continue;
    foreach (int t, shell.tris) {
      alive_tris.append(t);
      const Triangle &tri = m_Tris[t];
      vec3_t a = m_X[tri.node[0]], b = m_X[tri.node[1]], c = m_X[tri.node[2]];
      vec3_t cen = (1.0/3.0)*(a + b + c);
      vec3_t u = b - a, v = c - a;
      vec3_t n = u.cross(v);
      if (n.abs() <= 0) continue;
      n.normalise();
      vec3_t x_out = cen + delta*n;
      double pp = sampler.wsSample(openvdb::Vec3R(x_out[0], x_out[1], x_out[2]));
      // a face narrower than a voxel cannot be probed at its centroid: a needle the union left along a nozzle's
      // footprint (0.9 mm high, measured 2026-11-12 on such a launcher) sits in the 15 degree wedge between the
      // flaring cone and the base plate, where the voxel field reads negative one voxel from the apex; it follows
      // its neighbours like a face within 0.2 voxel of the zero level
      double e_max = std::max((b - a).abs(), std::max((c - b).abs(), (a - c).abs()));
      double height = (u.cross(v)).abs()/e_max;   // twice the area over the longest edge
      if (height < m_Voxel) {
        state[t] = 0;
        ++num_thin;
      } else if (fabs(pp) <= 0.2*m_Voxel) {
        state[t] = 0;
      } else {
        state[t] = (pp < 0) ? -1 : 1;
      }
    }
  }
  m_NumAmbiguous = 0;
  foreach (int t, alive_tris) {
    if (state[t] == 0) ++m_NumAmbiguous;
  }
  if (m_NumAmbiguous > 0) {
    QHash<edge_t, QVector<int> > e2t;
    QVector<Triangle> alive;
    foreach (int t, alive_tris) alive.append(m_Tris[t]);
    edgeMap(alive, e2t);   // indices into alive_tris
    for (int pass = 0; pass < 10; ++pass) {
      int num_left = 0;
      for (int k = 0; k < alive_tris.size(); ++k) {
        int t = alive_tris[k];
        if (state[t] != 0) continue;
        int votes = 0;
        for (int j = 0; j < 3; ++j) {
          foreach (int m, e2t[edgeKey(alive[k].node[j], alive[k].node[(j + 1) % 3])]) {
            if (m != k && m_ShellOfTri[alive_tris[m]] == m_ShellOfTri[t]) votes += state[alive_tris[m]];
          }
        }
        if (votes != 0) state[t] = (votes > 0) ? 1 : -1; else ++num_left;
      }
      if (num_left == 0) break;
    }
    foreach (int t, alive_tris) {
      if (state[t] == 0) state[t] = 1;
    }
  }
  // the buried faces get the code NAME__buried
  m_NumBuried = 0;
  QMap<int, int> buried_per_code;
  m_BuriedCodeOf.clear();
  for (int s = 0; s < m_Shells.size(); ++s) {
    Shell &shell = m_Shells[s];
    if (!shell.alive) continue;
    foreach (int t, shell.tris) {
      if (state[t] >= 0) continue;
      int code = m_Tris[t].code;
      if (!m_BuriedCodeOf.contains(code)) {
        m_BuriedCodeOf[code] = newCode(m_Names[code] + "__buried");
        m_BuriedCodes.insert(m_BuriedCodeOf[code]);
      }
      buried_per_code[code] += 1;
      m_Tris[t].code = m_BuriedCodeOf[code];
      shell.codes.insert(m_BuriedCodeOf[code]);
      shell.remesh = true;
      ++m_NumBuried;
    }
  }
  QStringList per_code;
  foreach (int code, buried_per_code.keys()) {
    per_code << QString("%1 %2").arg(m_Names[code]).arg(buried_per_code[code]);
  }
  recordLine(QString("buried faces by the offset probe (%1 voxel, joined field of %2 shells): %3 of %4 faces (%5 decided by their neighbours: %6 narrower than a voxel, the rest within 0.2 voxel of zero), %7 s%8")
             .arg(delta/m_Voxel).arg(num_fields).arg(m_NumBuried).arg(alive_tris.size()).arg(m_NumAmbiguous).arg(num_thin).arg(timer.elapsed()/1000.0)
             .arg(per_code.isEmpty() ? QString("") : ": " + per_code.join(", ")));
  if (m_NumBuried > 0) {
    m_AnythingToDo = true;
  }
#endif
}

// ---------------------------------------------------------------------------------------------------------------------
// the feature split of every code
// ---------------------------------------------------------------------------------------------------------------------

void SurfaceRepair::splitFeatures()
{
  QVector<int> alive_tris;
  for (int s = 0; s < m_Shells.size(); ++s) {
    if (!m_Shells[s].alive) continue;
    foreach (int t, m_Shells[s].tris) alive_tris.append(t);
  }
  QVector<Triangle> alive;
  foreach (int t, alive_tris) alive.append(m_Tris[t]);
  QHash<edge_t, QVector<int> > e2t;
  edgeMap(alive, e2t);
  QVector<vec3_t> normal(alive.size());
  for (int k = 0; k < alive.size(); ++k) {
    vec3_t a = m_X[alive[k].node[0]], b = m_X[alive[k].node[1]], c = m_X[alive[k].node[2]];
    vec3_t u = b - a, v = c - a;
    normal[k] = u.cross(v);
    if (normal[k].abs() > 0) normal[k].normalise();
  }
  double cos_lim = cos(GeometryTools::deg2rad(m_FeatureAngle));
  QVector<int> parent(alive.size());
  for (int i = 0; i < parent.size(); ++i) parent[i] = i;
  std::function<int(int)> find = [&](int a) {
    while (parent[a] != a) { parent[a] = parent[parent[a]]; a = parent[a]; }
    return a;
  };
  for (auto i = e2t.begin(); i != e2t.end(); ++i) {
    const QVector<int> &faces = i.value();
    if (faces.size() != 2) continue;
    if (alive[faces[0]].code != alive[faces[1]].code) continue;
    if (normal[faces[0]]*normal[faces[1]] >= cos_lim) {
      int a = find(faces[0]), b = find(faces[1]);
      if (a != b) parent[a] = b;
    }
  }
  // regions per code, largest first
  QMap<int, QMap<int, QVector<int> > > regions;   // code -> root -> alive indices
  for (int k = 0; k < alive.size(); ++k) {
    regions[alive[k].code][find(k)].append(k);
  }
  m_SplitNames.clear();
  foreach (int code, regions.keys()) {
    if (m_BuriedCodes.contains(code)) continue;
    if (regions[code].size() < 2) continue;
    QList<QVector<int> > list = regions[code].values();
    std::sort(list.begin(), list.end(), [](const QVector<int> &a, const QVector<int> &b) { return a.size() != b.size() ? a.size() > b.size() : a[0] < b[0]; });
    QString base = m_Names[code];
    QStringList patches, sizes;
    for (int i = 0; i < list.size(); ++i) {
      QString name = base + "-p" + QString::number(i + 1);
      int new_code = (i == 0) ? -1 : newCode(name);
      if (i == 0) {
        // the largest region keeps the code and takes the first patch name
        m_Names[code] = name;
        GuiMainWindow::pointer()->setBC(code, BoundaryCondition(name, "patch", code));
        new_code = code;
      }
      foreach (int k, list[i]) {
        m_Tris[alive_tris[k]].code = new_code;
        m_Shells[m_ShellOfTri[alive_tris[k]]].codes.insert(new_code);
      }
      patches << name;
      sizes << QString::number(list[i].size());
    }
    m_SplitNames[base] = patches;
    recordLine(QString("%1: %2 patches at the feature edges (> %3 deg): %4 faces").arg(base).arg(list.size()).arg(m_FeatureAngle).arg(sizes.join(", ")));
  }
  // a shell's code set may still hold the base code of a split (it kept it); nothing else to do
}

// ---------------------------------------------------------------------------------------------------------------------
// the case's settings around the new codes (shared by the batch driver and the GUI)
// ---------------------------------------------------------------------------------------------------------------------

void SurfaceRepair::tickSurfaceCodes(const QList<int> &codes, bool also_listed)
{
  // "v2 max min growth quarter N (code state)* ..." -- a code not in the list is not meshed; N + 1 and the pair appended
  // after the last pair for every code which is not listed yet (v1 settings have no code list: nothing to do); with
  // also_listed a listed code whose state is 0 is switched on too (the repair remeshes every code of a shell: an
  // unticked one would keep its coarse rim next to a remeshed neighbour)
  GuiMainWindow *mw = GuiMainWindow::pointer();
  QString buffer = mw->getXmlSection("engrid/surface/settings").replace("\n", " ").simplified();
  QStringList tok = buffer.split(" ", Qt::SkipEmptyParts);
  if (tok.value(0) != "v2" || tok.size() <= 5) {
    return;
  }
  int n = tok[5].toInt();
  QMap<int, int> listed;   // code -> index of its state token
  for (int i = 0; i < n && 6 + 2*i + 1 < tok.size(); ++i) {
    listed.insert(tok[6 + 2*i].toInt(), 6 + 2*i + 1);
  }
  QStringList added, switched_on;
  QList<int> sorted = codes;
  std::sort(sorted.begin(), sorted.end());
  foreach (int code, sorted) {
    if (listed.contains(code)) {
      if (also_listed && tok[listed[code]] != "1") {
        tok[listed[code]] = "1";
        switched_on << QString::number(code);
      }
      continue;
    }
    tok.insert(6 + 2*n, "1");                      // two tokens, so the pair count stays the index arithmetic
    tok.insert(6 + 2*n, QString::number(code));
    ++n;
    listed.insert(code, 6 + 2*n - 1);
    added << QString::number(code);
  }
  if (!added.isEmpty() || !switched_on.isEmpty()) {
    tok[5] = QString::number(n);
    mw->setXmlSection("engrid/surface/settings", tok.join("\n"));
    if (!added.isEmpty()) {
      cout << "[repair] boundary code(s) " << qPrintable(added.join(", ")) << " ticked for the surface mesher" << endl;
    }
    if (!switched_on.isEmpty()) {
      cout << "[repair] boundary code(s) " << qPrintable(switched_on.join(", ")) << " were not ticked for the surface mesher: switched on (the repair remeshes every code of a shell)" << endl;
    }
  }
}

void SurfaceRepair::expandRules(const QMap<QString, QStringList> &split)
{
  if (split.isEmpty()) {
    return;
  }
  GuiMainWindow *mw = GuiMainWindow::pointer();
  QString text = mw->getXmlSection("engrid/surface/rules");
  QStringList out;
  int num_expanded = 0;
  foreach (QString rule, text.split(";", Qt::SkipEmptyParts)) {
    QString r = rule.trimmed();
    if (r.isEmpty()) {
      continue;
    }
    QStringList sides = r.split("=");
    if (sides.size() != 2) {
      out << r;
      continue;
    }
    QStringList tokens = sides[0].simplified().split(" ", Qt::SkipEmptyParts);
    QList<QStringList> variants;
    variants << QStringList();
    bool expanded = false;
    foreach (QString tok, tokens) {
      QList<QStringList> next;
      if (split.contains(tok)) {
        expanded = true;
        foreach (QStringList v, variants) {
          foreach (QString patch, split[tok]) {
            next << (QStringList(v) << patch);
          }
        }
      } else {
        foreach (QStringList v, variants) {
          next << (QStringList(v) << tok);
        }
      }
      variants = next;
    }
    foreach (QStringList v, variants) {
      out << v.join(" ") + " = " + sides[1].trimmed();
    }
    if (expanded) {
      ++num_expanded;
    }
  }
  if (num_expanded > 0) {
    mw->setXmlSection("engrid/surface/rules", out.join(";\n") + ";\n");
    cout << "[repair] " << num_expanded << " rule(s) naming a split code written per patch:" << endl;
    foreach (QString line, out) {
      cout << "         " << qPrintable(line) << ";" << endl;
    }
  }
}

void SurfaceRepair::inheritLayerStates(const QMap<QString, QStringList> &split)
{
  // the boundary layer's code list ("v2 N (code state)* ..."): every patch of a split code gets its base code's state
  // (the base keeps its code and stands in the list already; a code not listed has no layer, as the far field)
  GuiMainWindow *mw = GuiMainWindow::pointer();
  QMap<QString, int> code_of;
  foreach (int bc, mw->getAllBoundaryCodes()) {
    code_of[mw->getBC(bc).getName()] = bc;
  }
  QString buffer = mw->getXmlSection("engrid/blayer/settings").replace("\n", " ").simplified();
  QStringList tok = buffer.split(" ", Qt::SkipEmptyParts);
  if (tok.value(0) != "v2" || tok.size() <= 1) {
    return;
  }
  int n = tok[1].toInt();
  QMap<int, int> state;
  for (int i = 0; i < n && 2 + 2*i + 1 < tok.size(); ++i) {
    state[tok[2 + 2*i].toInt()] = tok[2 + 2*i + 1].toInt();
  }
  QStringList added;
  foreach (QString base, split.keys()) {
    // the base code is the one the first patch kept
    int base_code = code_of.value(split[base].value(0), -1);
    if (base_code < 0 || !state.contains(base_code)) {
      continue;
    }
    foreach (QString patch, split[base]) {
      int code = code_of.value(patch, -1);
      if (code < 0 || state.contains(code)) {
        continue;
      }
      tok.insert(2 + 2*n, QString::number(state[base_code]));
      tok.insert(2 + 2*n, QString::number(code));
      state[code] = state[base_code];
      ++n;
      added << QString("%1 %2").arg(patch).arg(state[code]);
    }
  }
  if (!added.isEmpty()) {
    tok[1] = QString::number(n);
    mw->setXmlSection("engrid/blayer/settings", tok.join("\n"));
    cout << "[repair] boundary layer states inherited by the patches: " << qPrintable(added.join(", ")) << endl;
  }
}

void SurfaceRepair::dropCodes(const QSet<int> &codes)
{
  GuiMainWindow *mw = GuiMainWindow::pointer();
  foreach (int code, codes) {
    QString buffer = mw->getXmlSection("engrid/surface/settings").replace("\n", " ").simplified();
    QStringList tok = buffer.split(" ", Qt::SkipEmptyParts);
    if (tok.value(0) == "v2" && tok.size() > 5) {
      int n = tok[5].toInt();
      for (int i = 0; i < n; ++i) {
        if (tok.value(6 + 2*i).toInt() == code) {
          tok.removeAt(6 + 2*i);
          tok.removeAt(6 + 2*i);
          tok[5] = QString::number(n - 1);
          break;
        }
      }
      mw->setXmlSection("engrid/surface/settings", tok.join("\n"));
    }
    QString lbuffer = mw->getXmlSection("engrid/blayer/settings").replace("\n", " ").simplified();
    QStringList ltok = lbuffer.split(" ", Qt::SkipEmptyParts);
    if (ltok.value(0) == "v2" && ltok.size() > 1) {
      int n = ltok[1].toInt();
      for (int i = 0; i < n; ++i) {
        if (ltok.value(2 + 2*i).toInt() == code) {
          ltok.removeAt(2 + 2*i);
          ltok.removeAt(2 + 2*i);
          ltok[1] = QString::number(n - 1);
          break;
        }
      }
      mw->setXmlSection("engrid/blayer/settings", ltok.join("\n"));
    }
  }
  mw->updateBoundaryCodes(true);
}

// ---------------------------------------------------------------------------------------------------------------------
// phase 1
// ---------------------------------------------------------------------------------------------------------------------

void SurfaceRepair::classify()
{
#ifndef ENGRID_USE_OPENVDB
  EG_ERR_RETURN("repair: this build of enGrid has no OpenVDB (ENGRID_USE_OPENVDB); the classification of the shells needs its level sets");
#else
  if (!m_Grid) {
    EG_BUG;
  }
  m_Record.clear();
  m_AnythingToDo = false;
  m_NewCodes.clear();
  m_BuriedCodes.clear();
  m_Pairs.clear();
  openvdb::initialize();
  RepairLevelSets *ls = new RepairLevelSets;
  m_Impl = ls;
  loadTriangles();
  ls->xform = openvdb::math::Transform::createLinearTransform(m_Voxel);
  buildShells();
  classifyPairs();
  uniteGroups();
  probeBuried();
  splitFeatures();
  //
  // the grid shows the classification between the phases: the union in place of its shells, the buried faces and
  // the patches under their codes (a case saved here is what the GUI will show before the assembly)
  //
  {
    QVector<vec3_t>   X;
    QVector<Triangle> T;
    QVector<int>      shell_of_tri;
    collectShells(X, T, shell_of_tri, false);
    compact(X, T);
    EG_VTKSP(vtkUnstructuredGrid, grid);
    buildGrid(X, T, grid);
    makeCopy(grid, m_Grid);
  }
  GuiMainWindow::pointer()->updateBoundaryCodes(true);
#endif
}

// ---------------------------------------------------------------------------------------------------------------------
// phase 2: the assembly
// ---------------------------------------------------------------------------------------------------------------------

void SurfaceRepair::collectShells(QVector<vec3_t> &x, QVector<Triangle> &tris, QVector<int> &shell_of_tri, bool remesh)
{
  GuiMainWindow *mw = GuiMainWindow::pointer();
  x.clear();
  tris.clear();
  shell_of_tri.clear();
  for (int s = 0; s < m_Shells.size(); ++s) {
    const Shell &shell = m_Shells[s];
    if (!shell.alive) continue;
    // the shell as its own node set
    QVector<vec3_t> xs;
    QVector<Triangle> ts;
    QHash<vtkIdType, vtkIdType> local;
    foreach (int t, shell.tris) {
      Triangle tri = m_Tris[t];
      for (int j = 0; j < 3; ++j) {
        auto it = local.find(tri.node[j]);
        if (it == local.end()) {
          it = local.insert(tri.node[j], xs.size());
          xs.append(m_X[tri.node[j]]);
        }
        tri.node[j] = it.value();
      }
      ts.append(tri);
    }
    QStringList names;
    foreach (int c, shell.codes) names << m_Names.value(c);
    names.sort();
    int num_input = ts.size();
    if (remesh && shell.remesh && m_Remesh) {
      EG_VTKSP(vtkUnstructuredGrid, grid);
      buildGrid(xs, ts, grid);
      makeCopy(grid, mw->getGrid());
      mw->updateBoundaryCodes(true);
      mw->resetCadInterfaces();
      mw->storeCadInterfaces(true);
      m_Remesh(QString("shell %1 {%2}").arg(s).arg(names.join(", ")));
      readGrid(mw->getGrid(), xs, ts);
      recordLine(QString("shell %1 {%2}: %3 faces remeshed to %4 triangles").arg(s).arg(names.join(", ")).arg(num_input).arg(ts.size()));
    } else if (remesh) {
      recordLine(QString("shell %1 {%2}: %3 triangles taken as they are").arg(s).arg(names.join(", ")).arg(num_input));
    }
    vtkIdType offset = x.size();
    x += xs;
    foreach (Triangle tri, ts) {
      for (int j = 0; j < 3; ++j) tri.node[j] += offset;
      tris.append(tri);
      shell_of_tri.append(s);
    }
  }
}

void SurfaceRepair::boundaryLoops(const QVector<Triangle> &tris, QList<QVector<vtkIdType> > &loops) const
{
  loops.clear();
  QHash<edge_t, int>    count;
  QHash<edge_t, edge_t> directed;
  foreach (const Triangle &t, tris) {
    for (int j = 0; j < 3; ++j) {
      vtkIdType a = t.node[j], b = t.node[(j + 1) % 3];
      edge_t key = edgeKey(a, b);
      count[key] += 1;
      directed[key] = edge_t(a, b);
    }
  }
  QHash<vtkIdType, vtkIdType> next;
  for (auto i = count.begin(); i != count.end(); ++i) {
    if (i.value() == 1) {
      edge_t d = directed[i.key()];
      if (next.contains(d.first)) {
        EG_ERR_RETURN("repair: a pinched rim (two open edges leave node " + QString::number(d.first) + ")");
      }
      next[d.first] = d.second;
    } else if (i.value() > 2) {
      EG_ERR_RETURN("repair: a non-manifold edge after the assembly (" + QString::number(i.value()) + " faces on the edge " + QString::number(i.key().first) + "-" + QString::number(i.key().second) + ")");
    }
  }
  QSet<vtkIdType> used;
  for (auto i = next.begin(); i != next.end(); ++i) {
    vtkIdType start = i.key();
    if (used.contains(start)) continue;
    QVector<vtkIdType> chain;
    vtkIdType n = start;
    while (!used.contains(n)) {
      chain.append(n);
      used.insert(n);
      n = next[n];
    }
    if (n != start) {
      EG_ERR_RETURN("repair: an open rim chain which does not close");
    }
    // the hash order of the open edges is not the same from run to run: every loop starts at its smallest node
    int i_min = 0;
    for (int i = 1; i < chain.size(); ++i) {
      if (chain[i] < chain[i_min]) i_min = i;
    }
    QVector<vtkIdType> rotated;
    for (int i = 0; i < chain.size(); ++i) rotated.append(chain[(i_min + i) % chain.size()]);
    loops.append(rotated);
  }
  std::sort(loops.begin(), loops.end(), [](const QVector<vtkIdType> &a, const QVector<vtkIdType> &b) { return a[0] < b[0]; });
}

static double closestOnSegment(const vec3_t &p, const vec3_t &s0, const vec3_t &s1, double &t, vec3_t &foot)
{
  vec3_t d = s1 - s0;
  double L2 = d*d;
  t = (L2 > 0) ? std::max(0.0, std::min(1.0, ((p - s0)*d)/L2)) : 0.0;
  foot = s0 + t*d;
  return (foot - p).abs();
}

void SurfaceRepair::stitchRims(QVector<vec3_t> &X, QVector<Triangle> &T, const QVector<int> &component_of_node)
{
  double pair_tol = 3*m_Voxel;
  double fuse_f   = 0.3;
  QList<QVector<vtkIdType> > loops;
  boundaryLoops(T, loops);
  if (loops.isEmpty()) {
    recordLine("no open rim after the buried faces were removed; nothing to stitch");
    return;
  }
  QStringList loop_text;
  for (int l = 0; l < loops.size(); ++l) {
    vec3_t c(0, 0, 0);
    foreach (vtkIdType n, loops[l]) c += X[n];
    c *= 1.0/loops[l].size();
    loop_text << QString("%1 nodes (shell %2, centre %3, %4, %5)").arg(loops[l].size()).arg(component_of_node[loops[l][0]]).arg(c[0]).arg(c[1]).arg(c[2]);
  }
  recordLine(QString("%1 open rim(s): %2").arg(loops.size()).arg(loop_text.join("; ")));
  // bounding boxes of the loops
  QVector<vec3_t> l_min(loops.size(), vec3_t(1e99, 1e99, 1e99)), l_max(loops.size(), vec3_t(-1e99, -1e99, -1e99));
  for (int l = 0; l < loops.size(); ++l) {
    foreach (vtkIdType n, loops[l]) {
      for (int d = 0; d < 3; ++d) {
        l_min[l][d] = std::min(l_min[l][d], X[n][d]);
        l_max[l][d] = std::max(l_max[l][d], X[n][d]);
      }
    }
  }
  auto maxDistance = [&](const QVector<vtkIdType> &A, const QVector<vtkIdType> &B, double &mean) {
    // the largest distance of B's nodes to A's polyline
    double d_max = 0, d_sum = 0;
    foreach (vtkIdType nb, B) {
      double best = 1e99;
      for (int i = 0; i < A.size(); ++i) {
        double t;
        vec3_t foot;
        best = std::min(best, closestOnSegment(X[nb], X[A[i]], X[A[(i + 1) % A.size()]], t, foot));
      }
      d_max = std::max(d_max, best);
      d_sum += best;
    }
    mean = d_sum/B.size();
    return d_max;
  };
  struct RimPair { int i, j; double d_max, d_mean; };
  QList<RimPair> pairs;
  QVector<int> pair_count(loops.size(), 0);
  for (int i = 0; i < loops.size(); ++i) {
    for (int j = i + 1; j < loops.size(); ++j) {
      if (component_of_node[loops[i][0]] == component_of_node[loops[j][0]]) continue;
      bool apart = false;
      for (int d = 0; d < 3; ++d) {
        if (l_max[i][d] + pair_tol < l_min[j][d] || l_max[j][d] + pair_tol < l_min[i][d]) apart = true;
      }
      if (apart) continue;
      double mean;
      double d_max = maxDistance(loops[i], loops[j], mean);
      if (d_max < pair_tol) {
        RimPair p = { i, j, d_max, mean };
        pairs.append(p);
        ++pair_count[i];
        ++pair_count[j];
      }
    }
  }
  QStringList pair_text;
  foreach (const RimPair &p, pairs) {
    pair_text << QString("rim %1 (%2) - rim %3 (%4): max %5, mean %6").arg(p.i).arg(loops[p.i].size()).arg(p.j).arg(loops[p.j].size()).arg(p.d_max).arg(p.d_mean);
  }
  recordLine(QString("%1 rim pair(s) within %2 (3 voxels): %3").arg(pairs.size()).arg(pair_tol).arg(pair_text.join("; ")));
  for (int l = 0; l < loops.size(); ++l) {
    if (pair_count[l] > 1) {
      EG_ERR_RETURN("repair: rim " + QString::number(l) + " pairs with " + QString::number(pair_count[l]) + " other rims (three shapes meeting at one joint are not handled)");
    }
  }
  int fused_total = 0, ins_a = 0, ins_b = 0, warnings = 0;
  foreach (const RimPair &p, pairs) {
    QVector<vtkIdType> A = loops[p.i], B = loops[p.j];
    if (B.size() > A.size() || (B.size() == A.size() && B[0] < A[0])) std::swap(A, B);   // the richer rim is the target polyline
    int nA = A.size();
    QVector<double> seg_len(nA), sA(nA);
    double L = 0;
    for (int i = 0; i < nA; ++i) {
      seg_len[i] = (X[A[(i + 1) % nA]] - X[A[i]]).abs();
      sA[i] = L;
      L += seg_len[i];
    }
    int nB = B.size();
    QVector<int>    k(nB);
    QVector<double> t(nB), sB(nB);
    QVector<vec3_t> foot(nB);
    for (int bi = 0; bi < nB; ++bi) {
      double best = 1e99;
      for (int i = 0; i < nA; ++i) {
        double ti;
        vec3_t fi;
        double d = closestOnSegment(X[B[bi]], X[A[i]], X[A[(i + 1) % nA]], ti, fi);
        if (d < best) { best = d; k[bi] = i; t[bi] = ti; foot[bi] = fi; }
      }
      sB[bi] = fmod(sA[k[bi]] + t[bi]*seg_len[k[bi]], L);
    }
    // fuse: a B node onto the nearer end of its segment when closer than fuse_f x the segment, one B node per A node
    QHash<vtkIdType, vtkIdType> taken;   // A node -> B node
    QHash<vtkIdType, vtkIdType> rep;     // B node -> A node
    for (int bi = 0; bi < nB; ++bi) {
      double d0 = t[bi]*seg_len[k[bi]];
      double d1 = seg_len[k[bi]] - d0;
      double dist   = std::min(d0, d1);
      vtkIdType anode = (d0 <= d1) ? A[k[bi]] : A[(k[bi] + 1) % nA];
      if (dist < fuse_f*seg_len[k[bi]] && !taken.contains(anode)) {
        taken[anode] = B[bi];
        rep[B[bi]]   = anode;
      }
    }
    for (int bi = 0; bi < nB; ++bi) {
      if (!rep.contains(B[bi])) X[B[bi]] = foot[bi];
    }
    fused_total += rep.size();
    if (!rep.isEmpty()) {
      for (int m = 0; m < T.size(); ++m) {
        for (int j = 0; j < 3; ++j) {
          T[m].node[j] = rep.value(T[m].node[j], T[m].node[j]);
        }
      }
    }
    QHash<vtkIdType, double> s_of;
    for (int i = 0; i < nA; ++i) s_of[A[i]] = sA[i];
    for (int bi = 0; bi < nB; ++bi) {
      if (!rep.contains(B[bi])) s_of[B[bi]] = sB[bi];
    }
    // directed edge -> triangle
    QHash<edge_t, int> edge_tri;
    auto setEdges = [&](int m) {
      for (int j = 0; j < 3; ++j) edge_tri[edge_t(T[m].node[j], T[m].node[(j + 1) % 3])] = m;
    };
    for (int m = 0; m < T.size(); ++m) setEdges(m);
    auto fan = [&](vtkIdType a, vtkIdType b, const QVector<vtkIdType> &pts) {
      // the triangle on the directed edge a -> b is split by the nodes pts (ordered from a to b)
      auto it = edge_tri.find(edge_t(a, b));
      if (it == edge_tri.end()) {
        EG_ERR_RETURN("repair: no triangle on the rim edge " + QString::number(a) + " -> " + QString::number(b));
      }
      int m = it.value();
      vtkIdType opp = -1;
      for (int j = 0; j < 3; ++j) {
        if (T[m].node[j] != a && T[m].node[j] != b) opp = T[m].node[j];
      }
      QVector<vtkIdType> seq;
      seq.append(a);
      seq += pts;
      seq.append(b);
      int code = T[m].code;
      edge_tri.remove(edge_t(a, b));
      T[m].node[0] = seq[0]; T[m].node[1] = seq[1]; T[m].node[2] = opp;
      setEdges(m);
      for (int q = 1; q + 1 < seq.size(); ++q) {
        Triangle tri;
        tri.node[0] = seq[q]; tri.node[1] = seq[q + 1]; tri.node[2] = opp;
        tri.code = code;
        T.append(tri);
        setEdges(T.size() - 1);
      }
    };
    // the unfused B nodes into A's rim edges
    QMap<int, QList<QPair<double, vtkIdType> > > ins;
    for (int bi = 0; bi < nB; ++bi) {
      if (rep.contains(B[bi])) continue;
      ins[k[bi]].append(QPair<double, vtkIdType>(t[bi], B[bi]));
    }
    foreach (int ai, ins.keys()) {
      QList<QPair<double, vtkIdType> > lst = ins[ai];
      std::sort(lst.begin(), lst.end());
      QVector<vtkIdType> pts;
      for (int q = 0; q < lst.size(); ++q) pts.append(lst[q].second);
      fan(A[ai], A[(ai + 1) % nA], pts);
      ins_a += pts.size();
    }
    // the unfused A nodes into B's rim edges (B's edges after the fusion, each covering an arc of s)
    QVector<vtkIdType> Bn;
    for (int bi = 0; bi < nB; ++bi) {
      vtkIdType v = rep.value(B[bi], B[bi]);
      if (Bn.isEmpty() || Bn.last() != v) Bn.append(v);
    }
    while (Bn.size() > 1 && Bn.first() == Bn.last()) Bn.removeLast();
    QVector<vtkIdType> free_A;
    for (int i = 0; i < nA; ++i) {
      if (!taken.contains(A[i])) free_A.append(A[i]);
    }
    int assigned = 0;
    for (int q = 0; q < Bn.size(); ++q) {
      vtkIdType a = Bn[q], b = Bn[(q + 1) % Bn.size()];
      if (a == b) continue;
      double s0 = s_of[a], s1 = s_of[b];
      double arc = fmod(s1 - s0 + L, L);
      bool reverse = false;
      if (arc > 0.5*L) {
        std::swap(s0, s1);
        arc = L - arc;
        reverse = true;
      }
      QList<QPair<double, vtkIdType> > inside;
      foreach (vtkIdType v, free_A) {
        double rel = fmod(s_of[v] - s0 + L, L);
        if (rel > 0 && rel < arc) inside.append(QPair<double, vtkIdType>(rel, v));
      }
      if (inside.isEmpty()) continue;
      std::sort(inside.begin(), inside.end());
      QVector<vtkIdType> pts;
      for (int r = 0; r < inside.size(); ++r) pts.append(inside[r].second);
      if (reverse) std::reverse(pts.begin(), pts.end());
      if (edge_tri.contains(edge_t(a, b))) {
        fan(a, b, pts);
      } else {
        QVector<vtkIdType> rpts = pts;
        std::reverse(rpts.begin(), rpts.end());
        fan(b, a, rpts);
      }
      assigned += pts.size();
      ins_b += pts.size();
    }
    if (assigned != free_A.size()) {
      recordLine(QString("WARNING: %1 free node(s) of the target rim not inserted on rim pair %2-%3").arg(free_A.size() - assigned).arg(p.i).arg(p.j));
      ++warnings;
    }
  }
  // degenerate triangles (two equal ids after the fusion)
  int num_degenerate = 0;
  {
    QVector<Triangle> kept;
    kept.reserve(T.size());
    foreach (const Triangle &t, T) {
      if (t.node[0] == t.node[1] || t.node[1] == t.node[2] || t.node[2] == t.node[0]) {
        ++num_degenerate;
      } else {
        kept.append(t);
      }
    }
    T = kept;
  }
  recordLine(QString("stitch: %1 nodes fused, %2 nodes inserted into the target rims and %3 into the other rims, %4 degenerate triangle(s) removed%5")
             .arg(fused_total).arg(ins_a).arg(ins_b).arg(num_degenerate).arg(warnings ? QString(", %1 warning(s)").arg(warnings) : QString("")));
}

int SurfaceRepair::repairFlatTriangles(QVector<vec3_t> &X, QVector<Triangle> &T)
{
  // A flat triangle (apex on its longest edge, a T-junction the remesh left at a code boundary) is dropped; the hole
  // is a loop of collinear nodes, zipped like two rims: every node is inserted into the opposite chain's edge.
  int num_dropped_total = 0;
  for (int pass = 0; pass < 5; ++pass) {
    QSet<vtkIdType> flat_nodes;
    QVector<Triangle> kept;
    int num_flat = 0;
    foreach (const Triangle &t, T) {
      vec3_t a = X[t.node[0]], b = X[t.node[1]], c = X[t.node[2]];
      double e_max = std::max((b - a).abs(), std::max((c - b).abs(), (a - c).abs()));
      vec3_t u = b - a, v = c - a;
      double height = (e_max > 0) ? (u.cross(v)).abs()/e_max : 0;
      if (height < 1e-6*e_max) {
        ++num_flat;
        for (int j = 0; j < 3; ++j) flat_nodes.insert(t.node[j]);
      } else {
        kept.append(t);
      }
    }
    if (num_flat == 0) break;
    T = kept;
    num_dropped_total += num_flat;
    QList<QVector<vtkIdType> > loops;
    boundaryLoops(T, loops);
    int num_zipped = 0, num_fused = 0;
    foreach (QVector<vtkIdType> loop, loops) {
      bool touches = false;
      foreach (vtkIdType n, loop) {
        if (flat_nodes.contains(n)) touches = true;
      }
      if (!touches) continue;
      // collinear? the line through the two nodes farthest apart
      int i0 = 0, i1 = 0;
      double far = -1;
      for (int i = 0; i < loop.size(); ++i) {
        for (int j = i + 1; j < loop.size(); ++j) {
          double d = (X[loop[i]] - X[loop[j]]).abs();
          if (d > far) { far = d; i0 = i; i1 = j; }
        }
      }
      if (far <= 0) continue;
      vec3_t x0 = X[loop[i0]];
      vec3_t dir = X[loop[i1]] - x0;
      dir.normalise();
      double off_max = 0;
      QHash<vtkIdType, double> par;
      foreach (vtkIdType n, loop) {
        vec3_t q = X[n] - x0;
        double s = q*dir;
        par[n] = s;
        off_max = std::max(off_max, (q - s*dir).abs());
      }
      if (off_max > 1e-6*far) {
        recordLine(QString("WARNING: a hole of %1 nodes after the flat-triangle removal is not collinear (off-line %2); left open").arg(loop.size()).arg(off_max));
        continue;
      }
      // the two chains from the first node to the last
      int qa = i0, qb = i1;
      if (par[loop[qa]] > par[loop[qb]]) std::swap(qa, qb);
      int n = loop.size();
      QVector<vtkIdType> chainA, chainB;
      for (int i = 0; i <= (qb - qa + n) % n; ++i) chainA.append(loop[(qa + i) % n]);
      for (int i = 0; i <= (qa - qb + n) % n; ++i) chainB.append(loop[(qb + i) % n]);
      QVector<double> gaps;
      for (int i = 0; i < n; ++i) gaps.append(fabs(par[loop[i]] - par[loop[(i + 1) % n]]));
      std::sort(gaps.begin(), gaps.end());
      double spacing = gaps[gaps.size()/2];
      // fuse nodes of the two chains closer than 0.3 of the spacing
      QHash<vtkIdType, vtkIdType> rep;
      QSet<vtkIdType> taken;
      auto fuseChain = [&](const QVector<vtkIdType> &from, const QVector<vtkIdType> &to) {
        for (int i = 1; i + 1 < from.size(); ++i) {
          vtkIdType v = from[i];
          if (rep.contains(v) || taken.contains(v)) continue;
          double best = 1e99;
          vtkIdType w_best = -1;
          for (int j = 1; j + 1 < to.size(); ++j) {
            vtkIdType w = to[j];
            if (rep.contains(w) || taken.contains(w) || w == v) continue;
            double d = fabs(par[v] - par[w]);
            if (d < best) { best = d; w_best = w; }
          }
          if (w_best >= 0 && best < 0.3*spacing) {
            rep[v] = w_best;
            taken.insert(w_best);
          }
        }
      };
      fuseChain(chainA, chainB);
      fuseChain(chainB, chainA);
      if (!rep.isEmpty()) {
        for (int m = 0; m < T.size(); ++m) {
          for (int j = 0; j < 3; ++j) T[m].node[j] = rep.value(T[m].node[j], T[m].node[j]);
        }
        QVector<Triangle> k2;
        foreach (const Triangle &t, T) {
          if (t.node[0] != t.node[1] && t.node[1] != t.node[2] && t.node[2] != t.node[0]) k2.append(t);
        }
        T = k2;
        QVector<vtkIdType> l2;
        foreach (vtkIdType v, loop) {
          if (rep.contains(v)) continue;
          if (l2.isEmpty() || l2.last() != v) l2.append(v);
        }
        while (l2.size() > 1 && l2.first() == l2.last()) l2.removeLast();
        loop = l2;
        num_fused += rep.size();
      }
      QHash<edge_t, int> edge_tri;
      for (int m = 0; m < T.size(); ++m) {
        for (int j = 0; j < 3; ++j) edge_tri[edge_t(T[m].node[j], T[m].node[(j + 1) % 3])] = m;
      }
      for (int q = 0; q < loop.size(); ++q) {
        vtkIdType a = loop[q], b = loop[(q + 1) % loop.size()];
        double lo = std::min(par[a], par[b]), hi = std::max(par[a], par[b]);
        QList<QPair<double, vtkIdType> > between;
        foreach (vtkIdType v, loop) {
          if (v != a && v != b && par[v] > lo && par[v] < hi) between.append(QPair<double, vtkIdType>(par[v], v));
        }
        if (between.isEmpty()) continue;
        std::sort(between.begin(), between.end());
        QVector<vtkIdType> pts;
        for (int r = 0; r < between.size(); ++r) pts.append(between[r].second);
        if (par[a] > par[b]) std::reverse(pts.begin(), pts.end());
        auto it = edge_tri.find(edge_t(a, b));
        if (it == edge_tri.end()) {
          recordLine(QString("WARNING: zip: no triangle on the edge %1 -> %2 of a collinear hole; left open").arg(a).arg(b));
          continue;
        }
        int m = it.value();
        vtkIdType opp = -1;
        for (int j = 0; j < 3; ++j) {
          if (T[m].node[j] != a && T[m].node[j] != b) opp = T[m].node[j];
        }
        QVector<vtkIdType> seq;
        seq.append(a);
        seq += pts;
        seq.append(b);
        int code = T[m].code;
        edge_tri.remove(edge_t(a, b));
        T[m].node[0] = seq[0]; T[m].node[1] = seq[1]; T[m].node[2] = opp;
        for (int j = 0; j < 3; ++j) edge_tri[edge_t(T[m].node[j], T[m].node[(j + 1) % 3])] = m;
        for (int r = 1; r + 1 < seq.size(); ++r) {
          Triangle tri;
          tri.node[0] = seq[r]; tri.node[1] = seq[r + 1]; tri.node[2] = opp;
          tri.code = code;
          T.append(tri);
          for (int j = 0; j < 3; ++j) edge_tri[edge_t(tri.node[j], tri.node[(j + 1) % 3])] = T.size() - 1;
        }
      }
      ++num_zipped;
    }
    recordLine(QString("flat triangles: %1 dropped, %2 collinear hole(s) zipped, %3 node(s) fused").arg(num_flat).arg(num_zipped).arg(num_fused));
  }
  return num_dropped_total;
}

void SurfaceRepair::compact(QVector<vec3_t> &X, QVector<Triangle> &T) const
{
  QVector<vtkIdType> remap(X.size(), -1);
  QVector<vec3_t> xs;
  foreach (const Triangle &t, T) {
    for (int j = 0; j < 3; ++j) {
      if (remap[t.node[j]] < 0) {
        remap[t.node[j]] = xs.size();
        xs.append(X[t.node[j]]);
      }
    }
  }
  for (int m = 0; m < T.size(); ++m) {
    for (int j = 0; j < 3; ++j) T[m].node[j] = remap[T[m].node[j]];
  }
  X = xs;
}

void SurfaceRepair::assemble()
{
  GuiMainWindow *mw = GuiMainWindow::pointer();
  // the per-shell remesh loads every shell into the main window's grid in turn; a refusal on the way must not
  // leave the last shell there as "the result" (the GUI showed the fairing alone, 2026-11-13) -- the classified
  // state comes back and the error goes on
  EG_VTKSP(vtkUnstructuredGrid, classified);
  makeCopy(mw->getGrid(), classified);
  try {
    assembleShells();
  } catch (...) {
    makeCopy(classified, mw->getGrid());   // m_Grid, if it is another grid, is only written at the very end
    mw->updateBoundaryCodes(true);
    mw->resetCadInterfaces();
    cout << "[repair] the assembly failed: the classified state is back in the grid (" << mw->getGrid()->GetNumberOfCells() << " faces)" << endl;
#ifdef ENGRID_USE_OPENVDB
    delete static_cast<RepairLevelSets*>(m_Impl);
    m_Impl = NULL;
#endif
    throw;
  }
}

void SurfaceRepair::assembleShells()
{
  GuiMainWindow *mw = GuiMainWindow::pointer();
  QElapsedTimer timer;
  timer.start();
  QVector<vec3_t>   X;
  QVector<Triangle> T;
  QVector<int>      shell_of_tri;
  collectShells(X, T, shell_of_tri, true);
  QVector<int> component_of_node(X.size(), -1);
  for (int m = 0; m < T.size(); ++m) {
    for (int j = 0; j < 3; ++j) component_of_node[T[m].node[j]] = shell_of_tri[m];
  }
  int num_before = T.size();
  {
    QVector<Triangle> kept;
    kept.reserve(T.size());
    foreach (const Triangle &t, T) {
      if (!m_BuriedCodes.contains(t.code)) kept.append(t);
    }
    T = kept;
  }
  recordLine(QString("%1 of %2 triangles buried and removed").arg(num_before - T.size()).arg(num_before));
  if (num_before - T.size() > 0) {
    stitchRims(X, T, component_of_node);
  }
  int num_flat = repairFlatTriangles(X, T);
  compact(X, T);
  QList<QVector<vtkIdType> > loops;
  boundaryLoops(T, loops);
  EG_VTKSP(vtkUnstructuredGrid, grid);
  buildGrid(X, T, grid);
  makeCopy(grid, m_Grid);
  if (m_Grid != mw->getGrid()) {
    makeCopy(grid, mw->getGrid());
  }
  mw->updateBoundaryCodes(true);
  mw->resetCadInterfaces();
  recordLine(QString("result: %1 nodes, %2 triangles, %3 open rim(s)%4, assembled in %5 s").arg(X.size()).arg(T.size()).arg(loops.size())
             .arg(num_flat ? QString(" (%1 flat triangles repaired)").arg(num_flat) : QString("")).arg(timer.elapsed()/1000.0));
#ifdef ENGRID_USE_OPENVDB
  delete static_cast<RepairLevelSets*>(m_Impl);
  m_Impl = NULL;
#endif
}
