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

#include "surfacehealthreport.h"
#include "geometrytools.h"

#include <QHash>
#include <algorithm>

SurfaceHealthReport::SurfaceHealthReport()
{
  m_RelativeTolerance = 1e-3;
  m_SmallestEdge      = 0;
  m_TotalArea         = 0;
  m_NumNonManifoldOffDup = 0;
  m_NumNodes          = 0;
  m_NumFaces          = 0;
  m_NumStrayNodes     = 0;
  m_NumOpenEdges      = 0;
  m_NumNonManifoldEdges = 0;
  m_NumInconsistentEdges = 0;
  m_OuterShell        = -1;
  m_XMin = vec3_t(0, 0, 0);
  m_XMax = vec3_t(0, 0, 0);
}

QString SurfaceHealthReport::partName(int code) const
{
  if (m_Names.contains(code) && !m_Names[code].isEmpty()) {
    return m_Names[code];
  }
  return QString("code %1").arg(code);
}

QString SurfaceHealthReport::partList(const QSet<int> &codes) const
{
  QList<int> sorted = codes.values();
  std::sort(sorted.begin(), sorted.end());
  QStringList names;
  foreach (int code, sorted) {
    names << partName(code);
  }
  return names.join(", ");
}

QString SurfaceHealthReport::boxText(vec3_t x1, vec3_t x2) const
{
  return QString("(%1, %2, %3) .. (%4, %5, %6)").arg(x1[0]).arg(x1[1]).arg(x1[2]).arg(x2[0]).arg(x2[1]).arg(x2[2]);
}

bool SurfaceHealthReport::insideShell(vec3_t x, const Shell &shell, vtkUnstructuredGrid *grid) const
{
  // ray parity along +x against the shell's triangles (quads and polygons as fans); a point on the surface
  // or a ray through an edge is not what this is used for -- the callers test nodes of OTHER shells
  if (x[0] > shell.x_max[0] || x[1] < shell.x_min[1] || x[1] > shell.x_max[1] || x[2] < shell.x_min[2] || x[2] > shell.x_max[2]) {
    return false;
  }
  int crossings = 0;
  foreach (vtkIdType id_face, shell.faces) {
    EG_GET_CELL(id_face, grid);
    vec3_t x0;
    grid->GetPoint(pts[0], x0.data());
    for (int i = 1; i < num_pts - 1; ++i) {
      vec3_t x1, x2;
      grid->GetPoint(pts[i],     x1.data());
      grid->GetPoint(pts[i + 1], x2.data());
      // the triangle's projection onto the y-z plane must contain the point
      double d1 = (x1[1] - x0[1])*(x[2] - x0[2]) - (x1[2] - x0[2])*(x[1] - x0[1]);
      double d2 = (x2[1] - x1[1])*(x[2] - x1[2]) - (x2[2] - x1[2])*(x[1] - x1[1]);
      double d3 = (x0[1] - x2[1])*(x[2] - x2[2]) - (x0[2] - x2[2])*(x[1] - x2[1]);
      bool has_neg = (d1 < 0) || (d2 < 0) || (d3 < 0);
      bool has_pos = (d1 > 0) || (d2 > 0) || (d3 > 0);
      if (has_neg && has_pos) {
        continue;
      }
      // x of the plane at (y, z)
      vec3_t e1 = x1 - x0;
      vec3_t e2 = x2 - x0;
      vec3_t n = e1.cross(e2);
      if (fabs(n[0]) < 1e-300) {
        continue;
      }
      double x_hit = x0[0] - (n[1]*(x[1] - x0[1]) + n[2]*(x[2] - x0[2]))/n[0];
      if (x_hit > x[0]) {
        ++crossings;
      }
    }
  }
  return (crossings % 2) == 1;
}

int SurfaceHealthReport::numClosedShells() const
{
  int n = 0;
  foreach (const Shell &shell, m_Shells) {
    if (shell.closed()) {
      ++n;
    }
  }
  return n;
}

void SurfaceHealthReport::run(vtkUnstructuredGrid *grid, const QMap<int, QString> &names)
{
  m_Names = names;
  m_Fatal.clear();
  m_Warnings.clear();
  m_Collapsed.clear();
  m_Flat.clear();
  m_TJunctions.clear();
  m_DuplicateSame.clear();
  m_DuplicateOpposite.clear();
  m_Shells.clear();
  m_InnerOutward.clear();
  m_Overlaps.clear();
  m_EdgeHistogram.clear();
  m_OpenEdgesPerCode.clear();
  m_NonManifoldEdgesPerCode.clear();
  m_OuterShell = -1;

  typedef QPair<vtkIdType, vtkIdType> edge_t;
  EG_VTKDCC(vtkIntArray, cell_code, grid, "cell_code");

  QVector<vtkIdType> faces;
  getAllSurfaceCells(faces, grid);
  m_NumFaces = faces.size();
  m_NumNodes = grid->GetNumberOfPoints();

  //
  // stray nodes, bounding box, smallest edge
  //
  QVector<bool> used(grid->GetNumberOfPoints(), false);
  m_SmallestEdge = 1e99;
  bool first = true;
  foreach (vtkIdType id_face, faces) {
    EG_GET_CELL(id_face, grid);
    for (int i = 0; i < num_pts; ++i) {
      used[pts[i]] = true;
      vec3_t x1, x2;
      grid->GetPoint(pts[i], x1.data());
      grid->GetPoint(pts[(i + 1) % num_pts], x2.data());
      double l = (x1 - x2).abs();
      if (l > 0) {
        m_SmallestEdge = min(m_SmallestEdge, l);
      }
      if (first) {
        m_XMin = x1;
        m_XMax = x1;
        first = false;
      }
      for (int k = 0; k < 3; ++k) {
        m_XMin[k] = min(m_XMin[k], x1[k]);
        m_XMax[k] = max(m_XMax[k], x1[k]);
      }
    }
  }
  if (m_SmallestEdge > 1e98) {
    m_SmallestEdge = 0;
  }
  m_NumStrayNodes = 0;
  for (vtkIdType id_node = 0; id_node < grid->GetNumberOfPoints(); ++id_node) {
    if (!used[id_node]) {
      ++m_NumStrayNodes;
    }
  }
  double tolerance = m_RelativeTolerance*m_SmallestEdge;

  //
  // edges: faces per edge
  //
  QHash<edge_t, QVector<vtkIdType> > edge_faces;
  QHash<edge_t, int>                 edge_forward;   // faces traversing the edge from the smaller to the larger node id
  edge_faces.reserve(3*faces.size());
  foreach (vtkIdType id_face, faces) {
    EG_GET_CELL(id_face, grid);
    for (int i = 0; i < num_pts; ++i) {
      vtkIdType n1 = pts[i];
      vtkIdType n2 = pts[(i + 1) % num_pts];
      if (n1 == n2) {
        continue;   // a collapsed edge is counted with the face below
      }
      edge_t edge(min(n1, n2), max(n1, n2));
      edge_faces[edge].append(id_face);
      if (n1 < n2) {
        edge_forward[edge] = edge_forward.value(edge, 0) + 1;
      }
    }
  }
  m_NumOpenEdges = 0;
  m_NumNonManifoldEdges = 0;
  m_NumInconsistentEdges = 0;
  for (auto i = edge_faces.begin(); i != edge_faces.end(); ++i) {
    int n = i.value().size();
    if (n == 2 && edge_forward.value(i.key(), 0) != 1) {
      ++m_NumInconsistentEdges;   // both faces run the edge the same way: one of them is wound against the other
    }
    m_EdgeHistogram[n] = m_EdgeHistogram.value(n, 0) + 1;
    if (n == 1) {
      ++m_NumOpenEdges;
      int code = cell_code->GetValue(i.value()[0]);
      m_OpenEdgesPerCode[code] = m_OpenEdgesPerCode.value(code, 0) + 1;
    } else if (n > 2) {
      ++m_NumNonManifoldEdges;
      foreach (vtkIdType id_face, i.value()) {
        int code = cell_code->GetValue(id_face);
        m_NonManifoldEdgesPerCode[code] = m_NonManifoldEdgesPerCode.value(code, 0) + 1;
      }
    }
  }

  //
  // faces without area; T-junctions; duplicates
  //
  QHash<QVector<vtkIdType>, QVector<vtkIdType> > same_nodes;   // sorted node set -> faces
  m_TotalArea = 0;
  foreach (vtkIdType id_face, faces) {
    EG_GET_CELL(id_face, grid);
    bool collapsed = false;
    for (int i = 0; i < num_pts; ++i) {
      for (int j = i + 1; j < num_pts; ++j) {
        if (pts[i] == pts[j]) {
          collapsed = true;
        }
      }
    }
    if (collapsed) {
      m_Collapsed.append(id_face);
      continue;
    }
    QVector<vtkIdType> key(num_pts);
    for (int i = 0; i < num_pts; ++i) {
      key[i] = pts[i];
    }
    std::sort(key.begin(), key.end());
    same_nodes[key].append(id_face);

    QVector<vec3_t> x(num_pts);
    for (int i = 0; i < num_pts; ++i) {
      grid->GetPoint(pts[i], x[i].data());
    }
    double area = 0;
    for (int i = 1; i < num_pts - 1; ++i) {
      vec3_t e1 = x[i] - x[0];
      vec3_t e2 = x[i + 1] - x[0];
      area += 0.5*(e1.cross(e2)).abs();
    }
    double longest = 0;
    int i_longest = 0;
    for (int i = 0; i < num_pts; ++i) {
      double l = (x[(i + 1) % num_pts] - x[i]).abs();
      if (l > longest) {
        longest = l;
        i_longest = i;
      }
    }
    m_TotalArea += area;
    double height = (longest > 0) ? 2*area/longest : 0;
    if (height < tolerance) {
      m_Flat.append(id_face);
      if (num_pts == 3) {
        // the apex (the corner off the longest edge) lies between the edge's ends: a T-junction, not a needle
        vec3_t a = x[i_longest];
        vec3_t b = x[(i_longest + 1) % 3];
        vec3_t c = x[(i_longest + 2) % 3];
        double t = ((c - a)*(b - a))/((b - a)*(b - a));
        if (t > 0.01 && t < 0.99) {
          m_TJunctions.append(id_face);
        }
      }
    }
  }
  for (auto i = same_nodes.begin(); i != same_nodes.end(); ++i) {
    if (i.value().size() < 2) {
      continue;
    }
    vec3_t n0 = GeometryTools::cellNormal(grid, i.value()[0]);
    for (int k = 1; k < i.value().size(); ++k) {
      vec3_t nk = GeometryTools::cellNormal(grid, i.value()[k]);
      if (n0*nk >= 0) {
        m_DuplicateSame.append(i.value()[k]);
      } else {
        m_DuplicateOpposite.append(i.value()[k]);
      }
    }
  }

  {
    QSet<vtkIdType> dup_faces;
    for (auto i = same_nodes.begin(); i != same_nodes.end(); ++i) {
      if (i.value().size() > 1) {
        foreach (vtkIdType id_face, i.value()) {
          dup_faces.insert(id_face);
        }
      }
    }
    m_NumNonManifoldOffDup = 0;
    for (auto i = edge_faces.begin(); i != edge_faces.end(); ++i) {
      if (i.value().size() > 2) {
        bool at_dup = false;
        foreach (vtkIdType id_face, i.value()) {
          if (dup_faces.contains(id_face)) {
            at_dup = true;
          }
        }
        if (!at_dup) {
          ++m_NumNonManifoldOffDup;
        }
      }
    }
  }

  //
  // shells: faces connected over shared edges (union-find)
  //
  QHash<vtkIdType, int> face_index;
  for (int i = 0; i < faces.size(); ++i) {
    face_index[faces[i]] = i;
  }
  QVector<int> parent(faces.size());
  for (int i = 0; i < parent.size(); ++i) {
    parent[i] = i;
  }
  std::function<int(int)> find = [&](int i) {
    while (parent[i] != i) {
      parent[i] = parent[parent[i]];
      i = parent[i];
    }
    return i;
  };
  for (auto i = edge_faces.begin(); i != edge_faces.end(); ++i) {
    const QVector<vtkIdType> &ef = i.value();
    for (int k = 1; k < ef.size(); ++k) {
      int a = find(face_index[ef[0]]);
      int b = find(face_index[ef[k]]);
      if (a != b) {
        parent[a] = b;
      }
    }
  }
  QMap<int, int> root_to_shell;
  for (int i = 0; i < faces.size(); ++i) {
    int root = find(i);
    if (!root_to_shell.contains(root)) {
      root_to_shell[root] = m_Shells.size();
      Shell shell;
      shell.volume = 0;
      shell.open_edges = 0;
      shell.x_min = vec3_t( 1e99,  1e99,  1e99);
      shell.x_max = vec3_t(-1e99, -1e99, -1e99);
      m_Shells.append(shell);
    }
    Shell &shell = m_Shells[root_to_shell[root]];
    vtkIdType id_face = faces[i];
    shell.faces.append(id_face);
    shell.codes.insert(cell_code->GetValue(id_face));
    EG_GET_CELL(id_face, grid);
    vec3_t x0;
    grid->GetPoint(pts[0], x0.data());
    for (int k = 0; k < num_pts; ++k) {
      vec3_t x;
      grid->GetPoint(pts[k], x.data());
      for (int d = 0; d < 3; ++d) {
        shell.x_min[d] = min(shell.x_min[d], x[d]);
        shell.x_max[d] = max(shell.x_max[d], x[d]);
      }
    }
    for (int k = 1; k < num_pts - 1; ++k) {
      vec3_t x1, x2;
      grid->GetPoint(pts[k],     x1.data());
      grid->GetPoint(pts[k + 1], x2.data());
      shell.volume += (x0*(x1.cross(x2)))/6.0;
    }
  }
  for (auto i = edge_faces.begin(); i != edge_faces.end(); ++i) {
    if (i.value().size() == 1) {
      ++m_Shells[root_to_shell[find(face_index[i.value()[0]])]].open_edges;
    }
  }

  //
  // orientation and enclosure: the largest closed shell is the far field
  //
  int num_closed = numClosedShells();
  bool consistent = (m_NumInconsistentEdges == 0);
  if (num_closed >= 2 && consistent) {
    double v_max = 0;
    for (int s = 0; s < m_Shells.size(); ++s) {
      if (m_Shells[s].closed() && fabs(m_Shells[s].volume) > v_max) {
        v_max = fabs(m_Shells[s].volume);
        m_OuterShell = s;
      }
    }
    for (int s = 0; s < m_Shells.size(); ++s) {
      if (s != m_OuterShell && m_Shells[s].closed() && m_Shells[s].volume > 0) {
        m_InnerOutward.append(s);
      }
    }
  }

  //
  // overlaps: a node of one closed shell inside another closed shell (the far field excluded: everything is inside it)
  //
  {
    QVector<QSet<vtkIdType> > shell_nodes(m_Shells.size());
    for (int s = 0; s < m_Shells.size(); ++s) {
      foreach (vtkIdType id_face, m_Shells[s].faces) {
        EG_GET_CELL(id_face, grid);
        for (int k = 0; k < num_pts; ++k) {
          shell_nodes[s].insert(pts[k]);
        }
      }
    }
    for (int s1 = 0; s1 < m_Shells.size(); ++s1) {
      if (!m_Shells[s1].closed() || s1 == m_OuterShell) {
        continue;
      }
      for (int s2 = 0; s2 < m_Shells.size(); ++s2) {
        if (s2 == s1 || !m_Shells[s2].closed() || s2 == m_OuterShell) {
          continue;
        }
        // bounding boxes first
        bool disjoint = false;
        for (int d = 0; d < 3; ++d) {
          if (m_Shells[s1].x_max[d] < m_Shells[s2].x_min[d] || m_Shells[s1].x_min[d] > m_Shells[s2].x_max[d]) {
            disjoint = true;
          }
        }
        if (disjoint) {
          continue;
        }
        int inside = 0;
        foreach (vtkIdType id_node, shell_nodes[s1]) {
          vec3_t x;
          grid->GetPoint(id_node, x.data());
          if (insideShell(x, m_Shells[s2], grid)) {
            ++inside;
          }
        }
        if (inside > 0) {
          QPair<int,int> pair(min(s1, s2), max(s1, s2));
          if (!m_Overlaps.contains(pair)) {
            m_Overlaps.append(pair);
            m_Warnings << QString("%1 node(s) of the shell {%2} lie inside the shell {%3}")
                          .arg(inside).arg(partList(m_Shells[s1].codes)).arg(partList(m_Shells[s2].codes));
          }
        }
      }
    }
  }

  //
  // the verdict
  //
  if (m_NumInconsistentEdges > 0) {
    m_Warnings << QString("%1 edge(s) whose two faces are wound against each other (parts exported with opposite orientation); "
                          "the orientation is made consistent before the mesher, the volumes below are no verdict until then")
                  .arg(m_NumInconsistentEdges);
  }
  if (m_NumStrayNodes > 0) {
    m_Warnings << QString("%1 node(s) used by no face (a modeller leaves them behind when a face is deleted)").arg(m_NumStrayNodes);
  }
  if (m_NumOpenEdges > 0) {
    QStringList per_part;
    foreach (int code, m_OpenEdgesPerCode.keys()) {
      per_part << QString("%1: %2").arg(partName(code)).arg(m_OpenEdgesPerCode[code]);
    }
    m_Fatal << QString("the surface is not closed: %1 edge(s) with only one face (%2) -- a hole, a missing face or a part that was not exported; "
                       "close it in the modeller, or let enGrid fill the hole (planar rims only)")
               .arg(m_NumOpenEdges).arg(per_part.join(", "));
  }
  if (m_NumNonManifoldOffDup > 0) {
    QStringList per_part;
    foreach (int code, m_NonManifoldEdgesPerCode.keys()) {
      per_part << QString("%1: %2").arg(partName(code)).arg(m_NonManifoldEdgesPerCode[code]);
    }
    m_Fatal << QString("%1 non-manifold edge(s) with three or more faces (faces per part: %2) -- a sheet without thickness "
                       "or an internal wall; a solid's surface has exactly two faces on every edge")
               .arg(m_NumNonManifoldOffDup).arg(per_part.join(", "));
  }
  if (m_Collapsed.size() > 0) {
    m_Warnings << QString("%1 face(s) with two corners on one node (no area)").arg(m_Collapsed.size());
  }
  if (m_TJunctions.size() > 0) {
    m_Fatal << QString("%1 face(s) without area whose apex lies on their own longest edge: a T-junction -- the mating part's edge "
                       "was not split there; the surface mesher stacks slivers on it and the prism layer folds (measured); "
                       "split the edge in the modeller, or let enGrid repair the junction")
               .arg(m_TJunctions.size());
  }
  if (m_Flat.size() > m_TJunctions.size()) {
    m_Warnings << QString("%1 face(s) with a height below %2 (no area), not T-junctions").arg(m_Flat.size() - m_TJunctions.size()).arg(tolerance);
  }
  if (m_DuplicateSame.size() + m_DuplicateOpposite.size() > 0) {
    m_Fatal << QString("%1 duplicate face(s) (the same nodes twice; their edges are the %2 non-manifold edge(s) at them) -- the surface mesher "
                       "aborts on them (measured); remove doubles in the modeller, or let enGrid drop them")
               .arg(m_DuplicateSame.size() + m_DuplicateOpposite.size()).arg(m_NumNonManifoldEdges - m_NumNonManifoldOffDup);
  }
  if (num_closed == 1 && m_NumOpenEdges == 0) {
    // one closed shell is an internal domain (a pipe, a body closed by its symmetry planes) or a body whose far
    // field was never exported -- the file cannot tell the two apart (both are wound either way in practice), so
    // this is a note, and --farfield-box the explicit answer for the second case (regression: pipe, test_shape_01)
    m_Warnings << QString("one closed shell {%1}: an internal domain, or a body without its far field -- the chain treats it as the "
                          "former (normals out of the fluid); a body alone needs a far field (--farfield-box, or export it)")
                  .arg(partList(m_Shells[0].codes));
  }
  if (m_InnerOutward.size() > 0) {
    QStringList which;
    foreach (int s, m_InnerOutward) {
      which << QString("{%1} %2").arg(partList(m_Shells[s].codes)).arg(m_Shells[s].volume);
    }
    m_Warnings << QString("%1 inner shell(s) wound outward (normals into the fluid): %2 -- the shell layer takes the side by ray parity, "
                          "the classical layer would march into the solid").arg(m_InnerOutward.size()).arg(which.join("; "));
  }
  if (m_OuterShell >= 0 && m_Shells[m_OuterShell].volume < 0) {
    m_Warnings << QString("the far field {%1} is wound inward (volume %2)").arg(partList(m_Shells[m_OuterShell].codes)).arg(m_Shells[m_OuterShell].volume);
  }
  if (m_Overlaps.size() > 0) {
    m_Fatal << QString("%1 pair(s) of closed shells overlap (see the lines above) -- bodies modelled into each other without a boolean union; "
                       "the layer builds columns through the buried walls (measured); unite them in the modeller")
               .arg(m_Overlaps.size());
  }
}

void SurfaceHealthReport::print() const
{
  cout << "[health] " << m_NumFaces << " faces on " << m_NumNodes << " nodes, " << m_NumStrayNodes << " stray node(s); smallest edge "
       << m_SmallestEdge << ", area " << m_TotalArea << ", bounding box " << qPrintable(boxText(m_XMin, m_XMax)) << ", diagonal " << boundingBoxDiagonal() << endl;
  cout << "[health] edges by faces:";
  foreach (int n, m_EdgeHistogram.keys()) {
    cout << " " << n << " face(s): " << m_EdgeHistogram[n] << ";";
  }
  cout << " open " << m_NumOpenEdges << ", non-manifold " << m_NumNonManifoldEdges << ", wound against each other " << m_NumInconsistentEdges << endl;
  cout << "[health] faces without area: " << m_Collapsed.size() << " collapsed, " << m_Flat.size() << " flat (" << m_TJunctions.size()
       << " T-junction(s)); duplicates: " << m_DuplicateSame.size() << " same winding, " << m_DuplicateOpposite.size() << " opposite" << endl;
  cout << "[health] " << m_Shells.size() << " shell(s):" << endl;
  for (int s = 0; s < m_Shells.size(); ++s) {
    const Shell &shell = m_Shells[s];
    cout << "[health]   " << (s == m_OuterShell ? "far field " : "shell ") << s << " {" << qPrintable(partList(shell.codes)) << "}: "
         << shell.faces.size() << " faces, " << (shell.closed() ? "closed" : QString("OPEN (%1 edges)").arg(shell.open_edges).toStdString().c_str())
         << ", signed volume " << shell.volume << " (" << (shell.volume < 0 ? "normals out of the fluid" : "normals outward")
         << "), box " << qPrintable(boxText(shell.x_min, shell.x_max)) << endl;
  }
  foreach (QString line, m_Warnings) {
    cout << "[health] note: " << qPrintable(line) << endl;
  }
  foreach (QString line, m_Fatal) {
    cout << "[health] DEFECT: " << qPrintable(line) << endl;
  }
  if (m_Fatal.isEmpty()) {
    cout << "[health] the geometry is sound: every edge on two faces, " << numClosedShells() << " closed shell(s)" << endl;
  }
}
