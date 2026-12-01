// ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// +                                                                      +
// + This file is part of enGrid.                                         +
// +                                                                      +
// + Copyright 2008-2026 enGits GmbH                                      +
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

#include "dualiser.h"
#include "engrid.h"

#include <QSet>
#include <QMap>
#include <algorithm>
#include <cmath>
#include <iostream>
#include <fstream>
#include <iomanip>

using namespace std;

// ---------------------------------------------------------------------------------------------------------
// construction and the primal data
// ---------------------------------------------------------------------------------------------------------

Dualiser::Dualiser(vtkUnstructuredGrid *grid, double feature_angle, bool split_columns)
{
  m_Grid = grid;
  m_FeatureAngle = feature_angle;
  m_SplitColumns = split_columns;
  m_SplitConcave = false;
  m_TopSplit = 0;
  m_Verbose = false;
  m_Detail = &std::cout;
  m_NumDualCells = 0;
  m_NumSplitFaces = m_NumSplitNodes = m_NumFeatureEdges = m_NumCapsSingleBreak = m_NumOpenFans = m_NumConcaveSplit = 0;
}

static double angleDeg(vec3_t n1, vec3_t n2, bool unsigned_angle = false)
{
  double l = n1.abs()*n2.abs();
  if (l <= 0) {
    return 0;
  }
  double c = (n1*n2)/l;
  if (unsigned_angle) {
    c = fabs(c);
  }
  c = max(-1.0, min(1.0, c));
  return acos(c)*180.0/M_PI;
}

void Dualiser::buildCellsAndFaces()
{
  MeshPartition part(m_Grid, true);   // cell-to-cell across faces; released at the end of this method
  EG_VTKDCC(vtkIntArray, cell_code, m_Grid, "cell_code");
  m_NodeX.resize(m_Grid->GetNumberOfPoints());
  for (vtkIdType id_node = 0; id_node < m_Grid->GetNumberOfPoints(); ++id_node) {
    m_Grid->GetPoint(id_node, m_NodeX[id_node].data());
  }
  m_CellIndex.assign(m_Grid->GetNumberOfCells(), -1);
  m_Cells.clear();
  for (vtkIdType id_cell = 0; id_cell < m_Grid->GetNumberOfCells(); ++id_cell) {
    if (isVolume(id_cell, m_Grid)) {
      m_CellIndex[id_cell] = int(m_Cells.size());
      m_Cells.push_back(id_cell);
    }
  }
  if (m_Cells.empty()) {
    EG_ERR_RETURN("Dualiser: the grid has no volume cells");
  }
  m_CellCentre.resize(m_Cells.size());
  m_CellFaceOffset.resize(m_Cells.size() + 1);
  m_CellFaceOffset[0] = 0;
  for (int i = 0; i < m_Cells.size(); ++i) {
    m_CellCentre[i] = cellCentre(m_Grid, m_Cells[i]);
    m_CellFaceOffset[i+1] = m_CellFaceOffset[i] + part.c2cGSize(m_Cells[i]);
  }
  m_CellFace.assign(m_CellFaceOffset.back(), -1);
  m_PFaces.clear();
  m_PFaceNodes.clear();
  m_PFaces.reserve(2*m_Cells.size());
  QVector<vtkIdType> ids;
  for (int i = 0; i < m_Cells.size(); ++i) {
    vtkIdType id_cell = m_Cells[i];
    for (int i_face = 0; i_face < part.c2cGSize(id_cell); ++i_face) {
      vtkIdType id_neigh = part.c2cGG(id_cell, i_face);
      if (id_neigh == -1) {
        EG_ERR_RETURN(QString("Dualiser: the volume mesh is open (cell %1, face %2 has neither a neighbour nor a boundary face)").arg(id_cell).arg(i_face));
      }
      int j = -1;
      int bc = 0;
      if (isVolume(id_neigh, m_Grid)) {
        j = m_CellIndex[id_neigh];
        if (j < i) {
          // created from the neighbour already
          for (int k = m_CellFaceOffset[j]; k < m_CellFaceOffset[j+1]; ++k) {
            if (m_CellFace[k] != -1 && m_PFaces[m_CellFace[k]].cell2 == i) {
              m_CellFace[m_CellFaceOffset[i] + i_face] = m_CellFace[k];
              break;
            }
          }
          if (m_CellFace[m_CellFaceOffset[i] + i_face] == -1) {
            EG_BUG;
          }
          continue;
        }
      } else {
        bc = cell_code->GetValue(id_neigh);
        if (bc == 0) {
          EG_ERR_RETURN("Dualiser: a boundary face carries boundary code 0");
        }
      }
      pface_t face;
      face.cell1 = i;
      face.cell2 = j;
      face.bc = bc;
      face.split_kind = 0;
      face.point = -1;
      getFaceOfCell(m_Grid, id_cell, i_face, ids);   // node order: outward of this cell
      face.first_node = int(m_PFaceNodes.size());
      face.num_nodes = (unsigned char) ids.size();
      foreach (vtkIdType id_node, ids) {
        m_PFaceNodes.push_back(id_node);
      }
      m_CellFace[m_CellFaceOffset[i] + i_face] = int(m_PFaces.size());
      m_PFaces.push_back(face);
    }
  }
}

void Dualiser::buildNodeToCell()
{
  vtkIdType N = m_Grid->GetNumberOfPoints();
  m_N2COffset.assign(N + 1, 0);
  for (size_t i = 0; i < m_Cells.size(); ++i) {
    EG_GET_CELL(m_Cells[i], m_Grid);
    for (int j = 0; j < num_pts; ++j) {
      ++m_N2COffset[pts[j] + 1];
    }
  }
  for (vtkIdType n = 0; n < N; ++n) {
    m_N2COffset[n+1] += m_N2COffset[n];
  }
  m_N2C.assign(m_N2COffset[N], -1);
  std::vector<int> fill(m_N2COffset.begin(), m_N2COffset.end() - 1);
  for (size_t i = 0; i < m_Cells.size(); ++i) {
    EG_GET_CELL(m_Cells[i], m_Grid);
    for (int j = 0; j < num_pts; ++j) {
      m_N2C[fill[pts[j]]++] = int(i);
    }
  }
}

vec3_t Dualiser::faceCentre(int i_face) const
{
  const pface_t &f = m_PFaces[i_face];
  vec3_t x(0,0,0);
  for (int k = 0; k < f.num_nodes; ++k) {
    x += m_NodeX[m_PFaceNodes[f.first_node + k]];
  }
  return (1.0/f.num_nodes)*x;
}

vec3_t Dualiser::faceNormal(int i_face) const
{
  const pface_t &f = m_PFaces[i_face];
  vec3_t xc = faceCentre(i_face);
  vec3_t n(0,0,0);
  for (int k = 0; k < f.num_nodes; ++k) {
    vec3_t u = m_NodeX[m_PFaceNodes[f.first_node + k]] - xc;
    vec3_t v = m_NodeX[m_PFaceNodes[f.first_node + (k + 1) % f.num_nodes]] - xc;
    n += 0.5*u.cross(v);
  }
  return n;
}

bool Dualiser::cellHasEdge(int i_cell, vtkIdType a, vtkIdType b) const
{
  for (int k = m_CellFaceOffset[i_cell]; k < m_CellFaceOffset[i_cell+1]; ++k) {
    int f = m_CellFace[k];
    if (faceContainsNode(f, a) && faceContainsNode(f, b)) {
      return true;
    }
  }
  return false;
}

void Dualiser::buildEdges()
{
  vtkIdType N = m_Grid->GetNumberOfPoints();
  m_EdgeOffset.resize(N + 1);
  m_EdgeOffset[0] = 0;
  m_EdgeNode2.clear();
  std::vector<vtkIdType> nb;
  for (vtkIdType a = 0; a < N; ++a) {
    nb.clear();
    // the edge neighbours of a: in every face containing a, the nodes before and after a
    for (int j = m_N2COffset[a]; j < m_N2COffset[a+1]; ++j) {
      int c = m_N2C[j];
      for (int k = m_CellFaceOffset[c]; k < m_CellFaceOffset[c+1]; ++k) {
        const pface_t &f = m_PFaces[m_CellFace[k]];
        for (int m = 0; m < f.num_nodes; ++m) {
          if (m_PFaceNodes[f.first_node + m] == a) {
            vtkIdType b1 = m_PFaceNodes[f.first_node + (m + 1) % f.num_nodes];
            vtkIdType b2 = m_PFaceNodes[f.first_node + (m + f.num_nodes - 1) % f.num_nodes];
            if (b1 > a) nb.push_back(b1);
            if (b2 > a) nb.push_back(b2);
            break;
          }
        }
      }
    }
    std::sort(nb.begin(), nb.end());
    nb.erase(std::unique(nb.begin(), nb.end()), nb.end());
    for (vtkIdType b : nb) {
      m_EdgeNode2.push_back(b);
    }
    m_EdgeOffset[a+1] = int(m_EdgeNode2.size());
  }
}

int Dualiser::edgeIndex(vtkIdType a, vtkIdType b) const
{
  if (a > b) {
    swap(a, b);
  }
  const vtkIdType *begin = m_EdgeNode2.data() + m_EdgeOffset[a];
  const vtkIdType *end   = m_EdgeNode2.data() + m_EdgeOffset[a+1];
  const vtkIdType *it = std::lower_bound(begin, end, b);
  if (it == end || *it != b) {
    return -1;
  }
  return m_EdgeOffset[a] + (it - begin);
}

bool Dualiser::faceContainsNode(int i_face, vtkIdType id_node) const
{
  const pface_t &f = m_PFaces[i_face];
  for (int k = 0; k < f.num_nodes; ++k) {
    if (m_PFaceNodes[f.first_node + k] == id_node) {
      return true;
    }
  }
  return false;
}

void Dualiser::facesOfEdgeInCell(int i_cell, vtkIdType a, vtkIdType b, int &f1, int &f2) const
{
  f1 = f2 = -1;
  for (int k = m_CellFaceOffset[i_cell]; k < m_CellFaceOffset[i_cell+1]; ++k) {
    int f = m_CellFace[k];
    if (faceContainsNode(f, a) && faceContainsNode(f, b)) {
      if (f1 == -1) {
        f1 = f;
      } else if (f2 == -1) {
        f2 = f;
      } else {
        EG_BUG;
      }
    }
  }
  if (f1 == -1 || f2 == -1) {
    EG_BUG;
  }
}

int Dualiser::otherCell(int i_face, int i_cell) const
{
  const pface_t &f = m_PFaces[i_face];
  if (f.cell1 == i_cell) {
    return f.cell2;
  }
  if (f.cell2 != i_cell) {
    EG_BUG;
  }
  return f.cell1;
}

void Dualiser::edgeRing(vtkIdType a, vtkIdType b, ring_t &ring)
{
  ring.cells.clear();
  ring.faces.clear();
  ring.closed = false;
  int start = -1;
  for (int j = m_N2COffset[a]; j < m_N2COffset[a+1]; ++j) {
    if (cellHasEdge(m_N2C[j], a, b)) {
      start = m_N2C[j];
      break;
    }
  }
  if (start == -1) {
    EG_BUG;
  }
  int f1, f2;
  facesOfEdgeInCell(start, a, b, f1, f2);

  // forward through f2
  QVector<int> cells, faces;
  cells.append(start);
  int cur = start;
  int via = f2;
  bool closed = false;
  while (true) {
    int next = otherCell(via, cur);
    faces.append(via);
    if (next == -1) {
      break;
    }
    if (next == start) {
      closed = true;
      break;
    }
    cells.append(next);
    int g1, g2;
    facesOfEdgeInCell(next, a, b, g1, g2);
    via = (g1 == via) ? g2 : g1;
    cur = next;
    if (cells.size() > 100000) {
      EG_BUG;
    }
  }
  if (closed) {
    ring.cells = cells;
    ring.faces = faces;
    ring.closed = true;
    return;
  }

  // open chain: backward through f1
  QVector<int> pre_cells, pre_faces;
  cur = start;
  via = f1;
  while (true) {
    int next = otherCell(via, cur);
    pre_faces.prepend(via);
    if (next == -1) {
      break;
    }
    if (next == start) {
      EG_BUG;
    }
    pre_cells.prepend(next);
    int g1, g2;
    facesOfEdgeInCell(next, a, b, g1, g2);
    via = (g1 == via) ? g2 : g1;
    cur = next;
    if (pre_cells.size() > 100000) {
      EG_BUG;
    }
  }
  ring.cells = pre_cells + cells;
  ring.faces = pre_faces + faces;
  ring.closed = false;
}

// ---------------------------------------------------------------------------------------------------------
// split surface and sectors
// ---------------------------------------------------------------------------------------------------------

void Dualiser::findSplitSurface()
{
  m_NumFeatureEdges = 0;
  m_NumSplitFaces = 0;
  QVector<bool> edge_done(int(m_EdgeNode2.size()), false);
  int num_ambiguous = 0;
  int num_code_border_edges = 0;   // feature edges by a change of the boundary code alone (dihedral angle within the feature angle)
  QSet<vtkIdType> top_nodes;   // the nodes where the feature columns end (the layer top)
  ring_t ring;
  vtkDataArray *step_tag = m_Grid->GetCellData()->GetArray("cell_layer_step");   // the division's pyramids and tets at a step between columns of different counts
  int num_step_faces = 0;
  long n_tagged = 0, n_pyramids = 0, n_tag_tuples = step_tag ? long(step_tag->GetNumberOfTuples()) : 0;
  for (size_t i = 0; i < m_Cells.size(); ++i) {
    if (m_Grid->GetCellType(m_Cells[i]) == VTK_PYRAMID) ++n_pyramids;
    if (step_tag && m_Cells[i] < n_tag_tuples && step_tag->GetComponent(m_Cells[i], 0) > 0) ++n_tagged;
  }
  // the end rule: "faces" (1) on a layer without steps, "tets" (2) where the layer has steps -- the layer-top faces
  // rule assumes a layer-top face at every column top, which a stopped column has not
  const int top_split = (m_TopSplit != 0) ? m_TopSplit : 1;   // the faces rule, tag-aware, closes the stepped layers too (2026-10-22); tets stays the A/B option
  if (m_Verbose) {
    cout << "[dual] step cells (cell_layer_step): " << n_tagged << " tagged of " << m_Cells.size() << " volume cells (" << n_pyramids << " pyramids); the split's end rule: "
         << (top_split == 2 ? "tets" : "faces") << (m_TopSplit == 0 ? " (automatic)" : "") << endl;
  }
  QHash<vtkIdType, vec3_t> top_dir;   // the column direction at a top node, from the walk (the cells around a stopped node lie above and below it)
  QStringList ambiguous_at;
  vtkIdType debug_node = -1;   // ENGRID_DUAL_DEBUG_NODE: the walks through this node are traced
  {
    QStringList v = QString(qgetenv("ENGRID_DUAL_DEBUG_NODE")).split(",");
    if (v.size() == 3) {
      vec3_t p(v[0].toDouble(), v[1].toDouble(), v[2].toDouble());
      double best_d = 1e99;
      for (vtkIdType i = 0; i < m_Grid->GetNumberOfPoints(); ++i) {
        double d = (m_NodeX[i] - p).abs();
        if (d < best_d) { best_d = d; debug_node = i; }
      }
    }
  }
  m_DebugNode = debug_node;
  for (int f = 0; f < m_PFaces.size(); ++f) {
    if (m_PFaces[f].bc == 0) {
      continue;
    }
    const pface_t &face = m_PFaces[f];
    for (int k = 0; k < face.num_nodes; ++k) {
      vtkIdType a = m_PFaceNodes[face.first_node + k];
      vtkIdType b = m_PFaceNodes[face.first_node + (k + 1) % face.num_nodes];
      int e = edgeIndex(a, b);
      if (e == -1) {
        EG_BUG;
      }
      if (edge_done[e]) {
        continue;
      }
      edge_done[e] = true;
      edgeRing(a, b, ring);
      if (ring.closed) {
        EG_BUG;
      }
      int fs = ring.faces.first();
      int fe = ring.faces.last();
      if (m_PFaces[fs].bc == 0 || m_PFaces[fe].bc == 0) {
        EG_BUG;
      }
      // A boundary edge is a feature edge by its angle or by a change of the boundary code, as in crease(): the cap is
      // hinged at both (without a prism column above the edge the walk below ends at once). A column left unsplit
      // above a hinged cap spans the kink with straight chords between the prism centroids while the wall below it
      // follows the kink -- wall cells of non-positive volume at a convex kink of a few degrees, cells of half or
      // double height at the others.
      if (angleDeg(faceNormal(fs), faceNormal(fe)) <= m_FeatureAngle) {
        if (m_PFaces[fs].bc == m_PFaces[fe].bc) {
          continue;
        }
        ++num_code_border_edges;
      }
      ++m_NumFeatureEdges;
      if (!m_SplitColumns) {
        continue;
      }
      // walk the prism column above the feature edge: the quad between two non-tetrahedral cells
      // that contains the current edge and is not the quad we came from
      vtkIdType ea = a, eb = b, ea0 = a, eb0 = b;
      int prev = -1;
      QStringList trace;
      bool trace_hit = false;
      for (int level = 0; level < 100000; ++level) {
        edgeRing(ea, eb, ring);
        if (debug_node != -1) {
          trace << QString("    level %1: edge (%2, %3), ring of %4 faces").arg(level).arg(ea).arg(eb).arg(ring.faces.size());
          if (ea == debug_node || eb == debug_node) trace_hit = true;
        }
        int quad = -1;
        int num_candidates = 0;
        foreach (int g, ring.faces) {
          const pface_t &q = m_PFaces[g];
          if (g == prev || q.bc != 0 || q.num_nodes != 4) {
            continue;
          }
          if (m_Grid->GetCellType(m_Cells[q.cell1]) == VTK_TETRA || m_Grid->GetCellType(m_Cells[q.cell2]) == VTK_TETRA) {
            continue;
          }
          quad = g;
          ++num_candidates;
        }
        if (num_candidates == 0) {
          // a step along the feature edge: one column stopped at this level, the other goes on. The split continues
          // along the triangle (stopped node, continuing node, its successor) which the step's cells on the two
          // sides share: only the division's step cells (cell_layer_step) are taken, never the fill's tets, and the
          // successor is the node within 30 degrees of the column direction; a second such candidate is ambiguous
          int fan = -1, num_fan = 0, fan_cont = -1;
          vtkIdType fan_third = -1;
          if (step_tag && level > 0) {
            vec3_t xa, xb, xa0, xb0;
            m_Grid->GetPoint(ea, xa.data());
            m_Grid->GetPoint(eb, xb.data());
            m_Grid->GetPoint(ea0, xa0.data());
            m_Grid->GetPoint(eb0, xb0.data());
            vec3_t d = (xa - xa0) + (xb - xb0);
            if (d.abs() > 0) d.normalise();
            foreach (int g, ring.faces) {
              const pface_t &q = m_PFaces[g];
              if (g == prev || q.bc != 0 || q.num_nodes != 3 || q.cell2 == -1) {
                continue;
              }
              if (step_tag->GetComponent(m_Cells[q.cell1], 0) <= 0 || step_tag->GetComponent(m_Cells[q.cell2], 0) <= 0) {
                continue;
              }
              vtkIdType third = -1;
              for (int i = 0; i < 3; ++i) {
                vtkIdType n0 = m_PFaceNodes[q.first_node + i];
                if (n0 != ea && n0 != eb) third = n0;
              }
              if (third == -1) {
                continue;
              }
              vec3_t xt;
              m_Grid->GetPoint(third, xt.data());
              vec3_t va = xt - xa, vb = xt - xb;
              double ca = va.abs() > 0 ? (va*d)/va.abs() : -1;
              double cb = vb.abs() > 0 ? (vb*d)/vb.abs() : -1;
              if (debug_node != -1) {
                trace << QString("      step candidate face %1: third node %2, cos %3 / %4, cells %5 (%6) / %7 (%8)").arg(g).arg(third).arg(ca).arg(cb)
                         .arg(q.cell1).arg(m_Grid->GetCellType(m_Cells[q.cell1])).arg(q.cell2).arg(m_Grid->GetCellType(m_Cells[q.cell2]));
                if (third == debug_node) trace_hit = true;
              }
              if (std::max(ca, cb) < 0.866) {
                continue;
              }
              fan = g;
              fan_third = third;
              fan_cont = (ca > cb) ? 0 : 1;
              ++num_fan;
            }
          }
          if (debug_node != -1) trace << QString("      %1 step candidates taken: %2").arg(num_fan).arg(num_fan == 1 ? "the fan, on" : (num_fan > 1 ? "ambiguous, stop" : "none, the walk ends"));
          if (num_fan == 1) {
            if (!m_PFaces[fan].split()) {
              m_PFaces[fan].split_kind = 1;
              ++m_NumSplitFaces;
            }
            ++num_step_faces;
            prev = fan;
            ea0 = ea;
            eb0 = eb;
            if (fan_cont == 0) ea = fan_third; else eb = fan_third;   // the continuing node moves up to its successor, the stopped one stays
            continue;
          }
          if (num_fan > 1) {
            ++num_ambiguous;
            if (ambiguous_at.size() < 5) { vec3_t xa; m_Grid->GetPoint(ea, xa.data()); ambiguous_at << QString("(%1, %2, %3) %4 step candidates").arg(xa[0]).arg(xa[1]).arg(xa[2]).arg(num_fan); }
            if (trace_hit) { detail() << "[dual] DEBUG walk from the wall edge (" << a << ", " << b << ") -- ambiguous step:" << endl; foreach (QString t, trace) detail() << qPrintable(t) << endl; }
            break;
          }
          if (level > 0) {
            vec3_t xa, xb, xa0, xb0;
            m_Grid->GetPoint(ea, xa.data());
            m_Grid->GetPoint(eb, xb.data());
            m_Grid->GetPoint(ea0, xa0.data());
            m_Grid->GetPoint(eb0, xb0.data());
            vec3_t d = (xa - xa0) + (xb - xb0);
            if (d.abs() > 0) d.normalise();
            top_nodes.insert(ea);
            top_nodes.insert(eb);
            top_dir[ea] = top_dir.value(ea, vec3_t(0,0,0)) + d;   // vec3_t does not initialise itself
            top_dir[eb] = top_dir.value(eb, vec3_t(0,0,0)) + d;
          }
          if (trace_hit) { detail() << "[dual] DEBUG walk from the wall edge (" << a << ", " << b << "):" << endl; foreach (QString t, trace) detail() << qPrintable(t) << endl; }
          break;
        }
        if (num_candidates > 1) {
          ++num_ambiguous;
          if (ambiguous_at.size() < 5) { vec3_t xa; m_Grid->GetPoint(ea, xa.data()); ambiguous_at << QString("(%1, %2, %3) %4 quads").arg(xa[0]).arg(xa[1]).arg(xa[2]).arg(num_candidates); }
          if (trace_hit) { detail() << "[dual] DEBUG walk from the wall edge (" << a << ", " << b << ") -- ambiguous quads:" << endl; foreach (QString t, trace) detail() << qPrintable(t) << endl; }
          break;
        }
        if (!m_PFaces[quad].split()) {
          m_PFaces[quad].split_kind = 1;
          ++m_NumSplitFaces;
        }
        // the next edge: the quad's nodes adjacent to ea and eb
        const pface_t &q = m_PFaces[quad];
        vtkIdType na = -1, nb = -1;
        for (int i = 0; i < 4; ++i) {
          vtkIdType n0 = m_PFaceNodes[q.first_node + i];
          vtkIdType n1 = m_PFaceNodes[q.first_node + (i + 1) % 4];
          if (n0 == ea && n1 != eb) na = n1;
          if (n1 == ea && n0 != eb) na = n0;
          if (n0 == eb && n1 != ea) nb = n1;
          if (n1 == eb && n0 != ea) nb = n0;
        }
        if (na == -1 || nb == -1 || na == nb) {
          EG_BUG;
        }
        prev = quad;
        ea0 = ea;
        eb0 = eb;
        ea = na;
        eb = nb;
      }
    }
  }
  int num_top_faces = 0;
  if (top_split == 2 && !top_nodes.isEmpty()) {
    // the split continues into the tets: around every column-top node the cells are classified by the side of the
    // column's split planes (the wedges by their sector, a tet by the sector whose mean direction, taken across
    // the column axis, is closest to the tet's), and every face at the node between two classes joins S
    QVector<int> cls;
    QVector<int> cells;
    foreach (vtkIdType t, top_nodes) {
      vec3_t xt;
      m_Grid->GetPoint(t, xt.data());
      cells.clear();
      for (int j = m_N2COffset[t]; j < m_N2COffset[t+1]; ++j) {
        cells.append(m_N2C[j]);
      }
      // the sides of the column at this node: the non-tet cells flooded through faces not in S, tets excluded
      QHash<int, int> wedge_sector;
      int num_wedge_sectors = 0;
      foreach (int c0, cells) {
        if (m_Grid->GetCellType(m_Cells[c0]) == VTK_TETRA || wedge_sector.contains(c0)) {
          continue;
        }
        QList<int> queue;
        queue.append(c0);
        wedge_sector[c0] = num_wedge_sectors;
        while (!queue.isEmpty()) {
          int c = queue.takeFirst();
          for (int k = m_CellFaceOffset[c]; k < m_CellFaceOffset[c+1]; ++k) {
            int f = m_CellFace[k];
            const pface_t &face = m_PFaces[f];
            if (face.split() || face.bc != 0 || !faceContainsNode(f, t)) {
              continue;
            }
            int other = otherCell(f, c);
            if (other == -1 || m_Grid->GetCellType(m_Cells[other]) == VTK_TETRA || wedge_sector.contains(other)) {
              continue;
            }
            wedge_sector[other] = num_wedge_sectors;
            queue.append(other);
          }
        }
        ++num_wedge_sectors;
      }
      if (num_wedge_sectors < 2) {
        continue;
      }
      // column axis: the walk's direction at this node; failing that, from the non-tet cells (below the node when
      // no column stopped here); sector directions across it
      vec3_t d = top_dir.value(t, vec3_t(0,0,0));
      QMap<int, vec3_t> e;
      QMap<int, int> n;
      foreach (int c, cells) {
        if (m_Grid->GetCellType(m_Cells[c]) != VTK_TETRA) {
          if (d.abs() <= 0) d += xt - m_CellCentre[c];
          int s = wedge_sector[c];
          e[s] += m_CellCentre[c] - xt;
          n[s] += 1;
        }
      }
      if (d.abs() <= 0) {
        foreach (int c, cells) if (m_Grid->GetCellType(m_Cells[c]) != VTK_TETRA) d += xt - m_CellCentre[c];
      }
      if (d.abs() <= 0 || e.size() < 2) {
        continue;
      }
      d.normalise();
      for (QMap<int, vec3_t>::iterator it = e.begin(); it != e.end(); ++it) {
        vec3_t v = it.value();
        v -= (v*d)*d;
        if (v.abs() > 0) v.normalise();
        it.value() = v;
      }
      cls.resize(cells.size());
      for (int i = 0; i < cells.size(); ++i) {
        int c = cells[i];
        if (m_Grid->GetCellType(m_Cells[c]) != VTK_TETRA) {
          cls[i] = wedge_sector[c];
        } else {
          vec3_t v = m_CellCentre[c] - xt;
          v -= (v*d)*d;
          int best = -1;
          double best_dot = -1e99;
          for (QMap<int, vec3_t>::const_iterator it = e.constBegin(); it != e.constEnd(); ++it) {
            double dot = v*it.value();
            if (dot > best_dot) {
              best_dot = dot;
              best = it.key();
            }
          }
          cls[i] = best;
        }
      }
      QHash<int, int> class_of;
      for (int i = 0; i < cells.size(); ++i) {
        class_of[cells[i]] = cls[i];
      }
      foreach (int c, cells) {
        for (int k = m_CellFaceOffset[c]; k < m_CellFaceOffset[c+1]; ++k) {
          int f = m_CellFace[k];
          pface_t &face = m_PFaces[f];
          if (face.split() || face.bc != 0 || !faceContainsNode(f, t)) {
            continue;
          }
          int other = otherCell(f, c);
          if (class_of.value(other, cls[cells.indexOf(c)]) != class_of[c]) {
            face.split_kind = 3;
            ++m_NumSplitFaces;
            ++num_top_faces;
          }
        }
      }
    }
  }
  // the layer top at the end of a split column: the interface faces (non-tet cell against a tet) at the top
  // nodes join the split surface, so the top node gets one dual cell per side in the layer and one in the tets;
  // the hinge around the sharp edge then lies on the layer-top caps (planar per side) and not inside a cell
  // a layer cell is a non-tet or a tagged step tet (cell_layer_step); the fill is the untagged tets -- by the cell
  // type alone the division's step tets counted as fill and the rule failed at every step (2026-10-22)
  auto is_fill = [&](int c) {
    if (m_Grid->GetCellType(m_Cells[c]) != VTK_TETRA) return false;
    return !(step_tag && m_Cells[c] < n_tag_tuples && step_tag->GetComponent(m_Cells[c], 0) > 0);
  };
  for (int f = 0; top_split == 1 && f < m_PFaces.size(); ++f) {
    pface_t &face = m_PFaces[f];
    if (face.bc != 0 || face.split()) {
      continue;
    }
    bool tet1 = is_fill(face.cell1);
    bool tet2 = is_fill(face.cell2);
    if (tet1 == tet2) {
      continue;
    }
    bool at_top_node = false;
    for (int k = 0; k < face.num_nodes; ++k) {
      if (top_nodes.contains(m_PFaceNodes[face.first_node + k])) {
        at_top_node = true;
        break;
      }
    }
    if (at_top_node) {
      face.split_kind = 2;
      ++m_NumSplitFaces;
      ++num_top_faces;
    }
  }
  m_TopNodes = top_nodes;
  if (m_Verbose) {
    cout << "[dual] " << m_NumFeatureEdges << " feature edges on the boundary (feature angle " << m_FeatureAngle << " deg; " << num_code_border_edges << " of them by a change of the boundary code alone), "
         << m_NumSplitFaces << " split faces (" << num_step_faces << " along steps between columns of different counts, " << num_top_faces << (top_split == 2 ? " faces between the sides above " : " layer-top faces at ") << top_nodes.size() << " column top nodes)";
    if (num_ambiguous > 0) {
      cout << ", " << num_ambiguous << " columns stopped at an ambiguous quad or step: " << qPrintable(ambiguous_at.join("; "));
    }
    cout << endl;
  }
}

void Dualiser::buildSectors()
{
  vtkIdType N = m_Grid->GetNumberOfPoints();
  m_DualCellOffset.resize(N + 1);
  m_DualCellOffset[0] = 0;
  m_Sector.clear();
  m_NumSplitNodes = 0;
  QVector<int> cells;
  QMap<int, int> sector_of;
  for (vtkIdType id_node = 0; id_node < N; ++id_node) {
    cells.clear();
    // a node has sectors only where the split surface proper passes: on a column quad or fan (split_kind 1), or at
    // a column top, where the end rule's faces (kinds 2 and 3) are rooted. Those faces also contain other nodes,
    // and a node fenced in by them alone -- all its neighbours column tops at a step -- would get a sector of its
    // own with a cone-shaped cap of negative volume (ConcaveConvex, four nodes, 2026-10-22)
    bool has_split = m_TopNodes.contains(id_node);
    for (int j = m_N2COffset[id_node]; j < m_N2COffset[id_node+1]; ++j) {
      int i_cell = m_N2C[j];
      cells.append(i_cell);
      if (!has_split) {
        for (int k = m_CellFaceOffset[i_cell]; k < m_CellFaceOffset[i_cell+1]; ++k) {
          if (m_PFaces[m_CellFace[k]].split_kind == 1 && faceContainsNode(m_CellFace[k], id_node)) {
            has_split = true;
            break;
          }
        }
      }
    }
    if (cells.isEmpty()) {
      EG_ERR_RETURN(QString("Dualiser: node %1 belongs to no volume cell").arg(id_node));
    }
    int num_sectors = 1;
    if (has_split) {
      // flood over the cells around the node through faces that are neither split nor boundary
      sector_of.clear();
      foreach (int c, cells) {
        sector_of[c] = -1;
      }
      num_sectors = 0;
      foreach (int c0, cells) {
        if (sector_of[c0] != -1) {
          continue;
        }
        QList<int> queue;
        queue.append(c0);
        sector_of[c0] = num_sectors;
        while (!queue.isEmpty()) {
          int c = queue.takeFirst();
          for (int k = m_CellFaceOffset[c]; k < m_CellFaceOffset[c+1]; ++k) {
            int f = m_CellFace[k];
            const pface_t &face = m_PFaces[f];
            if (face.split() || face.bc != 0 || !faceContainsNode(f, id_node)) {
              continue;
            }
            int other = otherCell(f, c);
            if (sector_of.value(other, -2) == -1) {
              sector_of[other] = num_sectors;
              queue.append(other);
            }
          }
        }
        ++num_sectors;
      }
      if (num_sectors > 1) {
        ++m_NumSplitNodes;
        QHash<int, int> &map = m_Sector[id_node];
        for (QMap<int,int>::const_iterator it = sector_of.constBegin(); it != sector_of.constEnd(); ++it) {
          map[it.key()] = it.value();
        }
      }
    }
    m_DualCellOffset[id_node + 1] = m_DualCellOffset[id_node] + num_sectors;
  }
  m_NumDualCells = m_DualCellOffset[N];
  m_CellNode.resize(m_NumDualCells);
  m_CellSector.resize(m_NumDualCells);
  for (vtkIdType id_node = 0; id_node < N; ++id_node) {
    for (int c = m_DualCellOffset[id_node]; c < m_DualCellOffset[id_node + 1]; ++c) {
      m_CellNode[c] = id_node;
      m_CellSector[c] = c - m_DualCellOffset[id_node];
    }
  }
  if (m_Verbose) {
    cout << "[dual] " << m_NumSplitNodes << " split nodes, " << m_NumDualCells << " dual cells for " << N << " primal nodes" << endl;
  }
}

int Dualiser::sector(vtkIdType id_node, int i_cell) const
{
  QHash<vtkIdType, QHash<int,int> >::const_iterator it = m_Sector.constFind(id_node);
  if (it == m_Sector.constEnd()) {
    return 0;
  }
  QHash<int,int>::const_iterator jt = it->constFind(i_cell);
  if (jt == it->constEnd()) {
    EG_BUG;
  }
  return jt.value();
}

// ---------------------------------------------------------------------------------------------------------
// dual points and faces
// ---------------------------------------------------------------------------------------------------------

bool Dualiser::crease(int f1, int f2, vtkIdType a, vtkIdType b) const
{
  const pface_t &F1 = m_PFaces[f1];
  const pface_t &F2 = m_PFaces[f2];
  bool b1 = F1.bc != 0;
  bool b2 = F2.bc != 0;
  if (b1 != b2) {
    return true;                                   // boundary against the split surface
  }
  if (b1 && b2) {
    if (F1.bc != F2.bc) {
      return true;
    }
    return angleDeg(faceNormal(f1), faceNormal(f2)) > m_FeatureAngle;  // both outward
  }
  // both split faces: a column quad against a layer-top face is always a crease; otherwise a break if they
  // separate different sector pairs at either node; two column quads also by any bend where they meet at a column
  // edge and by the angle elsewhere (a corner column), two layer-top faces never by the angle (the layer top may
  // be bumpy, the cap stays one polygon per side)
  bool continued = (F1.split_kind == 3 || F2.split_kind == 3) && F1.split_kind != 2 && F2.split_kind != 2;
  if (F1.split_kind != F2.split_kind && !continued) {
    return true;
  }
  vtkIdType nodes[2] = { a, b };
  for (int i = 0; i < 2; ++i) {
    int s11 = sector(nodes[i], F1.cell1), s12 = sector(nodes[i], F1.cell2);
    int s21 = sector(nodes[i], F2.cell1), s22 = sector(nodes[i], F2.cell2);
    if (min(s11, s12) != min(s21, s22) || max(s11, s12) != max(s21, s22)) {
      return true;
    }
  }
  if (F1.split_kind == 2 || continued) {
    return false;
  }
  // Two column quads (every other pair of kinds has returned above). Where they share a column edge (a and b are
  // consecutive levels of one column) they stand over the two wall edges which meet at the column's wall node. If the
  // rim bends there -- the two wall edges are not collinear, the measure of the cap's hub in buildCaps() -- the split
  // surface is hinged along the whole column, at any angle: the wall cap takes the node as its hub, and a chord across
  // the bend above it would leave the caps of a planar patch short of its rim (the triangle midpoint - node - midpoint).
  // A column over a straight rim is left to the angle: its quads may be twisted against each other by the layer's
  // vectors, which is no bend of the feature line.
  if (!m_NodeBase.empty() && m_NodeBase[a] != -1 && m_NodeBase[a] == m_NodeBase[b] && m_NodeLevel[a] != m_NodeLevel[b]) {
    const vtkIdType w = m_NodeBase[a];
    vtkIdType w_other[2] = { -1, -1 };   // the wall nodes of the neighbouring columns the two quads lead to
    const int quads[2] = { f1, f2 };
    for (int q = 0; q < 2; ++q) {
      const pface_t &F = m_PFaces[quads[q]];
      for (int k = 0; k < F.num_nodes; ++k) {
        vtkIdType base = m_NodeBase[m_PFaceNodes[F.first_node + k]];
        if (base != -1 && base != w) {
          w_other[q] = base;
        }
      }
    }
    if (w_other[0] != -1 && w_other[1] != -1 && w_other[0] != w_other[1]) {
      vec3_t d0 = m_NodeX[w_other[0]] - m_NodeX[w];
      vec3_t d1 = m_NodeX[w] - m_NodeX[w_other[1]];
      double l = d0.abs()*d1.abs();
      if (l > 0 && (d0.cross(d1)).abs() > m_BentRimSine*l) {   // an edge without a length bends nothing
        m_HingedColumns.insert(w);
        return true;
      }
    }
  }
  return angleDeg(faceNormal(f1), faceNormal(f2), true) > m_FeatureAngle;
}

int Dualiser::edgeMidPoint(vtkIdType a, vtkIdType b)
{
  int e = edgeIndex(a, b);
  if (e == -1) {
    EG_BUG;
  }
  QHash<int,int>::const_iterator it = m_EdgeMidPoint.constFind(e);
  if (it != m_EdgeMidPoint.constEnd()) {
    return it.value();
  }
  int p = int(m_Points.size());
  m_Points.push_back(0.5*(m_NodeX[a] + m_NodeX[b]));
  m_EdgeMidPoint[e] = p;
  return p;
}

int Dualiser::nodePoint(vtkIdType id_node)
{
  QHash<vtkIdType,int>::const_iterator it = m_NodePoint.constFind(id_node);
  if (it != m_NodePoint.constEnd()) {
    return it.value();
  }
  int p = int(m_Points.size());
  m_Points.push_back(m_NodeX[id_node]);
  m_NodePoint[id_node] = p;
  return p;
}

vec3_t Dualiser::polygonCentre(const QVector<int> &nodes) const
{
  vec3_t xc(0,0,0);
  foreach (int i, nodes) {
    xc += m_Points[i];
  }
  return (1.0/nodes.size())*xc;
}

vec3_t Dualiser::polygonNormal(const QVector<int> &nodes) const
{
  vec3_t xc = polygonCentre(nodes);
  vec3_t n(0,0,0);
  for (int i = 0; i < nodes.size(); ++i) {
    vec3_t u = m_Points[nodes[i]] - xc;
    vec3_t v = m_Points[nodes[(i+1) % nodes.size()]] - xc;
    n += 0.5*u.cross(v);
  }
  return n;
}

void Dualiser::addFace(QVector<int> nodes, int owner, int neighbour, int bc, vec3_t ref, int edge, bool oriented)
{
  // drop consecutive duplicates (a point closing an arc on itself)
  QVector<int> clean;
  foreach (int i, nodes) {
    if (clean.isEmpty() || clean.last() != i) {
      clean.append(i);
    }
  }
  while (clean.size() > 1 && clean.first() == clean.last()) {
    clean.removeLast();
  }
  if (clean.size() < 3) {
    return;
  }
  bool swapped = false;
  if (neighbour != -1 && owner > neighbour) {
    swap(owner, neighbour);
    ref *= -1;
    swapped = true;
  }
  // oriented: the points already turn about a -> b in the ring's direction (a piece of a cut ring can be a sliver
  // whose own normal is unreliable, 2026-10-22); otherwise the polygon's normal decides
  if (oriented ? swapped : (polygonNormal(clean)*ref < 0)) {
    std::reverse(clean.begin(), clean.end());
  }
  if (m_DOffset.empty()) {
    m_DOffset.push_back(0);
  }
  for (int i : clean) {
    m_DNodes.push_back(i);
  }
  m_DOffset.push_back(int(m_DNodes.size()));
  m_DOwner.push_back(owner);
  m_DNeighbour.push_back(neighbour);
  m_DBc.push_back(bc);
  m_DEdge.push_back(edge);
}

void Dualiser::buildEdgeFaces()
{
  ring_t ring;
  vtkIdType N = m_Grid->GetNumberOfPoints();
  for (vtkIdType a = 0; a < N; ++a) {
    for (int e = m_EdgeOffset[a]; e < m_EdgeOffset[a+1]; ++e) {
      vtkIdType b = m_EdgeNode2[e];
      edgeRing(a, b, ring);
      vec3_t ref = m_NodeX[b] - m_NodeX[a];
      const int k = ring.cells.size();
      // the ring turned about a -> b: the signed angle its points sweep about the edge axis (every cell around the
      // edge subtends its own angle, so the sum is robust where a polygon normal is not -- the ring folds back at
      // the cube's corners, a piece alone can be a sliver, 2026-10-22); the pieces of a cut ring are wound with it
      {
        QVector<int> whole = ring.cells;
        if (!ring.closed) {
          whole.prepend(m_PFaces[ring.faces.first()].point);
          whole.append(m_PFaces[ring.faces.last()].point);
        }
        // the angle is swept cell by cell: from the face before the cell to the cell's centroid and on to the face
        // after it. Every face contains the edge, so its plane has a definite angle about the axis, and a convex
        // cell's centroid lies inside its dihedral wedge, so both half-steps stay below pi even for a flat cell --
        // where a step between two faces (or two centroids) can reach pi and lose its sign
        vec3_t axis = ref;
        axis.normalise();
        vec3_t mid = 0.5*(m_NodeX[a] + m_NodeX[b]);
        auto angle_at = [&](vec3_t x) -> vec3_t { vec3_t u = x - mid; u -= (u*axis)*axis; return u; };
        auto face_point = [&](int f) -> vec3_t { const pface_t &F = m_PFaces[f]; vec3_t x(0,0,0); for (int k = 0; k < F.num_nodes; ++k) x += (1.0/F.num_nodes)*m_NodeX[m_PFaceNodes[F.first_node + k]]; return x; };
        auto step = [&](vec3_t u, vec3_t v) -> double { if (u.abs() <= 0 || v.abs() <= 0) return 0.0; return atan2(u.cross(v)*axis, u*v); };
        double swept = 0;
        const int nf = ring.faces.size();
        for (int i = 0; i < k; ++i) {
          int f_before = ring.closed ? ring.faces[(i - 1 + nf) % nf] : ring.faces[i];
          int f_after  = ring.closed ? ring.faces[i] : ring.faces[i + 1];
          vec3_t uc = angle_at(m_Points[ring.cells[i]]);
          swept += step(angle_at(face_point(f_before)), uc) + step(uc, angle_at(face_point(f_after)));
        }
        if (whole.size() >= 3 && swept < 0) {
          std::reverse(ring.cells.begin(), ring.cells.end());
          std::reverse(ring.faces.begin(), ring.faces.end());
          if (ring.closed) {
            // closed: faces[i] lies between cells[i] and cells[i+1]; after the reversal that is the old faces[k-2-i]
            ring.faces.append(ring.faces.takeFirst());
          }
        }
      }

      auto pair_of = [&](int c) -> QPair<int,int> { return QPair<int,int>(sector(a, c), sector(b, c)); };
      auto is_cut = [&](int f, int c1, int c2) -> bool { return m_PFaces[f].split() && pair_of(c1) != pair_of(c2); };

      // a linear walk: cellsL[i], inner[i] between cellsL[i] and cellsL[i+1], start and end face
      QVector<int> cellsL, inner;
      int start_face = -1, end_face = -1;
      if (ring.closed) {
        int first_cut = -1;
        for (int i = 0; i < k; ++i) {
          if (is_cut(ring.faces[i], ring.cells[i], ring.cells[(i+1) % k])) {
            first_cut = i;
            break;
          }
        }
        if (first_cut == -1) {
          // one closed polygon, split faces of the same sector pair inserted as points
          QVector<int> poly;
          for (int i = 0; i < k; ++i) {
            poly.append(ring.cells[i]);
            if (m_PFaces[ring.faces[i]].split()) {
              poly.append(m_PFaces[ring.faces[i]].point);
            }
          }
          addFace(poly, dualCell(a, ring.cells[0]), dualCell(b, ring.cells[0]), 0, ref, e, true);
          continue;
        }
        for (int i = 0; i < k; ++i) {
          int j = (first_cut + 1 + i) % k;
          cellsL.append(ring.cells[j]);
          if (i < k - 1) {
            inner.append(ring.faces[j]);
          }
        }
        start_face = end_face = ring.faces[first_cut];
      } else {
        cellsL = ring.cells;
        start_face = ring.faces.first();
        end_face = ring.faces.last();
        for (int i = 1; i < ring.faces.size() - 1; ++i) {
          inner.append(ring.faces[i]);
        }
      }

      int arc_start = start_face;
      QVector<int> poly;
      poly.append(m_PFaces[arc_start].point);
      for (int i = 0; i < k; ++i) {
        poly.append(cellsL[i]);
        if (i < k - 1) {
          int f = inner[i];
          if (is_cut(f, cellsL[i], cellsL[i+1])) {
            poly.append(m_PFaces[f].point);
            if (crease(arc_start, f, a, b)) {
              poly.append(edgeMidPoint(a, b));
            }
            addFace(poly, dualCell(a, cellsL[i]), dualCell(b, cellsL[i]), 0, ref, e, true);
            poly.clear();
            poly.append(m_PFaces[f].point);
            arc_start = f;
          } else if (m_PFaces[f].split()) {
            poly.append(m_PFaces[f].point);
          }
        }
      }
      poly.append(m_PFaces[end_face].point);
      if (crease(arc_start, end_face, a, b)) {
        poly.append(edgeMidPoint(a, b));
      }
      addFace(poly, dualCell(a, cellsL[k-1]), dualCell(b, cellsL[k-1]), 0, ref, e, true);
    }
  }
}

void Dualiser::buildCaps()
{
  vtkIdType N = m_Grid->GetNumberOfPoints();
  m_NumCapsSingleBreak = 0;
  m_NumOpenFans = 0;
  int num_cut_breaks = 0;   // cap breaks at fan edges whose dual face the split surface cuts at the other node (the termination)
  int num_malformed = 0;
  int num_bent_hubs = 0;    // caps with two breaks at boundary edges which are not collinear: the node becomes the hub
  for (vtkIdType v = 0; v < N; ++v) {
    // cap faces per sector
    QMap<int, QVector<int> > cap_faces;
    for (int j = m_N2COffset[v]; j < m_N2COffset[v+1]; ++j) {
      int c = m_N2C[j];
      for (int k = m_CellFaceOffset[c]; k < m_CellFaceOffset[c+1]; ++k) {
        int f = m_CellFace[k];
        const pface_t &face = m_PFaces[f];
        if (!faceContainsNode(f, v)) {
          continue;
        }
        if (face.bc != 0) {
          cap_faces[sector(v, face.cell1)].append(f);
        } else if (face.split()) {
          int s1 = sector(v, face.cell1);
          int s2 = sector(v, face.cell2);
          if (s1 != s2) {
            if (!cap_faces[s1].contains(f)) cap_faces[s1].append(f);
            if (!cap_faces[s2].contains(f)) cap_faces[s2].append(f);
          }
        }
      }
    }

    // pass 1: fans and breaks per sector; the hub (the node itself as a cap vertex) is used by every sector of the
    // node as soon as one sector has three or more breaks -- a split cap shared by two sectors must have the same
    // vertices from both sides
    struct fan_t { QVector<int> fan; QVector<vtkIdType> fan_edge; QVector<int> breaks; bool manifold; };
    QMap<int, fan_t> fans;
    bool hub = false;
    for (QMap<int, QVector<int> >::const_iterator it = cap_faces.constBegin(); it != cap_faces.constEnd(); ++it) {
      int s = it.key();
      const QVector<int> &faces = it.value();
      fan_t &F = fans[s];

      // order the faces into a fan around v: consecutive faces share an edge (v, w)
      QMap<vtkIdType, QVector<int> > faces_at_edge;   // w -> cap faces containing the edge (v, w)
      foreach (int f, faces) {
        const pface_t &face = m_PFaces[f];
        for (int k = 0; k < face.num_nodes; ++k) {
          vtkIdType n0 = m_PFaceNodes[face.first_node + k];
          vtkIdType n1 = m_PFaceNodes[face.first_node + (k + 1) % face.num_nodes];
          if (n0 == v) faces_at_edge[n1].append(f);
          if (n1 == v) faces_at_edge[n0].append(f);
        }
      }
      bool manifold = true;
      for (QMap<vtkIdType, QVector<int> >::const_iterator jt = faces_at_edge.constBegin(); jt != faces_at_edge.constEnd(); ++jt) {
        if (jt.value().size() != 2) {
          manifold = false;
        }
      }
      QVector<int> fan;            // faces in cyclic order
      QVector<vtkIdType> fan_edge; // fan_edge[i] = w of the edge between fan[i] and fan[i+1]
      if (manifold) {
        int f = faces.first();
        vtkIdType w_prev = -1;
        for (int count = 0; count < faces.size(); ++count) {
          fan.append(f);
          const pface_t &face = m_PFaces[f];
          vtkIdType w_next = -1;
          for (int k = 0; k < face.num_nodes; ++k) {
            vtkIdType n0 = m_PFaceNodes[face.first_node + k];
            vtkIdType n1 = m_PFaceNodes[face.first_node + (k + 1) % face.num_nodes];
            vtkIdType w = -1;
            if (n0 == v) w = n1;
            if (n1 == v) w = n0;
            if (w != -1 && w != w_prev) {
              w_next = w;
            }
          }
          if (w_next == -1) {
            manifold = false;
            break;
          }
          fan_edge.append(w_next);
          const QVector<int> &pair = faces_at_edge[w_next];
          f = (pair[0] == f) ? pair[1] : pair[0];
          w_prev = w_next;
        }
        if (manifold && f != faces.first()) {
          manifold = false;
        }
      }
      if (!manifold) {
        ++m_NumOpenFans;
        fan = faces;
        fan_edge.clear();
      }
      const int m = fan.size();

      // breaks between consecutive faces: a crease between the two faces, or a fan edge whose dual face the split
      // surface cuts at the OTHER node -- the layer top of a split column ending on a patch without a layer
      // (the termination, 2026-11-03): the top node w of the column is split, its unsplit neighbour v on the top
      // loop is not, the dual face of the boundary edge (v, w) is cut by w's layer-top faces and carries the edge
      // midpoint at both ends (the arc of buildDualFaces), while v's cap, which sees the two coplanar boundary
      // faces only, left the midpoint out: a triangular hole (FinTest root corners: 4 open cells, closure 1e-4
      // .. 3e-3; test_shape_01 on its symmetry planes: 6)
      QVector<int> breaks;
      if (manifold) {
        auto edge_cut = [&](vtkIdType w) -> bool {
          for (int j = m_N2COffset[v]; j < m_N2COffset[v+1]; ++j) {
            int c = m_N2C[j];
            for (int k = m_CellFaceOffset[c]; k < m_CellFaceOffset[c+1]; ++k) {
              int f = m_CellFace[k];
              const pface_t &face = m_PFaces[f];
              if (face.bc != 0 || !face.split()) continue;
              if (!faceContainsNode(f, v) || !faceContainsNode(f, w)) continue;
              // cut at w only: a face which splits v as well is in v's own fan and makes its breaks there
              if (sector(v, face.cell1) == sector(v, face.cell2) && sector(w, face.cell1) != sector(w, face.cell2)) return true;
            }
          }
          return false;
        };
        for (int i = 0; i < m; ++i) {
          if (crease(fan[i], fan[(i+1) % m], v, fan_edge[i])) {
            breaks.append(i);
          } else if (edge_cut(fan_edge[i])) {
            breaks.append(i);
            ++num_cut_breaks;
          }
        }
      }
      if (breaks.size() == 1) {
        ++m_NumCapsSingleBreak;
      }
      if (breaks.size() >= 3) {
        hub = true;
      }
      if (breaks.size() == 2) {
        // Two breaks, each between two boundary faces, and the two edges not collinear: the rim bends at the node and the
        // chord between the two edge midpoints would leave the node out of every cap (rims without a split column, e.g.
        // between two patches without a layer). The node itself becomes a vertex of the caps, as at three or more breaks.
        // A break against a split face is no rim: there the fan edge is a column edge.
        bool on_boundary = true;
        for (int ib = 0; ib < 2; ++ib) {
          int i0 = breaks[ib], i1 = (breaks[ib] + 1) % m;
          if (m_PFaces[fan[i0]].bc == 0 || m_PFaces[fan[i1]].bc == 0) {
            on_boundary = false;
          }
        }
        if (on_boundary) {
          vec3_t d0 = m_NodeX[fan_edge[breaks[0]]] - m_NodeX[v];
          vec3_t d1 = m_NodeX[v] - m_NodeX[fan_edge[breaks[1]]];
          double l = d0.abs()*d1.abs();
          if (l > 0 && (d0.cross(d1)).abs() > m_BentRimSine*l) {   // an edge without a length bends nothing
            hub = true;
            ++num_bent_hubs;
          }
        }
      }
      F.fan = fan;
      F.fan_edge = fan_edge;
      F.breaks = breaks;
      F.manifold = manifold;
    }

    // pass 2: the polygons
    for (QMap<int, fan_t>::const_iterator it = fans.constBegin(); it != fans.constEnd(); ++it) {
      int s = it.key();
      int owner = m_DualCellOffset[v] + s;
      const QVector<int> &fan = it->fan;
      const QVector<vtkIdType> &fan_edge = it->fan_edge;
      const QVector<int> &breaks = it->breaks;
      const int m = fan.size();
      const int nb = breaks.size();

      // one polygon per sector between breaks; without breaks the whole fan
      QVector<QVector<int> > arcs;      // face lists
      QVector<QVector<int> > polys;     // point lists
      if (nb == 0 || !it->manifold) {
        QVector<int> arc = fan, poly;
        foreach (int f, fan) {
          poly.append(m_PFaces[f].point);
        }
        arcs.append(arc);
        polys.append(poly);
      } else if (nb == 1) {
        // one crease in a closed fan: one polygon that starts and ends at the crease midpoint -- the dual faces of
        // that edge carry the midpoint already (crease() decides per face pair), so the cap must carry it too
        int p0 = breaks[0];
        QVector<int> arc, poly;
        poly.append(edgeMidPoint(v, fan_edge[p0]));
        int i = (p0 + 1) % m;
        for (int count = 0; count < m; ++count) {
          arc.append(fan[i]);
          poly.append(m_PFaces[fan[i]].point);
          i = (i + 1) % m;
        }
        arcs.append(arc);
        polys.append(poly);
      } else {
        for (int j = 0; j < nb; ++j) {
          int p0 = breaks[j];
          int p1 = breaks[(j+1) % nb];
          QVector<int> arc, poly;
          if (hub) {
            poly.append(nodePoint(v));
          }
          poly.append(edgeMidPoint(v, fan_edge[p0]));
          int i = (p0 + 1) % m;
          while (true) {
            arc.append(fan[i]);
            poly.append(m_PFaces[fan[i]].point);
            if (i == p1) break;
            i = (i + 1) % m;
          }
          poly.append(edgeMidPoint(v, fan_edge[p1]));
          arcs.append(arc);
          polys.append(poly);
        }
      }

      for (int j = 0; j < arcs.size(); ++j) {
        const QVector<int> &arc = arcs[j];
        bool any_boundary = false, any_split = false;
        QMap<int,int> bc_count;
        int other_sector = -1;
        bool other_unique = true;
        vec3_t ref(0,0,0);
        foreach (int f, arc) {
          const pface_t &face = m_PFaces[f];
          if (face.bc != 0) {
            any_boundary = true;
            bc_count[face.bc]++;
            ref += faceNormal(f);
          } else {
            any_split = true;
            int s1 = sector(v, face.cell1);
            int s2 = sector(v, face.cell2);
            int other = (s1 == s) ? s2 : s1;
            if (other_sector == -1) other_sector = other;
            else if (other_sector != other) other_unique = false;
            ref += (s1 == s) ? faceNormal(f) : -1.0*faceNormal(f);
          }
        }
        if (any_boundary) {
          if (any_split) {
            ++num_malformed;
          }
          int bc = -1, best = 0;
          for (QMap<int,int>::const_iterator kt = bc_count.constBegin(); kt != bc_count.constEnd(); ++kt) {
            if (kt.value() > best) {
              best = kt.value();
              bc = kt.key();
            }
          }
          addFace(polys[j], owner, -1, bc, ref);
        } else {
          if (!other_unique) {
            ++num_malformed;
          }
          if (s < other_sector) {
            addFace(polys[j], owner, m_DualCellOffset[v] + other_sector, 0, ref);
          }
        }
      }
    }
  }
  if (m_Verbose) {
    cout << "[dual] caps: " << num_bent_hubs << " with two breaks at a bent rim took the node as hub, " << m_HingedColumns.size() << " columns hinged over a bent rim, " << m_NumCapsSingleBreak << " with a single break (not split), " << m_NumOpenFans << " open fans, " << num_cut_breaks << " breaks at edges cut by a split at the other node";
    if (num_malformed > 0) {
      cout << ", " << num_malformed << " MALFORMED (mixed boundary/split or several neighbour sectors)";
    }
    cout << endl;
  }
}

bool Dualiser::isConvexPolygon(const QVector<int> &nodes, int &reflex) const
{
  // concave: a fan triangle from the polygon centre opposes the mean normal; the reflex vertex is the one
  // the two inverted triangles share (or the worse triangle's first vertex)
  const int n = nodes.size();
  reflex = -1;
  if (n < 4) {
    return true;
  }
  vec3_t xc = polygonCentre(nodes);
  vec3_t nrm = polygonNormal(nodes);
  double scale = nrm.abs();
  if (scale <= 0) {
    return true;
  }
  double worst = 0;
  for (int i = 0; i < n; ++i) {
    vec3_t u = m_Points[nodes[i]] - xc;
    vec3_t v = m_Points[nodes[(i + 1) % n]] - xc;
    double s = (u.cross(v))*nrm/scale;
    if (s < worst) {
      worst = s;
      reflex = (i + 1) % n;
    }
  }
  return reflex == -1;
}

void Dualiser::splitConcavePolygons()
{
  // experimental, off by default: materialise the faces, split the concave ones from a reflex vertex, write back
  std::vector<dface_t> faces(numDFaces());
  for (int i = 0; i < numDFaces(); ++i) {
    dface_t &f = faces[i];
    f.nodes.resize(m_DOffset[i+1] - m_DOffset[i]);
    for (int k = m_DOffset[i]; k < m_DOffset[i+1]; ++k) f.nodes[k - m_DOffset[i]] = m_DNodes[k];
    f.owner = m_DOwner[i]; f.neighbour = m_DNeighbour[i]; f.bc = m_DBc[i]; f.edge = m_DEdge[i];
  }
  QList<dface_t> queue;
  for (size_t i = 0; i < faces.size(); ++i) {
    int reflex;
    if (!isConvexPolygon(faces[i].nodes, reflex)) {
      queue.append(faces[i]);
      faces[i].nodes.clear();
    }
  }
  int depth_guard = 0;
  while (!queue.isEmpty()) {
    dface_t face = queue.takeFirst();
    int reflex;
    if (isConvexPolygon(face.nodes, reflex) || ++depth_guard > 100000) {
      faces.push_back(face);
      continue;
    }
    const int n = face.nodes.size();
    int best_j = -1;
    int best_score = 1000000;
    for (int dj = 2; dj <= n - 2; ++dj) {
      int j = (reflex + dj) % n;
      QVector<int> p1, p2;
      for (int k = reflex; ; k = (k + 1) % n) { p1.append(face.nodes[k]); if (k == j) break; }
      for (int k = j; ; k = (k + 1) % n) { p2.append(face.nodes[k]); if (k == reflex) break; }
      int r1, r2;
      int score = (isConvexPolygon(p1, r1) ? 0 : 1) + (isConvexPolygon(p2, r2) ? 0 : 1);
      score = 10*score + abs(int(p1.size()) - int(p2.size()));
      if (score < best_score) {
        best_score = score;
        best_j = j;
      }
    }
    if (best_j == -1) {
      faces.push_back(face);
      continue;
    }
    dface_t f1 = face, f2 = face;
    f1.nodes.clear();
    f2.nodes.clear();
    for (int k = reflex; ; k = (k + 1) % n) { f1.nodes.append(face.nodes[k]); if (k == best_j) break; }
    for (int k = best_j; ; k = (k + 1) % n) { f2.nodes.append(face.nodes[k]); if (k == reflex) break; }
    ++m_NumConcaveSplit;
    queue.append(f1);
    queue.append(f2);
  }
  m_DNodes.clear(); m_DOffset.clear(); m_DOwner.clear(); m_DNeighbour.clear(); m_DBc.clear(); m_DEdge.clear();
  m_DOffset.push_back(0);
  for (const dface_t &f : faces) {
    if (f.nodes.size() < 3) continue;
    for (int p : f.nodes) m_DNodes.push_back(p);
    m_DOffset.push_back(int(m_DNodes.size()));
    m_DOwner.push_back(f.owner); m_DNeighbour.push_back(f.neighbour); m_DBc.push_back(f.bc); m_DEdge.push_back(f.edge);
  }
}

// ---------------------------------------------------------------------------------------------------------
// the prism columns of the layer, and the merge of thin layer cells along them (2026-11-04)
// ---------------------------------------------------------------------------------------------------------

void Dualiser::buildColumns()
{
  // The level of every primal node above the wall and the wall node of its column, from the wedges: the three
  // lateral edges of a wedge join consecutive levels of one column (the division stacks the prisms along the
  // columns; the pyramids and tets closing a step between columns add no lateral edge). A wall node is a node
  // of a triangular boundary face of a wedge (the wedge's base on the wall -- its lateral faces are quads).
  // The level is the distance from the wall nodes along the lateral edges.
  const vtkIdType N = m_Grid->GetNumberOfPoints();
  m_NodeLevel.assign(N, -1);
  m_NodeBase.assign(N, -1);
  m_NumColumns = 0;
  m_MaxLevel = -1;
  std::vector<std::vector<vtkIdType> > along(N);
  std::vector<char> wall_node(N, 0);
  for (size_t i = 0; i < m_Cells.size(); ++i) {
    if (m_Grid->GetCellType(m_Cells[i]) != VTK_WEDGE) continue;
    EG_GET_CELL(m_Cells[i], m_Grid);
    if (num_pts != 6) continue;
    for (int k = 0; k < 3; ++k) {
      along[pts[k]].push_back(pts[k+3]);
      along[pts[k+3]].push_back(pts[k]);
    }
    for (int k = m_CellFaceOffset[i]; k < m_CellFaceOffset[i+1]; ++k) {
      const pface_t &f = m_PFaces[m_CellFace[k]];
      if (f.bc != 0 && f.num_nodes == 3) {
        for (int j = 0; j < 3; ++j) wall_node[m_PFaceNodes[f.first_node + j]] = 1;
      }
    }
  }
  std::vector<vtkIdType> queue;
  for (vtkIdType v = 0; v < N; ++v) {
    if (!wall_node[v]) continue;
    m_NodeLevel[v] = 0;
    m_NodeBase[v] = v;
    queue.push_back(v);
    ++m_NumColumns;
  }
  if (!queue.empty()) m_MaxLevel = 0;
  for (size_t q = 0; q < queue.size(); ++q) {
    vtkIdType v = queue[q];
    for (vtkIdType w : along[v]) {
      if (m_NodeLevel[w] != -1) continue;
      m_NodeLevel[w] = m_NodeLevel[v] + 1;
      m_NodeBase[w] = m_NodeBase[v];
      m_MaxLevel = std::max(m_MaxLevel, m_NodeLevel[w]);
      queue.push_back(w);
    }
  }
  if (m_Verbose) {
    cout << "[dual] layer columns: " << m_NumColumns << " wall nodes, " << long(queue.size()) - m_NumColumns << " layer nodes above them, levels up to " << m_MaxLevel << endl;
  }
}

void Dualiser::cellGeometry(std::vector<double> &volume, std::vector<double> &max_face_area, std::vector<double> &face_area, std::vector<vec3_t> *area_sum, std::vector<double> *area_abs) const
{
  // on the construction arrays: the volume by the divergence theorem over the fan triangles of every face (as in
  // validate()), the area of every face as the sum of its fan triangles, the largest face of every cell; on request
  // the signed sum of the area vectors (zero for a closed cell) and the sum of the areas per cell
  const int NC = m_NumDualCells, NF = numDFaces();
  volume.assign(NC, 0.0);
  max_face_area.assign(NC, 0.0);
  face_area.assign(NF, 0.0);
  if (area_sum) area_sum->assign(NC, vec3_t(0,0,0));
  if (area_abs) area_abs->assign(NC, 0.0);
  for (int f = 0; f < NF; ++f) {
    const int n = m_DOffset[f+1] - m_DOffset[f];
    const int *nodes = &m_DNodes[m_DOffset[f]];
    vec3_t xc(0,0,0);
    for (int j = 0; j < n; ++j) xc += m_Points[nodes[j]];
    xc *= 1.0/n;
    double a = 0, dv = 0;
    vec3_t nvec(0,0,0);
    for (int j = 0; j < n; ++j) {
      const vec3_t &xp = m_Points[nodes[j]], &xq = m_Points[nodes[(j+1) % n]];
      vec3_t u = xp - xc, w = xq - xc;
      vec3_t tri = 0.5*u.cross(w);
      a  += tri.abs();
      nvec += tri;
      dv += (xc*(xp.cross(xq)))/6.0;
    }
    face_area[f] = a;
    const int o = m_DOwner[f], nb = m_DNeighbour[f];
    volume[o] += dv;
    max_face_area[o] = std::max(max_face_area[o], a);
    if (area_sum) (*area_sum)[o] += nvec;
    if (area_abs) (*area_abs)[o] += a;
    if (nb != -1) {
      volume[nb] -= dv;
      max_face_area[nb] = std::max(max_face_area[nb], a);
      if (area_sum) (*area_sum)[nb] -= nvec;
      if (area_abs) (*area_abs)[nb] += a;
    }
  }
}

void Dualiser::applyMerge(const std::vector<int> &rep, int &num_dropped, int &num_turned)
{
  // the cells of a group take the group's representative: the construction faces are relabelled, the faces between
  // two members removed, owner < neighbour restored by turning the face, the cells renumbered compactly in their old
  // order; the representative's node and sector stay with the merged cell (m_DualCellOffset is the construction's
  // and no longer maps a node to its cells afterwards -- validate() goes through m_CellNode)
  const int NC = m_NumDualCells, NF = numDFaces();
  std::vector<int> new_id(NC, -1);
  int n_new = 0;
  for (int c = 0; c < NC; ++c) if (rep[c] == c) new_id[c] = n_new++;
  for (int c = 0; c < NC; ++c) if (rep[c] != c) new_id[c] = new_id[rep[c]];
  std::vector<int> nodes, offset(1, 0), owner, neighbour, bc, edge;
  nodes.reserve(m_DNodes.size());
  num_dropped = 0;
  num_turned = 0;
  for (int f = 0; f < NF; ++f) {
    int o = new_id[m_DOwner[f]];
    int nb = (m_DNeighbour[f] == -1) ? -1 : new_id[m_DNeighbour[f]];
    if (nb == o) { ++num_dropped; continue; }
    const int n0 = m_DOffset[f], n1 = m_DOffset[f+1];
    if (nb != -1 && o > nb) {
      std::swap(o, nb);
      for (int k = n1 - 1; k >= n0; --k) nodes.push_back(m_DNodes[k]);
      ++num_turned;
    } else {
      for (int k = n0; k < n1; ++k) nodes.push_back(m_DNodes[k]);
    }
    offset.push_back(int(nodes.size()));
    owner.push_back(o);
    neighbour.push_back(nb);
    bc.push_back(m_DBc[f]);
    edge.push_back(m_DEdge[f]);
  }
  m_DNodes.swap(nodes); m_DOffset.swap(offset); m_DOwner.swap(owner); m_DNeighbour.swap(neighbour); m_DBc.swap(bc); m_DEdge.swap(edge);
  std::vector<vtkIdType> cell_node(n_new);
  std::vector<int> cell_sector(n_new);
  for (int c = 0; c < NC; ++c) {
    if (rep[c] == c) { cell_node[new_id[c]] = m_CellNode[c]; cell_sector[new_id[c]] = m_CellSector[c]; }
  }
  m_CellNode.swap(cell_node);
  m_CellSector.swap(cell_sector);
  m_NumDualCells = n_new;
}

void Dualiser::mergeDegenerateSectors()
{
  // The unsplit fallback: a split node one of whose sector cells is open (the area vectors do not cancel) or has no
  // positive volume keeps ONE cell for all its sectors -- the dual cell it would have had without the split, whose
  // faces are the complete dual faces of the node's edges (the pieces of every sector together) and its boundary caps.
  // TP1078 2026-11-04: the four open cells of the dual were the two layer-side sectors of two column tops at a step
  // (wedges, step pyramids and step tets divided by a split quad: 7 .. 10 faces, volumes -2e-12, closure 0.004 ..
  // 0.009), the same four since 10-27. Must run before any other merge: it addresses the cells by m_DualCellOffset.
  if (!m_UnsplitOpen) return;
  const int NC = m_NumDualCells;
  const vtkIdType N = m_Grid->GetNumberOfPoints();
  std::vector<double> V, Amax, Af, Aabs;
  std::vector<vec3_t> Asum;
  cellGeometry(V, Amax, Af, &Asum, &Aabs);
  std::vector<char> flagged(N, 0);
  int num_bad = 0, num_bad_single = 0;
  for (int c = 0; c < NC; ++c) {
    if (Aabs[c] <= 0) continue;
    const double closure = Asum[c].abs()/Aabs[c];
    if (closure <= 1e-8 && V[c] > 0) continue;
    const vtkIdType v = m_CellNode[c];
    if (m_DualCellOffset[v+1] - m_DualCellOffset[v] > 1) { flagged[v] = 1; ++num_bad; } else { ++num_bad_single; }
  }
  std::vector<int> rep(NC);
  for (int c = 0; c < NC; ++c) rep[c] = c;
  m_NumUnsplitNodes = 0;
  for (vtkIdType v = 0; v < N; ++v) {
    if (!flagged[v]) continue;
    ++m_NumUnsplitNodes;
    for (int c = m_DualCellOffset[v] + 1; c < m_DualCellOffset[v+1]; ++c) rep[c] = m_DualCellOffset[v];
  }
  if (m_NumUnsplitNodes == 0) {
    if (m_Verbose && num_bad_single > 0) cout << "[dual] open or inverted cells: " << num_bad_single << ", none of them a sector of a split node (nothing to join)" << endl;
    return;
  }
  int num_dropped = 0, num_turned = 0;
  applyMerge(rep, num_dropped, num_turned);
  // what is left of them
  cellGeometry(V, Amax, Af, &Asum, &Aabs);
  int open_after = 0, neg_after = 0;
  for (int c = 0; c < m_NumDualCells; ++c) {
    if (Aabs[c] <= 0) continue;
    if (Asum[c].abs()/Aabs[c] > 1e-8) ++open_after;
    if (V[c] <= 0) ++neg_after;
  }
  if (m_Verbose) {
    cout << "[dual] open or inverted sector cells: " << num_bad << " at " << m_NumUnsplitNodes << " split nodes -> each node's sectors joined into one cell ("
         << num_dropped << " faces between them removed, " << num_turned << " turned); open cells now " << open_after << ", without positive volume " << neg_after
         << (num_bad_single > 0 ? QString(" (%1 open or inverted cells belong to unsplit nodes and stay)").arg(num_bad_single).toStdString() : std::string("")) << "; " << m_NumDualCells << " cells" << endl;
  }
}

void Dualiser::analyseLayerCells(layer_info_t &L) const
{
  // Per dual cell: the level of its node, whether it is a layer cell (its sector holds a prism or a pyramid, not
  // only tets), its thickness (volume / largest face), the thickest of its lateral neighbours at the same level
  // (across the dual face of a primal edge whose nodes are on the same level in different columns), and the layer
  // cell above it (across the largest dual face of a column edge). Needs buildColumns().
  const int NC = m_NumDualCells, NF = numDFaces();
  cellGeometry(L.volume, L.max_face_area, L.face_area);
  L.level.assign(NC, -1);
  L.is_layer.assign(NC, 0);
  L.is_pure.assign(NC, 0);
  L.thickness.assign(NC, 0.0);
  L.ref_thickness.assign(NC, 0.0);
  L.ref_volume.assign(NC, 0.0);
  L.num_lateral.assign(NC, 0);
  L.up.assign(NC, -1);
  L.down.assign(NC, -1);
  L.above_volume.assign(NC, 0.0);
  for (int c = 0; c < NC; ++c) {
    const vtkIdType v = m_CellNode[c];
    L.level[c] = m_NodeLevel[v];
    if (L.level[c] < 0) continue;
    const int s = m_CellSector[c];
    bool has_tet = false, has_other = false;
    for (int j = m_N2COffset[v]; j < m_N2COffset[v+1]; ++j) {
      const int i_cell = m_N2C[j];
      if (sector(v, i_cell) != s) continue;
      if (m_Grid->GetCellType(m_Cells[i_cell]) == VTK_TETRA) has_tet = true; else has_other = true;
    }
    L.is_layer[c] = has_other ? 1 : 0;
    L.is_pure[c]  = (has_other && !has_tet) ? 1 : 0;
    L.thickness[c] = (L.max_face_area[c] > 0) ? L.volume[c]/L.max_face_area[c] : 0.0;
  }
  L.c2f_offset.assign(NC + 1, 0);
  for (int f = 0; f < NF; ++f) {
    ++L.c2f_offset[m_DOwner[f] + 1];
    if (m_DNeighbour[f] != -1) ++L.c2f_offset[m_DNeighbour[f] + 1];
  }
  for (int c = 0; c < NC; ++c) L.c2f_offset[c+1] += L.c2f_offset[c];
  L.c2f.assign(L.c2f_offset[NC], -1);
  {
    std::vector<int> fill(L.c2f_offset.begin(), L.c2f_offset.end() - 1);
    for (int f = 0; f < NF; ++f) {
      L.c2f[fill[m_DOwner[f]]++] = f;
      if (m_DNeighbour[f] != -1) L.c2f[fill[m_DNeighbour[f]]++] = f;
    }
  }
  // the first node of every primal edge (the CSR is by that node)
  std::vector<vtkIdType> edge_a(m_EdgeNode2.size());
  for (vtkIdType a = 0; a + 1 < vtkIdType(m_EdgeOffset.size()); ++a) {
    for (int e = m_EdgeOffset[a]; e < m_EdgeOffset[a+1]; ++e) edge_a[e] = a;
  }
  std::vector<double> up_area(NC, 0.0);
  for (int f = 0; f < NF; ++f) {
    const int e = m_DEdge[f];
    const int o = m_DOwner[f], nb = m_DNeighbour[f];
    if (nb == -1) continue;
    if (L.is_pure[o] && !L.is_pure[nb]) L.above_volume[o]  = std::max(L.above_volume[o],  L.volume[nb]);
    if (L.is_pure[nb] && !L.is_pure[o]) L.above_volume[nb] = std::max(L.above_volume[nb], L.volume[o]);
    if (e < 0) continue;
    const vtkIdType a = edge_a[e], b = m_EdgeNode2[e];
    const int la = m_NodeLevel[a], lb = m_NodeLevel[b];
    if (la < 0 || lb < 0) continue;
    if (la == lb && m_NodeBase[a] != m_NodeBase[b]) {
      // lateral: two columns at the same level; only pure layer cells serve as references
      if (L.is_pure[nb]) { L.ref_thickness[o]  = std::max(L.ref_thickness[o],  L.thickness[nb]); L.ref_volume[o]  = std::max(L.ref_volume[o],  L.volume[nb]); ++L.num_lateral[o]; }
      if (L.is_pure[o])  { L.ref_thickness[nb] = std::max(L.ref_thickness[nb], L.thickness[o]);  L.ref_volume[nb] = std::max(L.ref_volume[nb], L.volume[o]);  ++L.num_lateral[nb]; }
    } else if (m_NodeBase[a] == m_NodeBase[b] && std::abs(la - lb) == 1) {
      // vertical: a column edge; the sector cells of a split node share its level, so the cells' own levels decide
      const int lo = L.level[o], ln = L.level[nb];
      int lower, upper;
      if      (ln == lo + 1) { lower = o;  upper = nb; }
      else if (lo == ln + 1) { lower = nb; upper = o;  }
      else continue;
      if (!L.is_pure[upper]) continue;
      if (L.face_area[f] > up_area[lower]) { up_area[lower] = L.face_area[f]; L.up[lower] = upper; }
    }
  }
  for (int c = 0; c < NC; ++c) if (L.up[c] >= 0) L.down[L.up[c]] = c;
}

void Dualiser::writeCellTable(const QString &path, const layer_info_t &L) const
{
  std::ofstream f(qPrintable(path));
  f << std::setprecision(9);
  f << "# dual cells: cell node sector level base layer(0 none, 1 with a tet part, 2 pure) volume max_face_area thickness ref_thickness ref_volume num_lateral up above_volume\n";
  for (int c = 0; c < m_NumDualCells; ++c) {
    const vtkIdType v = m_CellNode[c];
    f << c << " " << v << " " << m_CellSector[c] << " " << L.level[c] << " " << (L.level[c] >= 0 ? m_NodeBase[v] : -1) << " " << (L.is_pure[c] ? 2 : int(L.is_layer[c]))
      << " " << L.volume[c] << " " << L.max_face_area[c] << " " << L.thickness[c] << " " << L.ref_thickness[c] << " " << L.ref_volume[c] << " " << L.num_lateral[c] << " " << L.up[c]
      << " " << L.above_volume[c] << "\n";
  }
  if (m_Verbose) cout << "[dual] cell table written to " << qPrintable(path) << endl;
}

void Dualiser::mergeThinLayerCells()
{
  // A layer cell thinner than m_MergeThin x the thickest of its lateral neighbours at the same level is merged
  // with the cells above it in its column, one after the other, until the group is not; the group is one cell
  // from then on (its faces between members removed, the others relabelled). Measured on FinTest_01 (2026-11-04):
  // the sector cells of a knife column -- the two cells per node on either side of the knife's split quad -- are
  // strips between two spokes of the fan, pinched on the quad, 3-5 x thinner than their lateral neighbours at
  // every level (3.9e-4 .. 1.7e-3 for 2.2e-3 .. 5.5e-3), and at the column top the volume jumps 17 x into the
  // tets; merged along the column they become trapezoids. Merging the two sides across the quad would put the
  // merged cell's centroid inside the solid; merging sideways gives L-shaped cells.
  if (m_MergeThin <= 0 && m_MergeTop <= 0) return;
  layer_info_t L;
  analyseLayerCells(L);
  const int NC = m_NumDualCells, NF = numDFaces();
  std::vector<int> rep(NC);
  for (int c = 0; c < NC; ++c) rep[c] = c;
  std::vector<char> grouped(NC, 0), in_group(NC, 0);
  std::vector<int> order;
  for (int c = 0; c < NC; ++c) if (L.is_pure[c] && L.level[c] >= 0) order.push_back(c);
  std::stable_sort(order.begin(), order.end(), [&L](int a, int b) { return L.level[a] < L.level[b]; });
  int num_layer = int(order.size()), num_thin = 0, num_groups = 0, num_merged = 0, max_group = 1, num_at_top = 0;
  double worst_after = 1e99;
  std::vector<int> group;
  auto group_max_face = [&]() -> double {
    double a = 0;
    for (int c : group) {
      for (int k = L.c2f_offset[c]; k < L.c2f_offset[c+1]; ++k) {
        const int f = L.c2f[k];
        const int o = m_DOwner[f], nb = m_DNeighbour[f];
        if (nb != -1 && in_group[o] && in_group[nb]) continue;   // becomes internal
        a = std::max(a, L.face_area[f]);
      }
    }
    return a;
  };
  const std::vector<double> &ref_of = m_MergeByVolume ? L.ref_volume : L.ref_thickness;
  auto measure = [&](double V) -> double { return m_MergeByVolume ? V : V/std::max(1e-300, group_max_face()); };
  auto thin = [&](int c) -> bool { return m_MergeThin > 0 && ref_of[c] > 0 && (m_MergeByVolume ? L.volume[c] : L.thickness[c]) < m_MergeThin*ref_of[c]; };
  for (int c0 : order) {
    if (grouped[c0]) continue;
    grouped[c0] = 1;
    if (!thin(c0)) continue;
    ++num_thin;
    group.clear();
    group.push_back(c0);
    in_group[c0] = 1;
    double V = L.volume[c0], ref = ref_of[c0];
    int top = c0;
    bool at_top = false;
    while (measure(V) < m_MergeThin*ref) {
      const int u = L.up[top];
      if (u < 0 || grouped[u]) { at_top = true; break; }
      grouped[u] = 1;
      in_group[u] = 1;
      group.push_back(u);
      V += L.volume[u];
      ref = std::max(ref, ref_of[u]);
      top = u;
    }
    // no thin cell left alone at the top of the column: a last cell above the group which would start a group of its own
    // with nothing to take joins this one
    if (!at_top) {
      const int u = L.up[top];
      if (u >= 0 && !grouped[u] && thin(u) && (L.up[u] < 0 || grouped[L.up[u]])) {
        grouped[u] = 1;
        in_group[u] = 1;
        group.push_back(u);
        V += L.volume[u];
        ref = std::max(ref, ref_of[u]);
        top = u;
      }
    }
    if (group.size() > 1) {
      ++num_groups;
      num_merged += int(group.size()) - 1;
      max_group = std::max(max_group, int(group.size()));
      worst_after = std::min(worst_after, measure(V)/ref);
      for (int c : group) rep[c] = c0;
      if (at_top) ++num_at_top;
    }
    for (int c : group) in_group[c] = 0;
  }
  // the top rule: a column's last pure cell which is in no group and faces a cell above it with more than m_MergeTop x its
  // volume takes the cells below it, one after the other, until the ratio holds or the cell below is in a group already
  int num_top_groups = 0, num_top_merged = 0, max_top_group = 1;
  double worst_top_after = 0;
  if (m_MergeTop > 0) {
    std::vector<int> members(NC, 0);
    for (int c = 0; c < NC; ++c) ++members[rep[c]];
    auto single = [&](int c) -> bool { return members[rep[c]] == 1; };
    for (int c0 : order) {
      if (L.up[c0] >= 0 || !single(c0) || L.above_volume[c0] <= 0) continue;
      double V = L.volume[c0];
      if (L.above_volume[c0] <= m_MergeTop*V) continue;
      group.clear();
      group.push_back(c0);
      int bottom = c0;
      // at most three cells: a short column under big tets cannot meet the ratio anyway, and a deep group becomes a cell which is
      // not star-shaped and faces the wall cells of its neighbours (FinTest 2026-11-04: groups of up to 9 raised the residual faces
      // from 65 to 123 and left lateral jumps above 20 x)
      while (L.above_volume[c0] > m_MergeTop*V && group.size() < 3) {
        const int d = L.down[bottom];
        if (d < 0 || !single(d)) break;
        group.push_back(d);
        V += L.volume[d];
        bottom = d;
      }
      if (group.size() > 1) {
        ++num_top_groups;
        num_top_merged += int(group.size()) - 1;
        max_top_group = std::max(max_top_group, int(group.size()));
        worst_top_after = std::max(worst_top_after, L.above_volume[c0]/V);
        for (int c : group) { rep[c] = bottom; grouped[c] = 1; }
        members[bottom] = int(group.size());
      }
    }
    num_merged += num_top_merged;
  }
  if (num_merged == 0) {
    if (m_Verbose) cout << "[dual] merge of thin layer cells (" << (m_MergeByVolume ? "volume" : "thickness") << " below " << m_MergeThin << " x the largest lateral neighbour's at the same level): none of " << num_layer << " layer cells" << endl;
    return;
  }
  int num_dropped = 0, num_turned = 0;
  applyMerge(rep, num_dropped, num_turned);
  m_NumMergedCells = num_merged;
  m_NumMergeGroups = num_groups;
  if (m_Verbose) {
    cout << "[dual] merge of thin layer cells (" << (m_MergeByVolume ? "volume" : "thickness") << " below " << m_MergeThin << " x the largest lateral neighbour's at the same level): " << num_thin << " of " << num_layer
         << " layer cells were thin and started " << num_groups << " groups along their columns; " << num_merged << " cells merged away (largest group " << max_group
         << " cells; " << num_at_top << " groups reached the column top still thin; the thinnest group after the merge " << worst_after << " x its reference); "
         << num_dropped << " faces removed, " << num_turned << " turned to keep owner < neighbour; " << m_NumDualCells << " cells left" << endl;
    if (m_MergeTop > 0) {
      cout << "[dual] merge at the column tops (a last layer cell with more than " << m_MergeTop << " x its volume above it takes the cells below): " << num_top_groups
           << " groups, " << num_top_merged << " cells merged away (largest group " << max_top_group << "; the largest ratio left " << worst_top_after << ")" << endl;
    }
  }
}

void Dualiser::finalise()
{
  QSet<int> bcs;
  for (int bc : m_DBc) {
    if (bc != 0) {
      bcs.insert(bc);
    }
  }
  m_BCs.clear();
  foreach (int bc, bcs) {
    m_BCs.append(bc);
  }
  std::sort(m_BCs.begin(), m_BCs.end());

  // OpenFOAM order: interior faces by (owner, neighbour), then boundary faces grouped by code; stable, so faces
  // between the same two cells keep their construction order
  const int NF = numDFaces();
  std::vector<int> order(NF);
  for (int i = 0; i < NF; ++i) {
    order[i] = i;
  }
  std::stable_sort(order.begin(), order.end(), [this](int i, int j) {
    if (m_DBc[i] != m_DBc[j]) return m_DBc[i] < m_DBc[j];
    if (m_DOwner[i] != m_DOwner[j]) return m_DOwner[i] < m_DOwner[j];
    return m_DNeighbour[i] < m_DNeighbour[j];
  });
  m_FaceOffset.resize(NF + 1);
  m_FaceOffset[0] = 0;
  m_Owner.resize(NF);
  m_Neighbour.resize(NF);
  m_Bc.resize(NF);
  m_FaceEdge.resize(NF);
  m_FaceNodes.clear();
  m_FaceNodes.reserve(m_DNodes.size());
  for (int i = 0; i < NF; ++i) {
    int f = order[i];
    for (int k = m_DOffset[f]; k < m_DOffset[f+1]; ++k) {
      m_FaceNodes.push_back(m_DNodes[k]);
    }
    m_FaceOffset[i+1] = int(m_FaceNodes.size());
    m_Owner[i] = m_DOwner[f];
    m_Neighbour[i] = m_DNeighbour[f];
    m_Bc[i] = m_DBc[f];
    m_FaceEdge[i] = m_DEdge[f];
  }
  std::vector<int>().swap(m_DNodes);
  std::vector<int>().swap(m_DOffset);
  std::vector<int>().swap(m_DOwner);
  std::vector<int>().swap(m_DNeighbour);
  std::vector<int>().swap(m_DBc);
  std::vector<int>().swap(m_DEdge);
}

void Dualiser::operate()
{
  buildCellsAndFaces();
  buildNodeToCell();
  buildEdges();
  if (m_Verbose) {
    cout << "[dual] primal: " << m_Cells.size() << " volume cells, " << m_PFaces.size() << " faces, " << m_EdgeNode2.size() << " edges" << endl;
  }
  findSplitSurface();
  buildSectors();
  // debugging: ENGRID_DUAL_DEBUG_NODE="x,y,z" dumps the cells and faces around the primal node nearest to that point
  {
    QString spec = qgetenv("ENGRID_DUAL_DEBUG_NODE");
    if (!spec.isEmpty()) {
      QStringList v = spec.split(",");
      if (v.size() == 3) {
        vec3_t p(v[0].toDouble(), v[1].toDouble(), v[2].toDouble());
        vtkIdType best = 0;
        double best_d = 1e99;
        for (vtkIdType i = 0; i < m_Grid->GetNumberOfPoints(); ++i) {
          double d = (m_NodeX[i] - p).abs();
          if (d < best_d) { best_d = d; best = i; }
        }
        vtkDataArray *tag = m_Grid->GetCellData()->GetArray("cell_layer_step");
        detail() << "[dual] DEBUG node " << best << " at " << m_NodeX[best] << " (" << best_d << " from the point), "
             << m_DualCellOffset[best+1] - m_DualCellOffset[best] << " sectors" << endl;
        QSet<int> faces_at;
        for (int j = m_N2COffset[best]; j < m_N2COffset[best+1]; ++j) {
          int c = m_N2C[j];
          int t = m_Grid->GetCellType(m_Cells[c]);
          detail() << "[dual]   cell " << c << " " << (t == VTK_TETRA ? "tet" : (t == VTK_WEDGE ? "wedge" : (t == VTK_PYRAMID ? "pyramid" : "other")))
               << " tag " << (tag ? int(tag->GetComponent(m_Cells[c], 0)) : -1) << " sector " << sector(best, c) << " centre " << m_CellCentre[c] << endl;
          for (int k = m_CellFaceOffset[c]; k < m_CellFaceOffset[c+1]; ++k) {
            if (faceContainsNode(m_CellFace[k], best)) faces_at.insert(m_CellFace[k]);
          }
        }
        foreach (int f, faces_at) {
          const pface_t &face = m_PFaces[f];
          detail() << "[dual]   face " << f << " nodes";
          for (int k = 0; k < face.num_nodes; ++k) detail() << " " << m_PFaceNodes[face.first_node + k];
          detail() << " bc " << face.bc << " split_kind " << int(face.split_kind) << " cells " << face.cell1 << " (sector " << sector(best, face.cell1) << ")";
          if (face.cell2 != -1) detail() << " / " << face.cell2 << " (sector " << sector(best, face.cell2) << ")";
          detail() << endl;
        }
      }
    }
  }

  // dual points: cell centroids first (their index is the cell index), then the boundary and split faces
  m_Points = std::move(m_CellCentre);
  std::vector<vec3_t>().swap(m_CellCentre);
  for (size_t f = 0; f < m_PFaces.size(); ++f) {
    if (m_PFaces[f].bc != 0 || m_PFaces[f].split()) {
      m_PFaces[f].point = int(m_Points.size());
      m_Points.push_back(faceCentre(int(f)));
    }
  }
  m_EdgeMidPoint.clear();
  m_NodePoint.clear();
  m_DNodes.clear(); m_DOffset.clear(); m_DOwner.clear(); m_DNeighbour.clear(); m_DBc.clear(); m_DEdge.clear();
  buildColumns();   // crease() asks for the wall node of a column
  m_HingedColumns.clear();
  buildEdgeFaces();
  buildCaps();
  mergeDegenerateSectors();
  {
    // the merge of thin layer cells along their columns; ENGRID_DUAL_CELL_TABLE=path writes every dual cell with its
    // column level, volume, thickness and the reference of the merge (and, with a merge, the table after it as path.merged)
    const QString table = QString(qgetenv("ENGRID_DUAL_CELL_TABLE"));
    if (m_MergeThin > 0 || !table.isEmpty()) {
      if (!table.isEmpty()) {
        layer_info_t L;
        analyseLayerCells(L);
        writeCellTable(table, L);
      }
      if (m_MergeThin > 0) {
        mergeThinLayerCells();
        if (!table.isEmpty() && m_NumMergedCells > 0) {
          layer_info_t L;
          analyseLayerCells(L);
          writeCellTable(table + ".merged", L);
        }
      }
    }
  }
  if (m_SplitConcave) {
    splitConcavePolygons();
  }
  finalise();
  if (m_Verbose) {
    cout << "[dual] dual mesh: " << m_Points.size() << " points, " << m_Owner.size() << " faces, " << m_NumDualCells << " cells, "
         << m_EdgeMidPoint.size() << " feature-edge midpoints, " << m_NodePoint.size() << " corner hubs, "
         << m_NumConcaveSplit << " concave polygons split" << endl;
  }
}

double Dualiser::tetQuality(int i_cell) const
{
  vtkIdType id_cell = m_Cells[i_cell];
  if (m_Grid->GetCellType(id_cell) != VTK_TETRA) {
    return 1.0;
  }
  EG_GET_CELL(id_cell, m_Grid);
  vec3_t x[4];
  for (int i = 0; i < 4; ++i) {
    m_Grid->GetPoint(pts[i], x[i].data());
  }
  double L = 0;
  for (int i = 0; i < 4; ++i) {
    for (int j = i + 1; j < 4; ++j) {
      L = max(L, (x[i] - x[j]).abs());
    }
  }
  vec3_t u = x[1] - x[0], v = x[2] - x[0], w = x[3] - x[0];
  double V = fabs(u*(v.cross(w)))/6.0;
  return 6.0*sqrt(2.0)*V/(L*L*L);
}

// ---------------------------------------------------------------------------------------------------------
// validation
// ---------------------------------------------------------------------------------------------------------

bool Dualiser::validate(double volume_tolerance)
{
  const int NF = numFaces();
  const int NC = numCells();
  QVector<vec3_t> area_sum(NC, vec3_t(0,0,0));
  QVector<double> area_abs(NC, 0.0);
  QVector<double> volume(NC, 0.0);
  QVector<int>    num_faces(NC, 0);
  QVector<vec3_t> apex(NC, vec3_t(0,0,0));
  QVector<int>    num_apex(NC, 0);

  // cell apex = mean of the cell's face centres (inside a star-shaped cell)
  QVector<vec3_t> face_centre(NF);
  for (int i = 0; i < NF; ++i) {
    vec3_t xc(0,0,0);
    for (int j = 0; j < numNodes(i); ++j) {
      xc += m_Points[nodeIndex(i, j)];
    }
    face_centre[i] = (1.0/numNodes(i))*xc;
    apex[owner(i)] += face_centre[i];
    ++num_apex[owner(i)];
    ++num_faces[owner(i)];
    if (neighbour(i) != -1) {
      apex[neighbour(i)] += face_centre[i];
      ++num_apex[neighbour(i)];
      ++num_faces[neighbour(i)];
    }
  }
  for (int c = 0; c < NC; ++c) {
    if (num_apex[c] > 0) {
      apex[c] *= 1.0/num_apex[c];
    }
  }
  // the true centroid of every cell: fan tets (reference point, face centre, edge) summed with their centroids
  {
    QVector<vec3_t> moment(NC, vec3_t(0,0,0));
    QVector<double> vol(NC, 0.0);
    for (int i = 0; i < NF; ++i) {
      const int n = numNodes(i);
      vec3_t xc = face_centre[i];
      int o = owner(i), nb = neighbour(i);
      for (int j = 0; j < n; ++j) {
        vec3_t xp = m_Points[nodeIndex(i, j)], xq = m_Points[nodeIndex(i, (j+1) % n)];
        for (int side = 0; side < 2; ++side) {
          int c = (side == 0) ? o : nb;
          if (c == -1) continue;
          vec3_t r = apex[c];
          vec3_t u = xp - r, v = xq - r, w = xc - r;
          double dv = (u*(v.cross(w)))/6.0;
          if (side == 1) dv = -dv;
          vol[c] += dv;
          moment[c] += dv*0.25*(r + xp + xq + xc);
        }
      }
    }
    for (int c = 0; c < NC; ++c) {
      if (vol[c] > 0) {
        apex[c] = (1.0/vol[c])*moment[c];
      }
    }
    if (m_DebugNode != -1) {
      // the dual faces of the debug node's cells with their volume contribution from the cell's reference point
      for (int c = 0; c < NC; ++c) {
        if (m_CellNode[c] != m_DebugNode) continue;
        detail() << "[dual] DEBUG dual cell " << c << " = node " << m_DebugNode << " sector " << m_CellSector[c] << ": volume " << vol[c] << ", reference point " << apex[c] << endl;
        for (int i = 0; i < NF; ++i) {
          int o = owner(i), nb = neighbour(i);
          if (o != c && nb != c) continue;
          const int n = numNodes(i);
          double dv_face = 0;
          vec3_t r = apex[c];
          for (int j = 0; j < n; ++j) {
            vec3_t xp = m_Points[nodeIndex(i, j)], xq = m_Points[nodeIndex(i, (j+1) % n)];
            vec3_t u = xp - r, v = xq - r, w = face_centre[i] - r;
            double dv = (u*(v.cross(w)))/6.0;
            dv_face += (o == c) ? dv : -dv;
          }
          vec3_t area(0,0,0);
          for (int j = 0; j < n; ++j) {
            vec3_t xp = m_Points[nodeIndex(i, j)], xq = m_Points[nodeIndex(i, (j+1) % n)];
            vec3_t u = xp - face_centre[i], v = xq - face_centre[i];
            area += 0.5*u.cross(v);
          }
          double along_edge = 0;
          int e = m_FaceEdge[i];
          if (e != -1) {
            vtkIdType ea = 0;
            while (m_EdgeOffset[ea+1] <= e) ++ea;
            vec3_t d = m_NodeX[m_EdgeNode2[e]] - m_NodeX[ea];
            along_edge = (area.abs() > 0 && d.abs() > 0) ? (area*d)/(area.abs()*d.abs()) : 0;
          }
          vec3_t to_face = face_centre[i] - r;
          double outward = (area.abs() > 0 && to_face.abs() > 0) ? (area*to_face)/(area.abs()*to_face.abs()) : 0;
          detail() << "[dual]     face " << i << " (" << n << " points, bc " << boundaryCode(i) << ", " << (o == c ? "owner" : "neighbour") << ", other cell " << (o == c ? nb : o)
               << ", primal edge " << m_FaceEdge[i] << ") centre " << face_centre[i] << " volume " << dv_face
               << "; area " << area.abs() << ", normal . edge direction " << along_edge << ", normal . (centre - ref point) " << outward << endl;
          for (int j = 0; j < n; ++j) detail() << "[dual]         point " << nodeIndex(i, j) << " " << m_Points[nodeIndex(i, j)] << endl;
        }
      }
    }
  }

  QVector<int> bad_faces;
  QMap<int,double> dual_bc_volume;
  int num_bad_faces = 0;        // faces with a negative sub-tet from the owner or the neighbour apex
  int num_neg_subtets = 0;
  double min_subtet = 1e99;     // minimal sub-tet volume over the cell volume
  int num_degenerate_faces = 0;
  int num_small_faces = 0;
  QVector<double> min_subtet_cell(NC, 1e99);

  // per-cell topological closure: every polygon edge once in each direction -- checked per cell over its faces
  // (cell -> faces in CSR form, one reusable buffer of directed edges), no per-cell hash
  int num_topo_open = 0;
  {
    std::vector<int> c2f_offset(NC + 1, 0), c2f;
    for (int i = 0; i < NF; ++i) {
      ++c2f_offset[owner(i) + 1];
      if (neighbour(i) != -1) ++c2f_offset[neighbour(i) + 1];
    }
    for (int c = 0; c < NC; ++c) c2f_offset[c+1] += c2f_offset[c];
    c2f.assign(c2f_offset[NC], -1);
    std::vector<int> fill(c2f_offset.begin(), c2f_offset.end() - 1);
    for (int i = 0; i < NF; ++i) {
      c2f[fill[owner(i)]++] = i;
      if (neighbour(i) != -1) c2f[fill[neighbour(i)]++] = i;
    }
    std::vector<std::pair<qint64,int> > edges;
    for (int c = 0; c < NC; ++c) {
      edges.clear();
      for (int k = c2f_offset[c]; k < c2f_offset[c+1]; ++k) {
        int i = c2f[k];
        int dir_sign = (owner(i) == c) ? 1 : -1;
        const int n = numNodes(i);
        for (int j = 0; j < n; ++j) {
          int p = nodeIndex(i, j), q = nodeIndex(i, (j+1) % n);
          qint64 key = (qint64(min(p,q)) << 32) | qint64(max(p,q));
          edges.push_back(std::make_pair(key, (p < q ? 1 : -1)*dir_sign));
        }
      }
      std::sort(edges.begin(), edges.end());
      bool open = false;
      for (size_t e = 0; e < edges.size(); ) {
        size_t e2 = e; int sum = 0;
        while (e2 < edges.size() && edges[e2].first == edges[e].first) { sum += edges[e2].second; ++e2; }
        if (sum != 0 || e2 - e != 2) { open = true; break; }
        e = e2;
      }
      if (open) ++num_topo_open;
    }
  }

  for (int i = 0; i < NF; ++i) {
    const int n = numNodes(i);
    if (n < 3) {
      ++num_degenerate_faces;
      continue;
    }
    vec3_t xc = face_centre[i];
    vec3_t n_face(0,0,0);
    double a_face = 0;
    int o = owner(i), nb = neighbour(i);
    bool bad = false;
    for (int j = 0; j < n; ++j) {
      int p = nodeIndex(i, j), q = nodeIndex(i, (j+1) % n);
      if (p == q) {
        ++num_degenerate_faces;
      }
      vec3_t xp = m_Points[p], xq = m_Points[q];
      vec3_t u = xp - xc;
      vec3_t w = xq - xc;
      vec3_t tri = 0.5*u.cross(w);
      n_face += tri;
      a_face += tri.abs();
      // divergence-theorem volume contribution of the triangle (xc, xp, xq)
      double dv = (xc*(xp.cross(xq)))/6.0;
      volume[o] += dv;
      if (nb != -1) volume[nb] -= dv;
      // sub-tets from the apices
      double v_o = tri*(xc - apex[o])/3.0;
      if (v_o <= 0) { ++num_neg_subtets; bad = true; }
      min_subtet_cell[o] = min(min_subtet_cell[o], v_o);
      if (nb != -1) {
        double v_n = -1.0*(tri*(xc - apex[nb]))/3.0;
        if (v_n <= 0) { ++num_neg_subtets; bad = true; }
        min_subtet_cell[nb] = min(min_subtet_cell[nb], v_n);
      }
    }
    if (bad) { ++num_bad_faces; bad_faces.append(i); }
    if (nb == -1) dual_bc_volume[boundaryCode(i)] += (xc*n_face)/3.0;
    if (a_face > 0 && n_face.abs() < 0.5*a_face) {
      ++num_small_faces;   // strongly folded polygon
    }
    area_sum[o] += n_face;
    area_abs[o] += a_face;
    if (nb != -1) {
      area_sum[nb] -= n_face;
      area_abs[nb] += a_face;
    }
  }

  int num_open_cells = 0, num_neg_volume = 0, num_few_faces = 0, num_empty = 0;
  double max_closure = 0, total_volume = 0, min_volume = 1e99;
  for (int c = 0; c < NC; ++c) {
    if (num_faces[c] == 0) { ++num_empty; continue; }
    if (num_faces[c] < 4) ++num_few_faces;
    double closure = (area_abs[c] > 0) ? area_sum[c].abs()/area_abs[c] : 0;
    max_closure = max(max_closure, closure);
    if (closure > 1e-8) ++num_open_cells;
    total_volume += volume[c];
    min_volume = min(min_volume, volume[c]);
    if (volume[c] <= 0) ++num_neg_volume;
    if (volume[c] > 0) {
      min_subtet = min(min_subtet, min_subtet_cell[c]/volume[c]);
    }
  }

  // primal volume from its boundary (planar faces, exact)
  double primal_volume = 0;
  QSet<int> primal_bcs;
  QMap<int,double> primal_bc_volume;
  QMap<int,vec3_t> bc_normal_sum;
  QMap<int,double> bc_area_sum;
  for (size_t fi = 0; fi < m_PFaces.size(); ++fi) {
    const pface_t &f = m_PFaces[fi];
    if (f.bc != 0) {
      vec3_t x = faceCentre(int(fi)), n = faceNormal(int(fi));
      primal_volume += (x*n)/3.0;
      primal_bc_volume[f.bc] += (x*n)/3.0;
      primal_bcs.insert(f.bc);
      bc_normal_sum[f.bc] += n;
      bc_area_sum[f.bc] += n.abs();
    }
  }
  // a planar patch: the dual caps tile it exactly; on a curved patch the caps are chords inside the primal triangles
  int num_planar_mismatch = 0;
  double max_curved_diff = 0;
  foreach (int bc, primal_bcs) {
    bool planar = bc_normal_sum[bc].abs() > (1.0 - 1e-9)*bc_area_sum[bc];
    double diff = fabs(dual_bc_volume.value(bc, 0.0) - primal_bc_volume[bc]);
    if (planar) {
      if (diff > 1e-9*max(1.0, fabs(primal_bc_volume[bc]))) ++num_planar_mismatch;
    } else {
      max_curved_diff = max(max_curved_diff, diff/max(1e-300, fabs(primal_volume)));
    }
  }
  QSet<int> dual_bcs;
  foreach (int bc, m_BCs) dual_bcs.insert(bc);
  bool bcs_ok = (primal_bcs == dual_bcs);
  double dv_rel = fabs(total_volume - primal_volume)/max(1e-300, fabs(primal_volume));

  cout << "[dual] validation of " << NC << " cells, " << NF << " faces, " << totalNumNodes() << " points" << endl;
  cout << "[dual]   cells: empty " << num_empty << ", fewer than 4 faces " << num_few_faces
       << ", geometrically open (|sum of area vectors| > 1e-8 of the area) " << num_open_cells << " (max " << max_closure << ")"
       << ", topologically open " << num_topo_open << ", non-positive volume " << num_neg_volume << endl;
  if (m_Verbose && (num_open_cells > 0 || num_topo_open > 0)) {
    detail() << "[dual]   open cells (first 10): cell = node/sector, faces, closure, and the unmatched polygon edges (point ids)" << endl;
    int shown = 0;
    for (int c = 0; c < NC && shown < 10; ++c) {
      double closure = (area_abs[c] > 0) ? area_sum[c].abs()/area_abs[c] : 0;
      bool open = closure > 1e-8;
      if (!open) continue;
      QStringList unmatched;
      ++shown;
      const vtkIdType node = m_CellNode[c];
      vec3_t x;
      m_Grid->GetPoint(node, x.data());
      detail() << "[dual]     cell " << c << " = node " << node << " sector " << m_CellSector[c] << " of " << m_DualCellOffset[node+1] - m_DualCellOffset[node]
           << " at " << x << ", " << num_faces[c] << " faces, closure " << closure << ", unmatched: " << qPrintable(unmatched.join(" ")) << endl;
    }
  }
  if (m_Verbose && num_neg_volume > 0) {
    detail() << "[dual]   cells with a non-positive volume (first 10): cell = node/sector, position, volume, faces" << endl;
    int shown = 0;
    for (int c = 0; c < NC && shown < 10; ++c) {
      if (volume[c] > 0) continue;
      ++shown;
      const vtkIdType node = m_CellNode[c];
      vec3_t x;
      m_Grid->GetPoint(node, x.data());
      detail() << "[dual]     cell " << c << " = node " << node << " sector " << m_CellSector[c] << " of " << m_DualCellOffset[node+1] - m_DualCellOffset[node]
           << " at " << x << ", volume " << volume[c] << ", " << num_faces[c] << " faces" << endl;
    }
  }
  cout << "[dual]   faces: degenerate " << num_degenerate_faces << ", folded (|area vector| < half the triangle areas) " << num_small_faces
       << ", with a non-positive sub-tet " << num_bad_faces << " (" << num_neg_subtets << " sub-tets)" << endl;
  cout << "[dual]   (sub-tets from the true volume centroid of each cell) min sub-tet volume / cell volume " << min_subtet << ", min cell volume " << min_volume << endl;
  cout << "[dual]   volume: dual " << total_volume << ", primal " << primal_volume << ", relative difference " << dv_rel
       << (dv_rel > volume_tolerance ? "  <-- above tolerance" : "") << endl;
  cout << "[dual]   enclosed volume per boundary code (primal triangles vs dual caps; p = planar patch, exact match required):";
  foreach (int bc, primal_bcs) {
    bool planar = bc_normal_sum[bc].abs() > (1.0 - 1e-9)*bc_area_sum[bc];
    cout << "  " << bc << (planar ? "p" : "") << ": " << primal_bc_volume[bc] << " / " << dual_bc_volume.value(bc, 0.0);
  }
  cout << endl;
  cout << "[dual]   planar patches with a volume mismatch: " << num_planar_mismatch << "; curved patches: max chordal difference "
       << max_curved_diff << " of the volume (the caps' vertices lie on the primal triangles)" << endl;
  if (m_Verbose && !bad_faces.isEmpty()) {
    detail() << "[dual]   faces with a non-positive sub-tet (first 20): dual face, nodes, primal edge (a,b), edge length, ring size, min tet quality in the ring" << endl;
    ring_t ring;
    for (qsizetype j = 0; j < min(qsizetype(20), bad_faces.size()); ++j) {
      int i = bad_faces[j];
      int e = m_FaceEdge[i];
      detail() << "[dual]     face " << i << " (" << numNodes(i) << " nodes, bc " << boundaryCode(i) << ")";
      if (e == -1) {
        detail() << " cap at " << face_centre[i] << endl;
      } else {
        vtkIdType a = 0;
        while (m_EdgeOffset[a+1] <= e) ++a;
        vtkIdType b = m_EdgeNode2[e];
        edgeRing(a, b, ring);
        double q = 1e99;
        int num_tets = 0;
        foreach (int c, ring.cells) {
          q = min(q, tetQuality(c));
          if (m_Grid->GetCellType(m_Cells[c]) == VTK_TETRA) ++num_tets;
        }
        vec3_t xa, xb;
        m_Grid->GetPoint(a, xa.data());
        m_Grid->GetPoint(b, xb.data());
        detail() << " edge (" << a << "," << b << ") length " << (xb - xa).abs() << " at " << 0.5*(xa + xb)
             << ", ring " << ring.cells.size() << " cells (" << num_tets << " tets" << (ring.closed ? ", closed" : ", open") << "), min tet quality " << q << endl;
      }
      int cells_of_face[2] = { owner(i), neighbour(i) };
      for (int side = 0; side < 2; ++side) {
        int c = cells_of_face[side];
        if (c == -1) continue;
        const vtkIdType node = m_CellNode[c];
        vec3_t x;
        m_Grid->GetPoint(node, x.data());
        detail() << "[dual]       " << (side == 0 ? "owner" : "neighbour") << " cell " << c << " = node " << node << " sector " << m_CellSector[c]
             << " of " << m_DualCellOffset[node+1] - m_DualCellOffset[node] << " at " << x << ", centroid " << apex[c] << ", volume " << volume[c]
             << ", " << num_faces[c] << " faces" << endl;
      }
    }
  }
  cout << "[dual]   boundary codes: " << (bcs_ok ? "all primal codes present on the dual boundary and no others" : "MISMATCH between primal and dual") << endl;
  // the verdict: the invariants a solver relies on -- every cell closed, every volume positive, no degenerate face,
  // the patches and the volume matching the primal. A face whose sub-tet from the cell's centroid is non-positive is
  // the crease residual over sliver tets next to split nodes (decision 2026-10-14: accepted at the gate, to be treated
  // in the export); it is reported as quality, not as a failure
  // the total volume may differ from the primal's by the chord of the caps on curved patches (their vertices lie on
  // the primal triangles, their centres inside the curve): a warning when the curved patches explain it
  bool volume_ok = dv_rel <= volume_tolerance || dv_rel <= max_curved_diff + volume_tolerance;
  bool ok = (num_empty == 0 && num_few_faces == 0 && num_open_cells == 0 && num_topo_open == 0 && num_neg_volume == 0
             && num_degenerate_faces == 0 && num_planar_mismatch == 0 && volume_ok && bcs_ok);
  m_NumResidualFaces = num_bad_faces;
  cout << "[dual] validation " << (ok ? "PASSED" : "FAILED") << " (closure, volumes, patches)";
  if (volume_ok && dv_rel > volume_tolerance) cout << "; WARNING: the volume differs from the primal by " << dv_rel << " of itself, the chord of the caps on curved patches";
  if (num_bad_faces > 0) cout << "; WARNING: " << num_bad_faces << " faces with a non-positive sub-tet from the cell centroid (the crease residual, a quality warning, not a failure)";
  cout << endl;
  return ok;
}
