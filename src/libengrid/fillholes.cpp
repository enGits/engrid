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

#include "fillholes.h"
#include "guimainwindow.h"

#include <QHash>

FillHoles::FillHoles() : SurfaceOperation()
{
  EG_TYPENAME;
  m_MaxLoopEdges = 100;
  m_NumFilled    = 0;
  m_NumLeft      = 0;
  m_NumTriangles = 0;
}

void FillHoles::collectLoops(QList<QVector<vtkIdType> > &loops, QList<int> &codes, QList<QVector<vtkIdType> > &open_chains)
{
  typedef QPair<vtkIdType, vtkIdType> edge_t;
  EG_VTKDCC(vtkIntArray, cell_code, m_Grid, "cell_code");
  QVector<vtkIdType> faces;
  getAllSurfaceCells(faces, m_Grid);

  // faces per undirected edge, and the direction the (single) face gives a boundary edge
  QHash<edge_t, int>       count;
  QHash<edge_t, edge_t>    directed;    // undirected key -> (a, b) as traversed by its face
  QHash<edge_t, int>       edge_code;
  foreach (vtkIdType id_face, faces) {
    EG_GET_CELL(id_face, m_Grid);
    for (int i = 0; i < num_pts; ++i) {
      vtkIdType a = pts[i];
      vtkIdType b = pts[(i + 1) % num_pts];
      if (a == b) {
        continue;
      }
      edge_t key(min(a, b), max(a, b));
      count[key] = count.value(key, 0) + 1;
      directed[key]  = edge_t(a, b);
      edge_code[key] = cell_code->GetValue(id_face);
    }
  }
  // the boundary edges as a map "from node -> to node" (the direction the face traverses them)
  QHash<vtkIdType, vtkIdType> next;
  QHash<vtkIdType, int>       next_code;
  int num_boundary = 0;
  for (auto i = count.begin(); i != count.end(); ++i) {
    if (i.value() == 1) {
      edge_t d = directed[i.key()];
      if (next.contains(d.first)) {
        // two boundary edges leave the same node: a pinched rim; both chains end here and are reported open
        next[d.first] = -1;
      } else {
        next[d.first]      = d.second;
        next_code[d.first] = edge_code[i.key()];
      }
      ++num_boundary;
    }
  }
  QSet<vtkIdType> used;
  for (auto i = next.begin(); i != next.end(); ++i) {
    vtkIdType start = i.key();
    if (used.contains(start) || i.value() < 0) {
      continue;
    }
    QVector<vtkIdType> chain;
    QMap<int, int> code_count;
    vtkIdType n = start;
    bool closed = false;
    while (true) {
      chain.append(n);
      used.insert(n);
      vtkIdType m = next.value(n, -1);
      if (m < 0) {
        break;
      }
      code_count[next_code[n]] += 1;
      if (m == start) {
        closed = true;
        break;
      }
      if (used.contains(m)) {
        break;
      }
      n = m;
    }
    if (closed) {
      loops.append(chain);
      int best_code = -1, best_count = -1;
      for (auto c = code_count.begin(); c != code_count.end(); ++c) {
        if (c.value() > best_count) {
          best_count = c.value();
          best_code  = c.key();
        }
      }
      codes.append(best_code);
    } else {
      open_chains.append(chain);
    }
  }
}

bool FillHoles::triangulateLoop(const QVector<vtkIdType> &loop, QList<QVector<vtkIdType> > &triangles, double &area)
{
  // the rim is followed in the direction the surrounding faces give it; a filling triangle must run the shared
  // edge the other way round, so the polygon is the reversed loop
  int N = loop.size();
  QVector<vec3_t> x(N);
  for (int i = 0; i < N; ++i) {
    m_Grid->GetPoint(loop[N - 1 - i], x[i].data());
  }
  QVector<vtkIdType> poly(N);
  for (int i = 0; i < N; ++i) {
    poly[i] = loop[N - 1 - i];
  }
  // Newell's normal of the polygon = the normal the filling triangles should have on average
  vec3_t n(0, 0, 0);
  for (int i = 0; i < N; ++i) {
    vec3_t a = x[i];
    vec3_t b = x[(i + 1) % N];
    n[0] += (a[1] - b[1])*(a[2] + b[2]);
    n[1] += (a[2] - b[2])*(a[0] + b[0]);
    n[2] += (a[0] - b[0])*(a[1] + b[1]);
  }
  area = 0.5*n.abs();
  if (area <= 0) {
    return false;
  }
  n.normalise();
  // 2D coordinates in the mean plane
  vec3_t u = GeometryTools::orthogonalVector(n);
  u.normalise();
  vec3_t v = n.cross(u);
  QVector<double> px(N), py(N);
  for (int i = 0; i < N; ++i) {
    px[i] = x[i]*u;
    py[i] = x[i]*v;
  }
  QList<int> idx;
  for (int i = 0; i < N; ++i) {
    idx.append(i);
  }
  auto cross2 = [&](int a, int b, int c) {
    return (px[b] - px[a])*(py[c] - py[a]) - (py[b] - py[a])*(px[c] - px[a]);
  };
  auto inside = [&](int a, int b, int c, int p) {
    double d1 = cross2(a, b, p), d2 = cross2(b, c, p), d3 = cross2(c, a, p);
    bool has_neg = (d1 < 0) || (d2 < 0) || (d3 < 0);
    bool has_pos = (d1 > 0) || (d2 > 0) || (d3 > 0);
    return !(has_neg && has_pos);
  };
  int guard = 0;
  while (idx.size() > 3 && guard < 10*N) {
    bool clipped = false;
    for (int k = 0; k < idx.size(); ++k) {
      int a = idx[(k + idx.size() - 1) % idx.size()];
      int b = idx[k];
      int c = idx[(k + 1) % idx.size()];
      if (cross2(a, b, c) <= 0) {
        continue;   // a reflex corner (the polygon runs counter-clockwise around n)
      }
      bool ear = true;
      foreach (int p, idx) {
        if (p != a && p != b && p != c && inside(a, b, c, p)) {
          ear = false;
          break;
        }
      }
      if (ear) {
        QVector<vtkIdType> tri(3);
        tri[0] = poly[a]; tri[1] = poly[b]; tri[2] = poly[c];
        triangles.append(tri);
        idx.removeAt(k);
        clipped = true;
        break;
      }
    }
    if (!clipped) {
      return false;   // no ear: a self-intersecting or degenerate rim
    }
    ++guard;
  }
  if (idx.size() == 3) {
    QVector<vtkIdType> tri(3);
    tri[0] = poly[idx[0]]; tri[1] = poly[idx[1]]; tri[2] = poly[idx[2]];
    triangles.append(tri);
  }
  return idx.size() == 3;
}

void FillHoles::operate()
{
  m_NumFilled = m_NumLeft = m_NumTriangles = 0;
  QList<QVector<vtkIdType> > loops, open_chains;
  QList<int> codes;
  collectLoops(loops, codes, open_chains);
  if (loops.isEmpty() && open_chains.isEmpty()) {
    cout << "fill holes: the surface is closed, nothing to fill" << endl;
    return;
  }
  QList<QVector<vtkIdType> > new_tris;
  QList<int> new_codes;
  for (int l = 0; l < loops.size(); ++l) {
    const QVector<vtkIdType> &loop = loops[l];
    QString name = GuiMainWindow::pointer()->getBC(codes[l]).getName();
    if (loop.size() > m_MaxLoopEdges) {
      cout << "fill holes: a rim of " << loop.size() << " edges in '" << qPrintable(name) << "' is longer than the limit of "
           << m_MaxLoopEdges << " -- a missing part rather than a hole; left open" << endl;
      ++m_NumLeft;
      continue;
    }
    QList<QVector<vtkIdType> > tris;
    double area;
    if (!triangulateLoop(loop, tris, area)) {
      cout << "fill holes: a rim of " << loop.size() << " edges in '" << qPrintable(name) << "' cannot be triangulated in its mean plane; left open" << endl;
      ++m_NumLeft;
      continue;
    }
    double perimeter = 0;
    for (int i = 0; i < loop.size(); ++i) {
      vec3_t a, b;
      m_Grid->GetPoint(loop[i], a.data());
      m_Grid->GetPoint(loop[(i + 1) % loop.size()], b.data());
      perimeter += (a - b).abs();
    }
    cout << "fill holes: rim of " << loop.size() << " edges in '" << qPrintable(name) << "' (perimeter " << perimeter << ", area " << area
         << ") closed with " << tris.size() << " triangles" << endl;
    foreach (QVector<vtkIdType> tri, tris) {
      new_tris.append(tri);
      new_codes.append(codes[l]);
    }
    ++m_NumFilled;
  }
  foreach (QVector<vtkIdType> chain, open_chains) {
    cout << "fill holes: an open chain of " << chain.size() << " boundary nodes does not close (a pinched or branching rim); left as it is" << endl;
    ++m_NumLeft;
  }
  if (new_tris.isEmpty()) {
    return;
  }
  // append the triangles to the grid
  EG_VTKSP(vtkUnstructuredGrid, new_grid);
  allocateGrid(new_grid, m_Grid->GetNumberOfCells() + new_tris.size(), m_Grid->GetNumberOfPoints());
  makeCopyNoAlloc(m_Grid, new_grid);
  EG_VTKDCC(vtkIntArray, cell_code, new_grid, "cell_code");
  EG_VTKDCC(vtkIntArray, orgdir, new_grid, "cell_orgdir");
  EG_VTKDCC(vtkIntArray, voldir, new_grid, "cell_voldir");
  EG_VTKDCC(vtkIntArray, curdir, new_grid, "cell_curdir");
  for (int i = 0; i < new_tris.size(); ++i) {
    vtkIdType pts[3] = { new_tris[i][0], new_tris[i][1], new_tris[i][2] };
    vtkIdType id_cell = new_grid->InsertNextCell(VTK_TRIANGLE, 3, pts);
    cell_code->SetValue(id_cell, new_codes[i]);
    orgdir->SetValue(id_cell, 0);
    voldir->SetValue(id_cell, 0);
    curdir->SetValue(id_cell, 0);
  }
  makeCopy(new_grid, m_Grid);
  m_NumTriangles = new_tris.size();
  cout << "fill holes: " << m_NumFilled << " hole(s) closed with " << m_NumTriangles << " triangles, " << m_NumLeft << " rim(s) left open" << endl;
}
