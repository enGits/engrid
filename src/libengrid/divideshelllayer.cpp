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
#include "divideshelllayer.h"
#include "guimainwindow.h"
#include "geometrytools.h"

#include <vtkCellData.h>
#include <vtkPointData.h>

#include <QElapsedTimer>
#include <QFileInfo>
#include <QTextStream>

#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <map>

using namespace GeometryTools;

DivideShellLayer::DivideShellLayer()
{
  EG_TYPENAME;
  m_NumLayersMax = 0;
}

std::vector<double> DivideShellLayer::recipe(double y0, double s, int N, bool dual)
{
  std::vector<double> yn(std::max(N, 1), 0.0);
  if (dual) {
    // y_spacing.py (Oliver, 2026-10-22): the dual cells y0, y0 s, y0 s^2, .. -- the dual faces are their sums and the
    // nodes follow by reflection about the faces (the prism layers alternate: 2 y0, 2 (s - 1) y0, ..)
    std::vector<double> yd(std::max(N - 1, 1));
    double D = y0;
    yd[0] = D;
    for (int i = 1; i < N - 1; ++i) { D *= s; yd[i] = yd[i-1] + D; }
    for (int i = 0; i < N - 1; ++i) yn[i+1] = 2*yd[i] - yn[i];
  } else {
    // direct: the first layer y0, every next layer x s
    double h = y0;
    for (int i = 0; i < N - 1; ++i, h *= s) yn[i+1] = yn[i] + h;
  }
  return yn;
}

std::vector<double> DivideShellLayer::levels(double H, double y0, double s, int N, double &s_col, double &y0_col) const
{
  const bool dual = m_Params.dualSpacing;
  auto total = [&](double s) { return height(y0, s, N, dual); };
  s_col  = s;
  y0_col = y0;
  std::vector<double> y;
  const double s_min = dual ? 1.1 : 1.0;   // the geometric dual degenerates at s = 1 (every second layer zero): s stays above 1.1, y0 gives way below
  if (total(s_min) >= H) {
    // not even the smallest s fits: the wall cell gives way, the count does not
    s_col  = s_min;
    y0_col = y0*H/total(s_min);
    y      = recipe(y0_col, s_min, N, dual);
  } else {
    // s re-fitted so that the N - 1 layers end on the shell with y0 kept (monotone in s: bisection)
    double s_lo = s_min, s_hi = std::max(2.0, s);
    while (total(s_hi) < H && s_hi < 1e3) s_hi *= 2;
    for (int k = 0; k < 60; ++k) {
      double s_mid = 0.5*(s_lo + s_hi);
      if (total(s_mid) < H) s_lo = s_mid; else s_hi = s_mid;
    }
    s_col = 0.5*(s_lo + s_hi);
    y     = recipe(y0_col, s_col, N, dual);
  }
  // the last interface exactly on the shell (the fit leaves a rounding residual)
  double scale = y.back() > 0 ? H/y.back() : 1.0;
  for (double &v : y) v *= scale;
  y.back() = H;
  return y;
}

std::vector<double> DivideShellLayer::levelsVariable(double H, double y0, double s, double &y0_col, double &last_scale, int n_forced) const
{
  const int n_cap = n_forced > 0 ? std::max(1, std::min(n_forced, m_Params.maxLayers)) : std::max(1, m_Params.maxLayers);
  std::vector<double> yn = recipe(y0, s, n_cap + 1, m_Params.dualSpacing);   // nodes 0 .. n_cap
  y0_col = y0;
  last_scale = 1.0;
  if (yn[1] >= H) {
    // the column is shorter than the first layer: one layer, the wall cell gives way
    y0_col = y0*H/yn[1];
    return std::vector<double>{0.0, H};
  }
  // the largest count whose stack fits; one more if the remainder is more than half the next layer (a last layer
  // shorter than the recipe's, down to half, rather than the one below longer)
  int n = 1;
  while (n < n_cap && yn[n + 1] <= H) ++n;
  if (n < n_cap && H - yn[n] > 0.5*(yn[n + 1] - yn[n])) ++n;
  if (n_forced > 0) n = std::min(n, n_forced);   // a column held at its neighbours' count: the last layers stretch
  // the last min(n, 3) layers scaled by one factor so that the stack ends on the shell
  std::vector<double> y(yn.begin(), yn.begin() + n + 1);
  int m = std::min(n, 3);
  double span = yn[n] - yn[n - m];
  last_scale = span > 0 ? (H - yn[n - m])/span : 1.0;
  for (int k = n - m + 1; k <= n; ++k) y[k] = yn[n - m] + (yn[k] - yn[n - m])*last_scale;
  y[n] = H;
  return y;
}

double DivideShellLayer::heightToSize(double y0, double s, bool dual, double size, int max_layers, int *n_layers)
{
  std::vector<double> yn = recipe(y0, s, std::max(2, max_layers + 1), dual);
  int n = int(yn.size()) - 1;
  for (int k = 1; k <= n; ++k) {
    // the cell at layer k: the layer itself, or with the dual spacing the dual cell of node k (half the layers below and above)
    double cell = (dual && k < n) ? 0.5*(yn[k + 1] - yn[k - 1]) : yn[k] - yn[k - 1];
    if (cell >= size) {
      int kk = (dual && k < n) ? k + 1 : k;   // the dual cell of node k is complete when the stack ends at node k + 1
      if (n_layers) *n_layers = kk;
      return yn[kk];
    }
  }
  if (n_layers) *n_layers = n;
  return yn[n];
}

void DivideShellLayer::operate()
{
  QString report;
  QTextStream out(&report);
  QElapsedTimer timer;
  timer.start();
  if (m_Params.y0 <= 0 || m_Params.s < 1 || (m_Params.N != 0 && m_Params.N < 2)) {
    EG_ERR_RETURN("divide layer: the recipe needs y0 > 0, s >= 1 and N = 0 (as many layers as the column takes) or N >= 2");
  }

  //
  // the columns: every wedge maps its base nodes to its top nodes
  //
  const vtkIdType n_old = m_Grid->GetNumberOfPoints();
  std::vector<vtkIdType> wedges;
  std::map<vtkIdType, vtkIdType> top_of;
  for (vtkIdType id_cell = 0; id_cell < m_Grid->GetNumberOfCells(); ++id_cell) {
    if (m_Grid->GetCellType(id_cell) != VTK_WEDGE) continue;
    wedges.push_back(id_cell);
    EG_GET_CELL(id_cell, m_Grid);
    for (int k = 0; k < 3; ++k) {
      auto it = top_of.find(pts[k]);
      if (it != top_of.end() && it->second != pts[k+3]) {
        EG_ERR_RETURN(QString("divide layer: node %1 is the base of two different columns -- not a one-layer prism grid").arg(pts[k]));
      }
      top_of[pts[k]] = pts[k+3];
    }
  }
  if (wedges.empty()) {
    EG_ERR_RETURN("divide layer: the grid has no wedges");
  }
  std::vector<vtkIdType> walls;
  walls.reserve(top_of.size());
  for (auto &p : top_of) walls.push_back(p.first);
  std::map<vtkIdType, int> col_of;
  for (size_t i = 0; i < walls.size(); ++i) col_of[walls[i]] = int(i);
  const int n_col = int(walls.size());
  std::vector<std::vector<std::array<int,2> > > col_tris(n_col);   // per column: the other two columns of every wall triangle it is in
  for (vtkIdType w : wedges) {
    EG_GET_CELL(w, m_Grid);
    int c[3] = { col_of[pts[0]], col_of[pts[1]], col_of[pts[2]] };
    for (int k = 0; k < 3; ++k) col_tris[c[k]].push_back({ c[(k + 1) % 3], c[(k + 2) % 3] });
  }

  //
  // the levels of every column: y0, s and N from the fields (the parameters where a field is missing); N = 0 lays the
  // recipe out and takes as many layers as fit, N >= 2 re-fits s so that N - 1 layers end on the shell
  //
  vtkDataArray *y0_field = m_Params.y0Array.isEmpty() ? NULL : m_Grid->GetPointData()->GetArray(qPrintable(m_Params.y0Array));
  vtkDataArray *s_field  = m_Params.sArray.isEmpty()  ? NULL : m_Grid->GetPointData()->GetArray(qPrintable(m_Params.sArray));
  vtkDataArray *n_field  = m_Params.nArray.isEmpty()  ? NULL : m_Grid->GetPointData()->GetArray(qPrintable(m_Params.nArray));
  std::vector<double> H(n_col);
  std::vector<vec3_t> x0(n_col), u(n_col);
  for (int i = 0; i < n_col; ++i) {
    vec3_t a, b;
    m_Grid->GetPoint(walls[i], a.data());
    m_Grid->GetPoint(top_of[walls[i]], b.data());
    x0[i] = a;
    u[i] = b - a;
    H[i] = u[i].abs();
    if (H[i] > 1e-300) u[i] *= 1.0/H[i];
  }
  std::vector<std::vector<double> > y(n_col);
  std::vector<int> n_layers(n_col, 0), n_in(n_col, m_Params.N);
  std::vector<double> s_col(n_col), y0_col(n_col), y0_in(n_col), s_in(n_col, m_Params.s), last_scale(n_col, 1.0), n_layers_d(n_col), n_in_d;
  long n_new_nodes = 0;
  int n_squeezed = 0, n_variable = 0;
  double squeeze_min = 1.0;
  for (int i = 0; i < n_col; ++i) {
    y0_in[i] = y0_field ? y0_field->GetComponent(walls[i], 0) : m_Params.y0;
    if (y0_in[i] <= 0) y0_in[i] = m_Params.y0;
    if (s_field) s_in[i] = s_field->GetComponent(walls[i], 0);
    if (s_in[i] < 1) s_in[i] = m_Params.s;
    if (n_field) n_in[i] = int(n_field->GetComponent(walls[i], 0) + 0.5);
    if (n_in[i] < 0 || n_in[i] == 1) n_in[i] = m_Params.N;
    if (n_in[i] == 0) {
      y[i] = levelsVariable(H[i], y0_in[i], s_in[i], y0_col[i], last_scale[i]);
      s_col[i] = s_in[i];
      ++n_variable;
    } else {
      y[i] = levels(H[i], y0_in[i], s_in[i], n_in[i], s_col[i], y0_col[i]);
      n_in_d.push_back(n_in[i]);
    }
    n_layers[i] = int(y[i].size()) - 1;
    n_layers_d[i] = n_layers[i];
    n_new_nodes += n_layers[i] - 1;
    if (y0_col[i] < y0_in[i]) { ++n_squeezed; squeeze_min = std::min(squeeze_min, y0_col[i]/y0_in[i]); }
  }
  const bool uniform  = (n_variable == 0 && std::all_of(n_in.begin(), n_in.end(), [&](int n) { return n == n_in[0]; }));   // one N everywhere: no steps
  int n_peaks = 0;
  if (!uniform) {
    // every column's top level must hold a prism: a column with more layers than both other columns of every wall
    // triangle around it ends in a flat tent of pyramids and tetrahedra, and the dual of its top node is a degenerate
    // sliver (the knife: four peak nodes and a ridge node with a negative volume, 2026-10-22). Such a column is held
    // at the largest count that one of its triangles supports, min of the other two columns; repeated until stable,
    // since holding one column can lower the count a neighbour's triangle supports. A column with a uniform count
    // (N from its patch's rule) is re-fitted to the smaller count
    for (int pass = 0; pass < 20; ++pass) {
      int n_changed = 0;
      for (int i = 0; i < n_col; ++i) {
        if (col_tris[i].empty()) continue;
        int cap = 0;
        for (const std::array<int,2> &t : col_tris[i]) cap = std::max(cap, std::min(n_layers[t[0]], n_layers[t[1]]));
        if (n_layers[i] > cap) {
          n_new_nodes -= n_layers[i] - 1;
          if (n_in[i] == 0) y[i] = levelsVariable(H[i], y0_in[i], s_in[i], y0_col[i], last_scale[i], cap);
          else              y[i] = levels(H[i], y0_in[i], s_in[i], cap + 1, s_col[i], y0_col[i]);
          n_layers[i] = int(y[i].size()) - 1;
          n_layers_d[i] = n_layers[i];
          n_new_nodes += n_layers[i] - 1;
          ++n_changed;
        }
      }
      n_peaks += n_changed;
      if (n_changed == 0) break;
    }
  }
  int n_max = 0;
  for (int i = 0; i < n_col; ++i) n_max = std::max(n_max, n_layers[i]);
  m_NumLayersMax = n_max;
  auto pct = [](std::vector<double> v, double p) { if (v.empty()) return 0.0; std::sort(v.begin(), v.end()); return v[std::min(v.size() - 1, size_t(p*(v.size() - 1) + 0.5))]; };
  out << "divide layer: " << n_col << " columns, " << wedges.size() << " wedges; recipe y0 " << m_Params.y0
      << (y0_field ? QString(" (field %1: %2 .. %3)").arg(m_Params.y0Array).arg(pct(y0_in, 0)).arg(pct(y0_in, 1)) : QString(""))
      << ", s " << m_Params.s
      << (s_field ? QString(" (field %1: %2 .. %3)").arg(m_Params.sArray).arg(pct(s_in, 0)).arg(pct(s_in, 1)) : QString("")) << ", "
      << (n_variable == n_col ? QString("as many layers as the column takes (%1 at most)").arg(m_Params.maxLayers)
          : uniform ? QString("N %1 (%2 layers in every column)").arg(n_in[0]).arg(n_max)
          : QString("N per column (field %1): %2 columns take as many layers as fit, %3 columns N %4 .. %5").arg(m_Params.nArray).arg(n_variable).arg(n_col - n_variable).arg(pct(n_in_d, 0)).arg(pct(n_in_d, 1))) << ", "
      << (m_Params.dualSpacing ? "dual spacing (y_spacing.py)" : "direct spacing (first layer y0, every next layer x s)") << "\n";
  if (!uniform) {
    int n_stopped = 0;
    for (int i = 0; i < n_col; ++i) if (n_layers[i] < n_max) ++n_stopped;
    out << "layers per column: min " << pct(n_layers_d, 0) << ", median " << pct(n_layers_d, 0.5) << ", max " << n_max
        << "; " << n_stopped << " columns with fewer than the most (steps); " << n_peaks << " columns held so that their top level holds a prism; the last layers scaled onto the shell by "
        << pct(last_scale, 0) << " .. " << pct(last_scale, 1) << " (median " << pct(last_scale, 0.5) << ")\n";
  }
  {
    std::vector<double> first(n_col), top_ratio;
    for (int i = 0; i < n_col; ++i) first[i] = y[i][1];
    // the last dual cell against the top triangle's mean edge: the number behind N
    for (size_t w = 0; w < wedges.size(); ++w) {
      EG_GET_CELL(wedges[w], m_Grid);
      vec3_t t0, t1, t2;
      m_Grid->GetPoint(pts[3], t0.data());
      m_Grid->GetPoint(pts[4], t1.data());
      m_Grid->GetPoint(pts[5], t2.data());
      double L_top = ((t1 - t0).abs() + (t2 - t1).abs() + (t0 - t2).abs())/3;
      double D_last = 0;
      for (int k = 0; k < 3; ++k) {
        const std::vector<double> &yc = y[col_of[pts[k]]];
        int n = int(yc.size()) - 1;
        // dual faces y_d[n-2] = (y_n[n-2] + y_n[n-1]) / 2 and y_d[n-1] = (y_n[n-1] + y_n[n]) / 2: the last dual cell
        double d = n >= 2 ? 0.5*(yc[n] - yc[n-2]) : yc[n];
        D_last += d/3;
      }
      if (L_top > 0) top_ratio.push_back(D_last/L_top);
    }
    out << "column height: min " << pct(H, 0) << ", median " << pct(H, 0.5) << ", max " << pct(H, 1);
    if (n_variable < n_col) out << "; s per column (re-fitted where N is given): min " << pct(s_col, 0) << ", median " << pct(s_col, 0.5) << ", max " << pct(s_col, 1);
    out << "\n";
    out << "first layer: min " << pct(first, 0) << ", median " << pct(first, 0.5) << ", max " << pct(first, 1)
        << (n_variable == n_col ? "; squeezed columns (shorter than the first layer, y0 scaled down): " : uniform ? "; squeezed columns (s at its floor, y0 scaled down): " : "; squeezed columns (y0 scaled down): ") << n_squeezed;
    if (n_squeezed > 0) out << " (smallest y0 fraction " << squeeze_min << ")";
    out << "\n";
    out << "last dual cell / top edge length: min " << pct(top_ratio, 0) << ", median " << pct(top_ratio, 0.5) << ", max " << pct(top_ratio, 1) << "\n";
  }

  //
  // the new grid: the old points, the new interface nodes, every cell but the wedges, the stacks
  //
  std::vector<std::vector<vtkIdType> > node_at(n_col);   // level -> node id
  long n_cells_new = 0;
  {
    EG_GET_CELL(wedges[0], m_Grid);
    (void) num_pts;
  }
  std::vector<std::array<int,3> > wedge_cols(wedges.size());
  for (size_t w = 0; w < wedges.size(); ++w) {
    EG_GET_CELL(wedges[w], m_Grid);
    for (int k = 0; k < 3; ++k) wedge_cols[w][k] = col_of[pts[k]];
    int n_a = n_layers[wedge_cols[w][0]], n_b = n_layers[wedge_cols[w][1]], n_c = n_layers[wedge_cols[w][2]];
    n_cells_new += std::max(n_a, std::max(n_b, n_c));
  }
  EG_VTKSP(vtkUnstructuredGrid, grid);
  allocateGrid(grid, m_Grid->GetNumberOfCells() - wedges.size() + n_cells_new, n_old + n_new_nodes);
  for (vtkIdType i = 0; i < n_old; ++i) {
    vec3_t x;
    m_Grid->GetPoint(i, x.data());
    grid->GetPoints()->SetPoint(i, x.data());
    copyNodeData(m_Grid, i, grid, i);
  }
  vtkDataArray *new_type   = grid->GetPointData()->GetArray("node_type");
  vtkDataArray *new_entity = grid->GetPointData()->GetArray("node_feature_entity");
  vtkIdType id_next = n_old;
  for (int i = 0; i < n_col; ++i) {
    node_at[i].resize(n_layers[i] + 1);
    node_at[i][0] = walls[i];
    node_at[i][n_layers[i]] = top_of[walls[i]];
    for (int k = 1; k < n_layers[i]; ++k) {
      vec3_t x = x0[i] + y[i][k]*u[i];
      grid->GetPoints()->SetPoint(id_next, x.data());
      copyNodeData(m_Grid, walls[i], grid, id_next);
      if (new_type)   new_type->SetComponent(id_next, 0, EG_SIMPLE_VERTEX);
      if (new_entity) new_entity->SetComponent(id_next, 0, 0);
      node_at[i][k] = id_next++;
    }
  }
  std::vector<char> is_wedge(m_Grid->GetNumberOfCells(), 0);
  for (vtkIdType w : wedges) is_wedge[w] = 1;
  for (vtkIdType id_cell = 0; id_cell < m_Grid->GetNumberOfCells(); ++id_cell) {
    if (is_wedge[id_cell]) continue;
    EG_GET_CELL(id_cell, m_Grid);
    vtkIdType id_new = grid->InsertNextCell(type_cell, num_pts, pts);
    copyCellData(m_Grid, id_cell, grid, id_new);
  }
  vtkDataArray *cell_step = grid->GetCellData()->GetArray("cell_layer_step");   // 1 = a pyramid or tet closing a step (the dualiser's split follows them)
  if (cell_step) for (vtkIdType i = 0; i < grid->GetNumberOfCells(); ++i) cell_step->SetComponent(i, 0, 0);
  EG_VTKDCC(vtkIntArray, cell_code, grid, "cell_code");
  EG_VTKDCC(vtkIntArray, cell_orgdir, grid, "cell_orgdir");
  EG_VTKDCC(vtkIntArray, cell_curdir, grid, "cell_curdir");
  EG_VTKDCC(vtkIntArray, cell_voldir, grid, "cell_voldir");
  vtkDataArray *cell_subres  = grid->GetCellData()->GetArray("cell_subres");
  vtkDataArray *cell_quality = grid->GetCellData()->GetArray("cell_mesh_quality");
  auto point = [&](vtkIdType id) { vec3_t x; grid->GetPoint(id, x.data()); return x; };
  auto add_cell = [&](int type, const std::vector<vtkIdType> &ids) {
    vtkIdType id_new = grid->InsertNextCell(type, vtkIdType(ids.size()), ids.data());
    cell_code->SetValue(id_new, 0);
    cell_orgdir->SetValue(id_new, 0);
    cell_curdir->SetValue(id_new, 0);
    cell_voldir->SetValue(id_new, 0);
    if (cell_subres)  cell_subres->SetComponent(id_new, 0, 0.0);
    if (cell_quality) cell_quality->SetComponent(id_new, 0, 0.0);
    if (cell_step)    cell_step->SetComponent(id_new, 0, type == VTK_WEDGE ? 0 : 1);
  };
  long n_wedge = 0, n_pyramid = 0, n_tet = 0;
  //
  // the stack over every wall triangle: interface m = level m of a column with at least m layers, the top of a
  // column with fewer (it stops growing). Between two interfaces: three columns advance -> wedge; two -> pyramid
  // with the stopped column's node as apex; one -> tetrahedron; none -> nothing.
  //
  // VTK winds the base of a wedge away from the other triangle, the base of a pyramid toward the apex and the base
  // of a tetrahedron toward the fourth point; the bases are wound from the geometry.
  //
  for (size_t w = 0; w < wedges.size(); ++w) {
    const std::array<int,3> &c = wedge_cols[w];
    int m_max = std::max(n_layers[c[0]], std::max(n_layers[c[1]], n_layers[c[2]]));
    for (int m = 1; m <= m_max; ++m) {
      vtkIdType lo[3], hi[3];
      int advance[3], n_adv = 0;
      for (int k = 0; k < 3; ++k) {
        int l_lo = std::min(m - 1, n_layers[c[k]]), l_hi = std::min(m, n_layers[c[k]]);
        lo[k] = node_at[c[k]][l_lo];
        hi[k] = node_at[c[k]][l_hi];
        advance[k] = (l_hi > l_lo);
        n_adv += advance[k];
      }
      if (n_adv == 3) {
        vec3_t a = point(lo[0]), b = point(lo[1]), cc = point(lo[2]);
        vec3_t ab = b - a, ac = cc - a;
        vec3_t n = ab.cross(ac);
        vec3_t up = (point(hi[0]) + point(hi[1]) + point(hi[2])) - (a + b + cc);
        std::vector<vtkIdType> ids = { lo[0], lo[1], lo[2], hi[0], hi[1], hi[2] };
        if (n*up > 0) { std::swap(ids[1], ids[2]); std::swap(ids[4], ids[5]); }
        add_cell(VTK_WEDGE, ids);
        ++n_wedge;
      } else if (n_adv == 2) {
        int s = !advance[0] ? 0 : (!advance[1] ? 1 : 2);    // the stopped column
        int p = (s + 1) % 3, r = (s + 2) % 3;
        // base quad on the strip between the two advancing columns, apex at the stopped column's node
        std::vector<vtkIdType> ids = { lo[p], lo[r], hi[r], hi[p], lo[s] };
        vec3_t q0 = point(ids[0]), q1 = point(ids[1]), q2 = point(ids[2]), q3 = point(ids[3]);
        vec3_t d1 = q2 - q0, d2 = q3 - q1;
        vec3_t n = d1.cross(d2);
        vec3_t apex = point(ids[4]) - 0.25*(q0 + q1 + q2 + q3);
        if (n*apex < 0) { std::swap(ids[1], ids[3]); }
        add_cell(VTK_PYRAMID, ids);
        ++n_pyramid;
      } else if (n_adv == 1) {
        int g = advance[0] ? 0 : (advance[1] ? 1 : 2);      // the advancing column
        int p = (g + 1) % 3, r = (g + 2) % 3;
        std::vector<vtkIdType> ids = { lo[g], lo[p], lo[r], hi[g] };
        vec3_t a = point(ids[0]), b = point(ids[1]), cc = point(ids[2]);
        vec3_t ab = b - a, ac = cc - a;
        vec3_t n = ab.cross(ac);
        if (n*(point(ids[3]) - a) < 0) { std::swap(ids[1], ids[2]); }
        add_cell(VTK_TETRA, ids);
        ++n_tet;
      }
    }
  }
  makeCopy(grid, m_Grid);
  createIndices(m_Grid);
  GuiMainWindow::pointer()->updateBoundaryCodes(true);
  out << "cells: " << n_wedge << " wedges, " << n_pyramid << " pyramids, " << n_tet << " tetrahedra (columns which stopped growing); "
      << n_new_nodes << " new nodes; grid " << m_Grid->GetNumberOfPoints() << " points, " << m_Grid->GetNumberOfCells() << " cells; "
      << timer.elapsed()/1000.0 << " s\n";
  m_Report = report;
  cout << qPrintable(m_Report);
}

QString DivideShellLayer::usageText()
{
  QString txt;
  txt += "usage: engrid --divide-layer CASE.egc [options]\n";
  txt += "  --y0 Y0                 the first cell at the wall: the dual's wall cell, or the first layer with --direct (default 0.001; the field layer_y0 per node if present)\n";
  txt += "  --s S                   growth ratio (default 1.2; re-fitted per column to the column length)\n";
  txt += "  --n N                   0 = as many layers as the column takes, the recipe exact (default); N >= 2 = N - 1 layers in every column, s re-fitted\n";
  txt += "  --max-layers M          the cap of the variable count (default 100)\n";
  txt += "  --direct                the direct spacing: first layer y0, every next layer x s (default: the dual spacing of y_spacing.py -- dual cells y0, y0 s, y0 s^2 .., the prism layers by reflection)\n";
  txt += "  --y0-array NAME         point field with y0 per wall node (default layer_y0; '' = the parameter everywhere)\n";
  txt += "  --s-array NAME          point field with s per wall node (default layer_s)\n";
  txt += "  --n-array NAME          point field with N per wall node (default layer_n)\n";
  txt += "  --out CASE_OUT.egc      save the case (default: not saved)\n";
  txt += "exit codes: 0 success, 1 usage error, 2 failure\n";
  return txt;
}

int DivideShellLayer::runCommandLine(const QStringList &args)
{
  QString case_file, out_file;
  Parameters p;
  for (int i = 0; i < args.size(); ++i) {
    QString a = args[i];
    auto next = [&](QString &v) -> bool { if (i + 1 >= args.size()) { cerr << "engrid --divide-layer: " << qPrintable(a) << " needs a value\n"; return false; } v = args[++i]; return true; };
    QString v;
    if      (a == "--y0")          { if (!next(v)) return 1; p.y0 = v.toDouble(); }
    else if (a == "--s")           { if (!next(v)) return 1; p.s = v.toDouble(); }
    else if (a == "--n")           { if (!next(v)) return 1; p.N = v.toInt(); }
    else if (a == "--max-layers")  { if (!next(v)) return 1; p.maxLayers = v.toInt(); }
    else if (a == "--direct")      { p.dualSpacing = false; }
    else if (a == "--y0-array")    { if (!next(v)) return 1; p.y0Array = v; }
    else if (a == "--s-array")     { if (!next(v)) return 1; p.sArray = v; }
    else if (a == "--n-array")     { if (!next(v)) return 1; p.nArray = v; }
    else if (a == "--out")         { if (!next(v)) return 1; out_file = v; }
    else if (a.startsWith("-"))    { cerr << "engrid --divide-layer: unknown option " << qPrintable(a) << "\n" << qPrintable(usageText()); return 1; }
    else if (case_file.isEmpty())  { case_file = a; }
    else                           { cerr << "engrid --divide-layer: unexpected argument " << qPrintable(a) << "\n" << qPrintable(usageText()); return 1; }
  }
  if (case_file.isEmpty()) {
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
    DivideShellLayer op;
    op.setGrid(mw->getGrid());
    op.setParameters(p);
    op();
    if (!out_file.isEmpty()) {
      QString saved = mw->saveAs(out_file, false);
      cout << "case saved as " << qPrintable(saved) << endl;
    }
  } catch (Error err) {
    cout.flush();
    cerr << "\nengrid --divide-layer: ERROR\n" << qPrintable(err.getText()) << endl;
    exit_code = 2;
  }
  return exit_code;
}
