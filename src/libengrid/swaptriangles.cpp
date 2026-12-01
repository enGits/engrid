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
#include "swaptriangles.h"
#include "guimainwindow.h"

#include <vtkCellArray.h>

#include "checksurfaceintegrity.h"
#include "statistics.h"

using namespace GeometryTools;

SwapTriangles::SwapTriangles() : SurfaceOperation()
{
  m_RespectBC = false;
  m_FeatureSwap = false;
  m_FeatureAngle = GeometryTools::deg2rad(30);
  m_MaxNumLoops = 20;
  m_SmallAreaSwap = false;
  m_SmallAreaRatio = 1e-3;
  m_Verbose = false;
  m_DelaunayThreshold = 1.0;
  m_SurfaceTolerance = 0.0; // off, unless the caller asks for it
  m_SurfaceHysteresis = 1.5;
  m_NumSurfaceSwaps = 0;
  m_NumSurfaceKeeps = 0;
  getSet("surface meshing", "small area ratio for edge-swapping", 1e-3, m_SmallAreaRatio);
  getSet("surface meshing", "surface error threshold", 0.05, m_SurfErrorThreshold);
  m_SurfErrorThreshold = deg2rad(m_SurfErrorThreshold);
}

bool SwapTriangles::testOrientation(const stencil_t &S)
{
  // old triangles
  vec3_t n1_old = triNormal(m_Grid, S.id_node[0], S.p1, S.p2);
  vec3_t n2_old = triNormal(m_Grid, S.id_node[1], S.p2, S.p1);

  // new triangles
  vec3_t n1_new = triNormal(m_Grid, S.p1, S.id_node[1], S.id_node[0]);
  vec3_t n2_new = triNormal(m_Grid, S.p2, S.id_node[0], S.id_node[1]);

  // top point
  vec3_t x_summit(0,0,0);
  vec3_t x[4];
  double l_max = 0;
  m_Grid->GetPoints()->GetPoint(S.id_node[0], x[0].data());
  m_Grid->GetPoints()->GetPoint(S.p1,         x[1].data());
  m_Grid->GetPoints()->GetPoint(S.id_node[1], x[2].data());
  m_Grid->GetPoints()->GetPoint(S.p2,         x[3].data());
  for (int k = 0; k < 4; ++k) {
    x_summit += x[k];
  }
  for (int k = 0; k < 4; ++k) {
    int i = k;
    int j = k + 1;
    if (j == 4) {
      j = 0;
    }
    l_max = max(l_max, (x[i]-x[j]).abs());
  }
  x_summit *= 0.25;
  vec3_t n = n1_old + n2_old;
  n.normalise();
  x_summit += 3*l_max*n;

  // old volumes
  double V1_old = tetraVol(x[0], x[1], x[3], x_summit, true);
  double V2_old = tetraVol(x[2], x[3], x[1], x_summit, true);
  // new volumes
  double V1_new = tetraVol(x[1], x[2], x[0], x_summit, true);
  double V2_new = tetraVol(x[3], x[0], x[2], x_summit, true);

  bool swap_ok = false;
  if (m_SmallAreaSwap) {
     swap_ok = V1_new>0 && V2_new>0;
  } else {
     swap_ok = V1_old>0 && V2_old>0 && V1_new>0 && V2_new>0;
  }
  return swap_ok;
}

SwapTriangles::surface_vote_t SwapTriangles::surfaceVote(const vec3_t *x, int bc)
{
  if (m_SurfaceTolerance <= 0) {
    return SurfaceNeutral;
  }
  vec3_t xm_old = 0.5*(x[1] + x[3]);
  vec3_t xm_new = 0.5*(x[0] + x[2]);
  double L_old = (x[1] - x[3]).abs();
  double L_new = (x[0] - x[2]).abs();
  if (L_old <= 0 || L_new <= 0) {
    return SurfaceNeutral;
  }
  //
  // The nodes are on the geometry, hence the two diagonals can only differ in their distance to
  // it by as much as the stencil is warped. A flat stencil needs no geometry query at all.
  //
  vec3_t n = triNormal(x[0], x[1], x[3]) + triNormal(x[1], x[2], x[3]);
  n.normalise();
  if (!checkVector(n)) {
    return SurfaceNeutral;
  }
  double warp = fabs((xm_old - xm_new)*n)/min(L_old, L_new);
  if (warp < 0.25*m_SurfaceTolerance) {
    return SurfaceNeutral;
  }
  CadInterface* cad_interface = GuiMainWindow::pointer()->getCadInterface(bc, true);
  if (!cad_interface) {
    return SurfaceNeutral;
  }
  double d_old = (xm_old - cad_interface->snap(xm_old, false)).abs()/L_old;
  double d_new = (xm_new - cad_interface->snap(xm_new, false)).abs()/L_new;
  if (max(d_old, d_new) < m_SurfaceTolerance) {
    return SurfaceNeutral;
  }
  if (m_SurfaceHysteresis*d_new < d_old) {
    return SurfaceSwap;
  }
  if (m_SurfaceHysteresis*d_old < d_new) {
    return SurfaceKeep;
  }
  return SurfaceNeutral;
}

bool SwapTriangles::testSurfaceOrientation(const vec3_t *x, int bc)
{
  CadInterface* cad_interface = GuiMainWindow::pointer()->getCadInterface(bc, true);
  if (!cad_interface) {
    return false;
  }
  static const double f13 = 1.0/3.0;
  // the two triangles after the swap, with the node order used in swap()
  vec3_t xt[2][3] = {{x[1], x[2], x[0]}, {x[2], x[3], x[0]}};
  vec3_t n[2];
  for (int i = 0; i < 2; ++i) {
    n[i] = triNormal(xt[i][0], xt[i][1], xt[i][2]);
    n[i].normalise();
    if (!checkVector(n[i])) {
      return false;
    }
    cad_interface->snap(f13*(xt[i][0] + xt[i][1] + xt[i][2]), false);
    if (n[i]*cad_interface->getLastNormal() <= 0) {
      return false;
    }
  }
  // next to a thin part the closest face can belong to the other side of it and agree by accident;
  // two triangles which share an edge on the surface never face away from each other
  if (n[0]*n[1] <= 0) {
    return false;
  }
  return true;
}

bool SwapTriangles::isEdge(vtkIdType id_node1, vtkIdType id_node2)
{
  return m_Part.hasNeighNode(id_node1, id_node2);
}

double SwapTriangles::computeSurfaceDistance(vec3_t x1, vec3_t x2, vec3_t x3, CadInterface *cad_interface)
{
  static const double f13 = 1.0/3.0;
  vec3_t x = f13*(x1 + x2 + x3);
  vec3_t n = triNormal(x1, x2, x3);
  n.normalise();
  if (!checkVector(n)) {
    return 0;
  }
  vec3_t xp = cad_interface->snap(x, false);
  return (x - xp).abs();
}

double SwapTriangles::edgeAngle(vec3_t x1, vec3_t x2, vec3_t x3, vec3_t x4)
{
  static const double f13 = 1.0/3.0;
  vec3_t xf1 = f13*(x1 + x2 + x4);
  vec3_t xf2 = f13*(x2 + x3 + x4);
  vec3_t xe  = 0.5*(x2 + x4);
  vec3_t xfe = 0.5*(xf1 + xf2);
  vec3_t n1  = triNormal(x1, x2, x4);
  vec3_t n2  = triNormal(x2, x3, x4);
  vec3_t ve  = xe - xfe;
  double alpha = angle(n1, n2);
  if ((n1 + n2)*ve < 0) {
    return -alpha;
  }
  return alpha;
}

vtkIdType SwapTriangles::neighbourNode(vtkIdType id_node0, vtkIdType id_node1, vtkIdType id_node2)
{
  for (int i = 0; i < m_Part.n2nGSize(id_node1); ++i) {
    vtkIdType id_neigh = m_Part.n2nGG(id_node1, i);
    if (id_neigh != id_node0) {
      if (m_Part.hasNeighNode(id_node2, id_neigh)) {
        return id_neigh;
      }
    }
  }
  EG_BUG;
  return -1;
}

bool SwapTriangles::swapDueToSurfaceNoise(const stencil_t &S)
{
  vtkIdType p1  = S.id_node[0];
  vtkIdType p2  = S.p1;
  vtkIdType p3  = S.id_node[1];
  vtkIdType p4  = S.p2;
  vtkIdType p12 = neighbourNode(p4, p1, p2);
  vtkIdType p23 = neighbourNode(p4, p2, p3);
  vtkIdType p34 = neighbourNode(p2, p3, p4);
  vtkIdType p41 = neighbourNode(p2, p4, p1);
  vec3_t x1, x2, x3, x4, x12, x23, x34, x41;
  m_Grid->GetPoint(p1, x1.data());
  m_Grid->GetPoint(p2, x2.data());
  m_Grid->GetPoint(p3, x3.data());
  m_Grid->GetPoint(p4, x4.data());
  m_Grid->GetPoint(p12, x12.data());
  m_Grid->GetPoint(p23, x23.data());
  m_Grid->GetPoint(p34, x34.data());
  m_Grid->GetPoint(p41, x41.data());

  double noise1, noise2;
  {
    double alpha_min =  M_PI;
    double alpha_max = -M_PI;
    double alpha;

    alpha = edgeAngle(x4, x1, x12, x2);
    alpha_max = max(alpha, alpha_max);
    alpha_min = min(alpha, alpha_min);

    alpha = edgeAngle(x4, x2, x23, x3);
    alpha_max = max(alpha, alpha_max);
    alpha_min = min(alpha, alpha_min);

    alpha = edgeAngle(x2, x3, x34, x4);
    alpha_max = max(alpha, alpha_max);
    alpha_min = min(alpha, alpha_min);

    alpha = edgeAngle(x2, x4, x41, x1);
    alpha_max = max(alpha, alpha_max);
    alpha_min = min(alpha, alpha_min);

    alpha = edgeAngle(x1, x2, x3, x4);
    alpha_max = max(alpha, alpha_max);
    alpha_min = min(alpha, alpha_min);

    noise1 = alpha_max - alpha_min;
  }
  {
    double alpha_min =  M_PI;
    double alpha_max = -M_PI;
    double alpha;

    alpha = edgeAngle(x3, x1, x12, x2);
    alpha_max = max(alpha, alpha_max);
    alpha_min = min(alpha, alpha_min);

    alpha = edgeAngle(x1, x2, x23, x3);
    alpha_max = max(alpha, alpha_max);
    alpha_min = min(alpha, alpha_min);

    alpha = edgeAngle(x1, x3, x34, x4);
    alpha_max = max(alpha, alpha_max);
    alpha_min = min(alpha, alpha_min);

    alpha = edgeAngle(x3, x4, x41, x1);
    alpha_max = max(alpha, alpha_max);
    alpha_min = min(alpha, alpha_min);

    alpha = edgeAngle(x2, x3, x4, x1);
    alpha_max = max(alpha, alpha_max);
    alpha_min = min(alpha, alpha_min);

    noise2 = alpha_max - alpha_min;
  }

  if (noise1 > m_SurfErrorThreshold && noise1 > noise2) {
    return true;
  }

  return false;
}

void SwapTriangles::computeSurfaceErrors(const vec3_t *x, int bc, double &err1, double &err2)
{
  using namespace GeometryTools;
  err1 = 0;
  err2 = 1e10;
  CadInterface* cad_interface = GuiMainWindow::pointer()->getCadInterface(bc);
  if (!cad_interface) {
    return;
  }

  double d013 = computeSurfaceDistance(x[0], x[1], x[3], cad_interface);
  double d123 = computeSurfaceDistance(x[1], x[2], x[3], cad_interface);
  double d012 = computeSurfaceDistance(x[0], x[1], x[2], cad_interface);
  double d023 = computeSurfaceDistance(x[0], x[2], x[3], cad_interface);

  double L = max((x[1] - x[3]).abs(), (x[0] - x[2]).abs());
  err1 = max(d013, d123)/L;
  err2 = max(d012, d023)/L;
  if (err1 < m_SurfErrorThreshold) {
    err1 = 0;
  }
  if (err2 < m_SurfErrorThreshold) {
    err2 = 0;
  }

}

int SwapTriangles::swap()
{
  int N_swaps = 0;
  // the partition is set up once per loop in operate() and kept in step with every swap
  //computeAverageSurfaceError();
  EG_VTKDCC(vtkIntArray, cell_code, m_Grid, "cell_code");
  EG_VTKDCN(vtkCharArray_t, node_type, m_Grid, "node_type");
  QVector<bool> marked(m_Grid->GetNumberOfCells(), false);
  //
  // A cell's decision depends on its three stencils (four nodes each, the cells across its edges, the
  // edge between the opposite nodes) and on the marks of this pass. Only a swap changes any of that, and
  // a swap marks every cell around its four nodes. So a cell which was decided in the previous pass
  // without a mark in its way and was not marked afterwards decides the same way again and is skipped.
  //
  QVector<bool> retest_now = m_Retest;
  if (retest_now.size() != m_Grid->GetNumberOfCells()) {
    retest_now.fill(true, m_Grid->GetNumberOfCells());
  }
  m_Retest.fill(false, m_Grid->GetNumberOfCells());
  auto mark = [&](vtkIdType id) { marked[id] = true; m_Retest[id] = true; };
  for (int i = 0; i < m_Part.getNumberOfCells(); ++i) {
    vtkIdType id_cell = m_Part.globalCell(i);
    if (!m_BoundaryCodes.contains(cell_code->GetValue(id_cell)) && m_Grid->GetCellType(id_cell) == VTK_TRIANGLE) { //if it is a selected triangle
      if (!marked[id_cell] && !m_Swapped[id_cell] && retest_now[id_cell]) {
        EG_GET_CELL(id_cell, m_Grid);
        for (int j = 0; j < 3; ++j) {
          bool swap = false;
          bool surface_swap = false;
          stencil_t S = getStencil(id_cell, pts[j], pts[(j + 1) % num_pts]);
          if(S.id_cell.size() == 2 && S.sameBC) {
            if (S.type_cell[1] == VTK_TRIANGLE) {
              if(!isEdge(S.id_node[0], S.id_node[1]) ) {
                if (marked[S.id_cell[1]]) {
                  m_Retest[id_cell] = true;   // held back by a neighbour that changed in this pass: look again in the next one
                }
                //if (!marked[S.id_cell[1]] && !m_Swapped[S.id_cell[1]] && (!isFeatureNode(S.id_node[0]) || !isFeatureNode(S.id_node[1]))) {
                if (!marked[S.id_cell[1]] && !m_Swapped[S.id_cell[1]] && (!isFeatureNode(S.p1) || !isFeatureNode(S.p2))) {
                  vec3_t x3[4];
                  vec2_t x[4];

                  m_Grid->GetPoint(S.id_node[0], x3[0].data());
                  m_Grid->GetPoint(S.p1,         x3[1].data());
                  m_Grid->GetPoint(S.id_node[1], x3[2].data());
                  m_Grid->GetPoint(S.p2,         x3[3].data());

                  vec3_t n1 = triNormal(x3[0], x3[1], x3[3]);
                  vec3_t n2 = triNormal(x3[1], x3[2], x3[3]);

                  if (m_SmallAreaSwap) {
                    double A1 = n1.abs();
                    double A2 = n2.abs();
                    if (isnan(A1) || isnan(A2)) {
                      swap = true;
                    } else {
                      swap = A1 < m_SmallAreaRatio*A2 || A2 < m_SmallAreaRatio*A1;
                    }
                  }

                  //
                  // The surface decides first: wherever one diagonal is off the geometry and the other one
                  // clearly closer to it, the closer one wins -- also across a fold of the mesh, because an
                  // edge which lies along a crease of the geometry has no distance to it and is never given up.
                  // Delaunay only decides where the surface has no preference; it does not see the third
                  // dimension. Around a conical tip it would reduce the valence until the tip is a three-sided
                  // pyramid, whereas here the tolerance limits the angle an edge may span around the tip.
                  //
                  surface_vote_t vote = surfaceVote(x3, cell_code->GetValue(id_cell));
                  if (vote == SurfaceSwap) {
                    swap = true;
                    surface_swap = true;
                  } else if (vote == SurfaceKeep) {
                    swap = false;
                    ++m_NumSurfaceKeeps;
                  }

                  if (vote == SurfaceNeutral && GeometryTools::angle(n1, n2) < m_FeatureAngle) {

                    // Delaunay
                    if (!swap) {
                      vec3_t n = n1 + n2;
                      n.normalise();
                      vec3_t ex = orthogonalVector(n);
                      vec3_t ey = ex.cross(n);
                      for (int k = 0; k < 4; ++k) {
                        x[k] = vec2_t(x3[k]*ex, x3[k]*ey);
                      }
                      vec2_t r1, r2, r3, u1, u2, u3;
                      r1 = 0.5*(x[0] + x[1]); u1 = turnLeft(x[1] - x[0]);
                      r2 = 0.5*(x[1] + x[2]); u2 = turnLeft(x[2] - x[1]);
                      r3 = 0.5*(x[1] + x[3]); u3 = turnLeft(x[3] - x[1]);
                      double k, l;
                      vec2_t xm1, xm2;
                      bool ok = true;
                      if (intersection(k, l, r1, u1, r3, u3)) {
                        xm1 = r1 + k*u1;
                        if (intersection(k, l, r2, u2, r3, u3)) {
                          xm2 = r2 + k*u2;
                        } else {
                          ok = false;
                        }
                      } else {
                        ok = false;
                        swap = true;
                      }
                      if (ok) {
                        if ((xm1 - x[2]).abs() < (xm1 - x[0]).abs()/m_DelaunayThreshold) {
                          swap = true;
                        }
                        if ((xm2 - x[0]).abs() < (xm2 - x[2]).abs()/m_DelaunayThreshold) {
                          swap = true;
                        }
                      }
                    }
                  } //end of if feature angle
                } //end of if l_marked
              } //end of if TestSwap
            }
          } //end of S valid

          if (swap) {
            bool swap_ok;
            if (surface_swap) {
              // the old triangles may be the damaged ones, so only the result is tested -- against the geometry
              vec3_t x3[4];
              m_Grid->GetPoint(S.id_node[0], x3[0].data());
              m_Grid->GetPoint(S.p1,         x3[1].data());
              m_Grid->GetPoint(S.id_node[1], x3[2].data());
              m_Grid->GetPoint(S.p2,         x3[3].data());
              swap_ok = testSurfaceOrientation(x3, cell_code->GetValue(id_cell));
            } else {
              swap_ok = testOrientation(S);
            }
            if (swap_ok) {
              if (surface_swap) ++m_NumSurfaceSwaps;
              mark(S.id_cell[0]);
              mark(S.id_cell[1]);
              for (int k = 0; k < m_Part.n2cGSize(S.id_node[0]); ++k) {
                mark(m_Part.n2cGG(S.id_node[0], k));
              }
              for (int k = 0; k < m_Part.n2cGSize(S.id_node[1]); ++k) {
                mark(m_Part.n2cGG(S.id_node[1], k));
              }
              for (int k = 0; k < m_Part.n2cGSize(S.p1); ++k) {
                mark(m_Part.n2cGG(S.p1, k));
              }
              for (int k = 0; k < m_Part.n2cGSize(S.p2); ++k) {
                mark(m_Part.n2cGG(S.p2, k));
              }
              vtkIdType new_pts1[3], new_pts2[3];
              new_pts1[0] = S.p1;
              new_pts1[1] = S.id_node[1];
              new_pts1[2] = S.id_node[0];
              new_pts2[0] = S.id_node[1];
              new_pts2[1] = S.p2;
              new_pts2[2] = S.id_node[0];
              vtkIdType old_pts1[3], old_pts2[3];
              old_pts1[0] = S.id_node[0];
              old_pts1[1] = S.p1;
              old_pts1[2] = S.p2;
              old_pts2[0] = S.id_node[1];
              old_pts2[1] = S.p2;
              old_pts2[2] = S.p1;
              m_Grid->ReplaceCell(S.id_cell[0], 3, new_pts1);
              m_Grid->ReplaceCell(S.id_cell[1], 3, new_pts2);
              m_Part.updateSwappedEdge(S.id_node[0], S.id_node[1], S.p1, S.p2, S.id_cell[0], S.id_cell[1]);
              m_Swapped[S.id_cell[0]] = true;
              m_Swapped[S.id_cell[1]] = true;
              ++N_swaps;
              break;
            }
          } //end of if swap
        } //end of loop through sides
      } //end of if marked
    } //end of if selected triangle
  } //end of loop through cells
  return N_swaps;
}

void SwapTriangles::computeAverageSurfaceError()
{
  EG_VTKDCC(vtkIntArray, cell_code, m_Grid, "cell_code");
  QList<double> errors;
  EG_FORALL_NODES(id_node1, m_Grid) {
    vec3_t n1 = m_Part.globalNormal(id_node1);
    vec3_t x1;
    m_Grid->GetPoint(id_node1, x1.data());
    for (int i = 0; i < m_Part.n2nGSize(id_node1); ++i) {
      vtkIdType id_node2 = m_Part.n2nGG(id_node1, i);
      if (id_node1 < id_node2) {
        QVector<vtkIdType> faces;
        getEdgeCells(id_node1, id_node2, faces);
        if (faces.size() == 2) {
          int bc1 = cell_code->GetValue(faces[0]);
          int bc2 = cell_code->GetValue(faces[1]);
          if (bc1 == bc2) {
            CadInterface* cad_interface = GuiMainWindow::pointer()->getCadInterface(bc1);
            if (cad_interface) {
              vec3_t n2 = m_Part.globalNormal(id_node2);
              vec3_t n = 0.5*(n1 + n2);
              vec3_t x2;
              m_Grid->GetPoint(id_node2, x2.data());
              vec3_t x = 0.5*(x1 + x2);
              vec3_t xp = cad_interface->snap(x);
              double err = (x - xp).abs()/(x1 - x2).abs();
              errors.append(err);
            }
          }
        }
      }
    }
  }

  m_AverageSurfaceError = Statistics::meanValue(errors);
  m_SurfaceErrorDeviation = Statistics::standardDeviation(errors, m_AverageSurfaceError);
  cout << "mean: " << m_AverageSurfaceError << "  sigma: " << m_SurfaceErrorDeviation << endl;
}

void SwapTriangles::operate()
{
  if (m_Verbose) cout << "swapping edges for surface triangles ..." << endl;
  long int N_swaps      = 100000000;
  long int N_last_swaps = 100000001;
  int loop = 1;
  m_NumSwaps = 0;
  m_NumSurfaceSwaps = 0;
  m_NumSurfaceKeeps = 0;
  while ((N_swaps > 0) && (loop <= m_MaxNumLoops) && (N_swaps < N_last_swaps)) {
    N_last_swaps = N_swaps;
    if (m_Verbose) cout << "  loop " << loop << "/" << m_MaxNumLoops << endl;
    m_Swapped.fill(false, m_Grid->GetNumberOfCells());
    m_Retest.fill(true, m_Grid->GetNumberOfCells());   // the first pass of a loop looks at every cell
    setAllSurfaceCells();                              // the tables of this partition follow every swap (updateSwappedEdge)
    N_swaps = 0;
    int N;
    int sub_loop = 0;
    do {
      ++sub_loop;
      N = swap();
      m_NumSwaps = max(N, m_NumSwaps);
      if (m_Verbose) cout << "    sub-loop " << sub_loop << ": " << N << " swaps" << endl;
      N_swaps += N;
    } while (N > 0);
    ++loop;
  }
  if (m_NumSurfaceSwaps > 0 || m_NumSurfaceKeeps > 0) {
    cout << "  edge swapping: " << m_NumSurfaceSwaps << " swaps onto the surface, " << m_NumSurfaceKeeps << " edges held on it (counted per sweep)" << endl;
  }
}

