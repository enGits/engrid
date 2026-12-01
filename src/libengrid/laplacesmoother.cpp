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
#include "laplacesmoother.h"
#include <vtkCellLocator.h>
#include <vtkSignedCharArray.h>
#include <vtkGenericCell.h>

#include "guimainwindow.h"
#include "featuretree.h"
#include "localnodegraphinterface.h"
#include "checkerboardgraphiterator.h"
#include "snaptofeatures.h"

using namespace GeometryTools;

LaplaceSmoother::LaplaceSmoother() : SurfaceOperation()
{
  DebugLevel = 0;
  m_UseProjection = true;
  //   m_UseNormalCorrection = false;
  getSet("surface meshing", "under relaxation for smoothing", 0.5, m_UnderRelaxation);
  getSet("surface meshing", "feature magic", 1.0, m_FeatureMagic);
  getSet("surface meshing", "smoothing limiter", 1.0, m_Limit);
  getSet("surface meshing", "use uniform smoothing", false, m_UniformSnapPoints);
  m_Limit = min(1.0, max(0.0, m_Limit));
  m_NoCheck = false;
  m_ProjectionIterations = 50;
  m_AllowedCellTypes.clear();
  m_AllowedCellTypes.insert(VTK_TRIANGLE);
  //m_StrictFeatureSnap = false;
}

bool LaplaceSmoother::setNewPosition(vtkIdType id_node, vec3_t x_new)
{
  using namespace GeometryTools;

  vec3_t x_old;
  m_Grid->GetPoint(id_node, x_old.data());
  EG_VTKDCN(vtkCharArray_t, node_type, m_Grid, "node_type");
  bool move = true;
  if (m_NoCheck) {
    m_Grid->GetPoints()->SetPoint(id_node, x_new.data());
    return move;
  }
  EgSmallVector<vec3_t, 16> old_cell_normals(m_Part.n2cGSize(id_node));
  EG_VTKDCC(vtkIntArray, cell_code, m_Grid, "cell_code");
  for (int i = 0; i < m_Part.n2cGSize(id_node); ++i) {
    old_cell_normals[i] = GeometryTools::cellNormal(m_Grid, m_Part.n2cGG(id_node, i));
  }
  m_Grid->GetPoints()->SetPoint(id_node, x_new.data());

  for (int i = 0; i < m_Part.n2cGSize(id_node); ++i) {
    vec3_t n = GeometryTools::cellNormal(m_Grid, m_Part.n2cGG(id_node, i));
    if (n*old_cell_normals[i] < 0.2*old_cell_normals[i].abs2()) {
      move = false;
      break;
    }
  }
  if (!move) {
    m_Grid->GetPoints()->SetPoint(id_node, x_old.data());
  }
  return move;
}

void LaplaceSmoother::featureCorrection(vtkIdType id_node, CadInterface *cad_interface, vec3_t &x_new)
{
  //
  // A node on a feature line is projected onto THAT line, never onto the nearest one. A pair
  // of boundary codes is not an identity: sixteen distinct lines of the missile carry the key
  // (7,8), two of them meeting at each fin rear corner, so the bc-pair snap still lets
  // distance decide between them.
  //
  // The gate is the entity and not node_type, because InsertPoints hands a new node
  // EG_SIMPLE_VERTEX as soon as one parent is simple: a ring node of a collapsing corner is
  // typed simple today and is therefore never snapped at all.
  //
  FeatureTree *ftree = GuiMainWindow::pointer()->getFeatureTree();
  if (ftree) {
    int id_entity = FeatureTree::nodeEntity(m_Grid, id_node);
    if (ftree->entityType(id_entity) != FeatureTree::NoEntity) {
      x_new = ftree->snapToEntity(id_entity, x_new);
      return;
    }
  }
  // no entity: the behaviour of the boundary-code path, which still holds every seam node
  // that the tree does not cover
  EG_VTKDCN(vtkCharArray_t, node_type, m_Grid, "node_type");
  char type = node_type->GetValue(id_node);
  if (type == EG_FEATURE_EDGE_VERTEX || type == EG_BOUNDARY_EDGE_VERTEX) {
    int bc1 = -1;
    int bc2 = -1;
    if (nodeFeatureLine(id_node, bc1, bc2)) {
      x_new = cad_interface->snapToEdge(x_new, bc1, bc2);
    } else {
      x_new = cad_interface->snapToEdge(x_new);
    }
  }
}

/**
 * Find the feature line a node sits on, identified by the pair of boundary codes which
 * its incident feature edges separate.
 *
 * The node's own boundary codes are not enough: a node which merely touches a second
 * patch would be routed to a line it is not on. Only the edges through the node count.
 * A node where more than one line meets is a corner -- there is no single line to snap
 * to, and the caller falls back to the unrestricted snap.
 */
bool LaplaceSmoother::nodeFeatureLine(vtkIdType id_node, int &bc1, int &bc2)
{
  EG_VTKDCC(vtkIntArray, cell_code, m_Grid, "cell_code");
  bool found = false;
  for (int i = 0; i < m_Part.n2nGSize(id_node); ++i) {
    vtkIdType id_neigh = m_Part.n2nGG(id_node, i);
    QVector<vtkIdType> edge_faces;
    m_Part.getEdgeFaces(id_node, id_neigh, edge_faces);
    if (edge_faces.size() != 2) {
      continue;
    }
    int code1 = cell_code->GetValue(edge_faces[0]);
    int code2 = cell_code->GetValue(edge_faces[1]);
    if (code1 == code2) {
      continue;   // not a boundary code feature edge
    }
    int lo = min(code1, code2);
    int hi = max(code1, code2);
    if (!found) {
      bc1 = lo;
      bc2 = hi;
      found = true;
    } else if (bc1 != lo || bc2 != hi) {
      return false;   // more than one line through this node: a corner
    }
  }
  return found;
}

bool LaplaceSmoother::moveNode(vtkIdType id_node, vec3_t &Dx)
{
  if (!checkVector(Dx)) {
    return false;
  }
  EG_VTKDCN(vtkDoubleArray, cl, m_Grid, "node_meshdensity_desired");
  vec3_t x_old;
  m_Grid->GetPoint(id_node, x_old.data());
  bool moved = false;

  for (int i_relaxation = 0; i_relaxation < 10; ++i_relaxation) {
    vec3_t x_new = x_old + Dx;
    vec3_t x_projected = x_new;
    if (m_UseProjection) {
      int i_nodes = m_Part.localNode(id_node);
      int bc = m_NodeToBc[i_nodes][0];
      CadInterface *cad = GuiMainWindow::pointer()->getCadInterface(bc);
      x_projected = cad->snapNode(id_node, x_new, m_CorrectCurvature);
      featureCorrection(id_node, cad, x_projected);
    }

    if (setNewPosition(id_node, x_projected)) {
      m_Grid->GetPoints()->SetPoint(id_node, x_projected.data());
      moved = true;
      Dx = x_projected - x_old;
      break;
    }
    if (m_UseProjection) {
      // Retry: re-smooth from the projected point and re-snap once.
      vec3_t x_retry = x_projected;
      QVector<vtkIdType> snap_points = getPotentialSnapPoints(id_node);
      if (snap_points.size() > 0) {
        x_retry = vec3_t(0,0,0);
        double w_tot = 0.0;
        foreach (vtkIdType id_snap_node, snap_points) {
          vec3_t x;
          m_Grid->GetPoint(id_snap_node, x.data());
          double w = 1.0;
          w_tot += w;
          x_retry += w*x;
        }
        x_retry *= 1.0/w_tot;
      }
      if (m_UseNormalCorrection) {
        vec3_t dx = x_retry - x_projected;
        double scal = dx*m_NodeNormal[id_node];
        x_retry += scal*m_NodeNormal[id_node];
      }

      int i_nodes = m_Part.localNode(id_node);
      int bc = m_NodeToBc[i_nodes][0];
      CadInterface *cad = GuiMainWindow::pointer()->getCadInterface(bc);
      vec3_t x_retry_proj = cad->snapNode(id_node, x_retry, m_CorrectCurvature);
      featureCorrection(id_node, cad, x_retry_proj);

      m_Grid->GetPoints()->SetPoint(id_node, x_projected.data());
      if (setNewPosition(id_node, x_retry_proj)) {
        m_Grid->GetPoints()->SetPoint(id_node, x_retry_proj.data());
        moved = true;
        Dx = x_retry_proj - x_old;
        break;
      }
      m_Grid->GetPoints()->SetPoint(id_node, x_old.data());
    }
    Dx *= 0.5;
  }
  return moved;
}

void LaplaceSmoother::fixNodes(const QVector<bool> &fixnodes)
{
  if (fixnodes.size() != m_Grid->GetNumberOfPoints()) {
    EG_BUG;
  }
  m_Fixed = fixnodes;
}

void LaplaceSmoother::operate()
{
  m_NoCheck = false; // !!!!!!!!!!!!!!
  if (m_Fixed.size() != m_Grid->GetNumberOfPoints()) {
    m_Fixed.fill(false, m_Grid->GetNumberOfPoints());
  }
  QVector<int> bcs;
  GuiMainWindow::pointer()->getAllBoundaryCodes(bcs);
  // one partition of the whole grid for every CAD interface (what each of them built for itself
  // before: the tracked partition is the all-cells partition, and the grid does not change during
  // the sweeps); the interfaces return to their own partitions at the end
  MeshPartition fpart(m_Grid, true);
  if (m_UseProjection) {
    foreach (int bc, bcs) {
      GuiMainWindow::pointer()->getCadInterface(bc)->setForegroundPartition(&fpart);
    }
  }
  updateNodeInfo();
  EG_VTKDCC(vtkIntArray,    cell_code, m_Grid, "cell_code");
  EG_VTKDCN(vtkCharArray_t,   node_type, m_Grid, "node_type" );
  EG_VTKDCN(vtkDoubleArray, cl,        m_Grid, "node_meshdensity_desired");
  QVector<vtkIdType> smooth_node(m_Grid->GetNumberOfPoints(), false);
  {
    l2g_t nodes = m_Part.getNodes();
    foreach (vtkIdType id_node, nodes) {
      smooth_node[id_node] = true;
    }
  }
  setAllSurfaceCells();
  l2g_t  nodes = m_Part.getNodes();
  m_NodeToBc.resize(nodes.size());
  EgSmallVector<int, 8> node_bcs;
  for (int i_nodes = 0; i_nodes < nodes.size(); ++i_nodes) {
    node_bcs.clear();
    for (int j = 0; j < m_Part.n2cLSize(i_nodes); ++j) {
      node_bcs.insertUnique(cell_code->GetValue(m_Part.n2cLG(i_nodes, j)));
    }
    egQSetOrder(node_bcs);   // the order of the former QSet<int>: its first entry picks the CAD interface
    m_NodeToBc[i_nodes].resize(node_bcs.size());
    std::copy(node_bcs.begin(), node_bcs.end(), m_NodeToBc[i_nodes].begin());
  }

  QVector<vec3_t> x_new(nodes.size());

  QVector<bool> blocked(nodes.size(), false);
  for (int i_nodes = 0; i_nodes < nodes.size(); ++i_nodes) {
    if (node_type->GetValue(nodes[i_nodes]) == EG_FEATURE_CORNER_VERTEX) {
      blocked[i_nodes] = true;
    } else {
      for (int i = 0; i < m_Part.n2cLSize(i_nodes); ++i) {
        vtkIdType type = m_Grid->GetCellType(m_Part.n2cLG(i_nodes, i));
        if (!m_AllowedCellTypes.contains(type)) {
          blocked[i_nodes] = true;
          break;
        }
      }
    }
  }

  FeatureTree *ftree = GuiMainWindow::pointer()->getFeatureTree();

  for (int i_iter = 0; i_iter < m_NumberOfIterations; ++i_iter) {
    m_Success = true;
    if (m_UseNormalCorrection) {
      computeNormals();   // the node normals are read only by the normal correction
    }

    for (int i_nodes = 0; i_nodes < nodes.size(); ++i_nodes) {
      vtkIdType id_node = nodes[i_nodes];
      m_Grid->GetPoint(id_node, x_new[i_nodes].data());
      if (!m_Fixed[id_node] && !blocked[i_nodes]) {
        if (smooth_node[id_node] && node_type->GetValue(id_node) != EG_FIXED_VERTEX) {
          if (node_type->GetValue(id_node) != EG_FIXED_VERTEX) {
            QVector<vtkIdType> snap_points = getPotentialSnapPoints(id_node);
            vec3_t x_old = x_new[i_nodes];
            //
            // A feature edge vertex is smoothed between its two neighbours along the line. With a single snap
            // point the Laplace step is "move to that node": where a feature line fades inside a patch (the
            // mesh node next to the corner is typed feature edge, the one after it simple), the first node
            // has only the fixed corner as snap point and halves its distance to it with every step until it
            // sits on it (ConcaveConvex, 2026-09-24: nodes 3130 and 6084, 6.7e-8 and 1.7e-6 from the corners
            // 51 and 89, with two triangles of zero area each). Such a node is not smoothed. The snap points
            // themselves stay as they are: RemovePoints needs the single one to take the node out.
            //
            if (node_type->GetValue(id_node) == EG_FEATURE_EDGE_VERTEX && snap_points.size() < 2) {
              snap_points.clear();
            }

            if (snap_points.size() > 0) {
              vec3_t x;
              x_new[i_nodes] = vec3_t(0,0,0);
              double w_tot = 0;
              foreach (vtkIdType id_snap_node, snap_points) {
                m_Grid->GetPoint(id_snap_node, x.data());
                double w = 1.0;
                w_tot += w;
                x_new[i_nodes] += w*x;
              }
              x_new[i_nodes] *= 1.0/w_tot;
            } else {
              x_new[i_nodes] = x_old;
            }

            if (m_UseNormalCorrection) {
              vec3_t dx = x_new[i_nodes] - x_old;
              double scal = dx*m_NodeNormal[id_node];
              x_new[i_nodes] += scal*m_NodeNormal[id_node];
            }
            vec3_t Dx = x_new[i_nodes] - x_old;
            //Dx *= m_UnderRelaxation;
            if (moveNode(id_node, Dx)) {
              x_new[i_nodes] = x_old + m_UnderRelaxation*Dx;
            } else {
              x_new[i_nodes] = x_old;
              //m_Success = false;
            }
            m_Grid->GetPoints()->SetPoint(id_node, x_old.data());
          }
        }
      }
    }
    for (int i_nodes = 0; i_nodes < nodes.size(); ++i_nodes) {
      vtkIdType id_node = nodes[i_nodes];
      m_Grid->GetPoints()->SetPoint(id_node, x_new[i_nodes].data());
    }
/*
    SnapToFeatures snap;
    snap();
*/
    if (m_Success) {
      break;
    }
  }
  if (m_UseProjection) {
    foreach (int bc, bcs) {
      GuiMainWindow::pointer()->getCadInterface(bc)->setForegroundGrid(m_Grid);
    }
  }
}
