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
#include "insertpoints.h"
#include "featuretree.h"

#include "engrid.h"
#include "guimainwindow.h"

#include <vtkSignedCharArray.h>

#include <QTime>

InsertPoints::InsertPoints() : SurfaceOperation()
{
  getSet("surface meshing", "point insertion threshold", 1, m_Threshold);
}

void InsertPoints::operate()
{
  int N1 = m_Grid->GetNumberOfPoints();
  insertPoints();
  int N2 = m_Grid->GetNumberOfPoints();
  m_NumInserted = N2 - N1;
}

///\todo Adapt this code for multiple volumes.
int InsertPoints::insertPoints()
{
  setAllSurfaceCells();
  l2g_t  cells = getPartCells();
  g2l_t _cells = getPartLocalCells();

  updateNodeInfo();

  EG_VTKDCC(vtkIntArray, cell_code, m_Grid, "cell_code");
  EG_VTKDCN(vtkDoubleArray, characteristic_length_desired, m_Grid, "node_meshdensity_desired");

  int num_newpoints=0;
  int num_newcells=0;

  QVector <int> marked_cells(cells.size(), 0);
  QVector <stencil_t> stencil_vector(cells.size());

  // find potential edges for splitting
  QVector<edge_t> edges;
  for (int i = 0; i < cells.size(); ++i) {
    vtkIdType id_cell = cells[i];

    // if cell is selected and a triangle
    if (m_BoundaryCodes.contains(cell_code->GetValue(id_cell)) && (m_Grid->GetCellType(id_cell) == VTK_TRIANGLE)) {
      int j_split = -1;
      double L_max = 0;
      EG_GET_CELL(id_cell, m_Grid);

      //find best side to split (longest)
      for (int j = 0; j < 3; ++j) {

        //check if neighbour cell on this side is also selected
        stencil_t S = getStencil(id_cell, j);
        bool selected_edge = true;
        for (int i_cell_neighbour=1;i_cell_neighbour<S.id_cell.size();i_cell_neighbour++) {
          vtkIdType id_cell_neighbour = S.id_cell[i_cell_neighbour];
          if (!m_BoundaryCodes.contains(cell_code->GetValue(id_cell_neighbour)) || S.type_cell[i_cell_neighbour] != VTK_TRIANGLE) {
            selected_edge=false;
          }
        } // end of loop through neighbour cells

        if (selected_edge) {
          vtkIdType id_node1 = pts[j];
          vtkIdType id_node2 = pts[(j+1)%num_pts];
          double L  = distance(m_Grid, id_node1, id_node2);
          double L1 = characteristic_length_desired->GetValue(id_node1);
          double L2 = characteristic_length_desired->GetValue(id_node2);
          if (L > m_Threshold*min(L1,L2)) {
            if (L > L_max) {
              j_split = j;
              L_max = L;
            }
          }
        }
      } // end of loop through sides
      if (j_split != -1) {
        stencil_t S = getStencil(id_cell, j_split);
        edge_t E;
        E.S = S;
        E.L1 = characteristic_length_desired->GetValue(S.p1);
        E.L2 = characteristic_length_desired->GetValue(S.p2);
        E.L12 = distance(m_Grid, S.p1, S.p2);
        edges.push_back(E);
      }
    }
  }

  std::sort(edges.begin(), edges.end());

  //counter
  foreach (const edge_t &E, edges) {
    int i_cells1 = _cells[E.S.id_cell[0]];
    bool all_unmarked = true;
    for (int i = 0; i < E.S.id_cell.size(); i++) {
      int i_cells = _cells[E.S.id_cell[i]];
      if (marked_cells[i_cells]) {
        all_unmarked=false;
      }
    }
    if (all_unmarked) {
      stencil_vector[i_cells1] = E.S;
      marked_cells[i_cells1] = 1;
      for (int i = 1; i < E.S.id_cell.size(); i++) {
        int i_cells = _cells[E.S.id_cell[i]];
        marked_cells[i_cells] = 2;
      }
      ++num_newpoints;
      num_newcells += E.S.id_cell.size();
    }
  }

  //initialize grid_tmp
  int l_N_points=m_Grid->GetNumberOfPoints();
  int l_N_cells=m_Grid->GetNumberOfCells();
  EG_VTKSP(vtkUnstructuredGrid,grid_tmp);
  allocateGrid(grid_tmp, l_N_cells + num_newcells, l_N_points + num_newpoints);
  makeCopyNoAlloc(m_Grid, grid_tmp);

  //initialize new node counter
  vtkIdType id_new_node = l_N_points;

  //actor
  for (int i = 0; i < cells.size(); i++) {
    if (marked_cells[i] == 1) {
      stencil_t S = stencil_vector[i];

      //calculate midpoint
      vec3_t A,B;
      grid_tmp->GetPoint(S.p1,A.data());
      grid_tmp->GetPoint(S.p2,B.data());
      vec3_t M=0.5*(A+B);

      //add point
      grid_tmp->GetPoints()->SetPoint(id_new_node, M.data());
      copyNodeData(grid_tmp,S.p1,grid_tmp,id_new_node); ///\todo maybe trouble

      // inserted edge point = type of the edge on which it is inserted
      EG_VTKDCN(vtkCharArray_t, node_type, grid_tmp, "node_type");
      node_type->SetValue(id_new_node, getNewNodeType(S) );

      // ... and the entity of the edge it is inserted on. This deliberately does not follow
      // getNewNodeType's rule (simple as soon as one parent is simple), which is what
      // dissolves a feature line node by node under refinement.
      FeatureTree::setNodeEntity(grid_tmp, id_new_node, getNewNodeEntity(S));

      // insert new cells
      //four new triangles
      int N = S.id_cell.size();
      EgSmallVector<vtkIdType, 48> pts_triangle(6*N);   // 2*N triangles of three nodes: triangle k at 3*k

      for(int i_triangle = 0; i_triangle < N; i_triangle++) {
        EG_GET_CELL(S.id_cell[i_triangle], grid_tmp);

        bool direct;
        for(int i_pts = 0; i_pts < num_pts; i_pts++) {
          if (pts[i_pts] == S.p1 ) {
            if (pts[(i_pts+1)%num_pts] == S.p2 ) {
              direct = true;
            } else {
              direct = false;
            }
          }
        }
        if (direct) {
          pts_triangle[3*(i_triangle) + 0] = S.p1;
          pts_triangle[3*(i_triangle) + 1] = id_new_node;
          pts_triangle[3*(i_triangle) + 2] = S.id_node[i_triangle];

          pts_triangle[3*(i_triangle+N) + 0] = id_new_node;
          pts_triangle[3*(i_triangle+N) + 1] = S.p2;
          pts_triangle[3*(i_triangle+N) + 2] = S.id_node[i_triangle];
        } else {
          pts_triangle[3*(i_triangle) + 0] = S.p2;
          pts_triangle[3*(i_triangle) + 1] = id_new_node;
          pts_triangle[3*(i_triangle) + 2] = S.id_node[i_triangle];

          pts_triangle[3*(i_triangle+N) + 0] = id_new_node;
          pts_triangle[3*(i_triangle+N) + 1] = S.p1;
          pts_triangle[3*(i_triangle+N) + 2] = S.id_node[i_triangle];
        }

        grid_tmp->ReplaceCell(S.id_cell[i_triangle], 3, &pts_triangle[3*i_triangle]);
        vtkIdType newCellId = grid_tmp->InsertNextCell(VTK_TRIANGLE, 3, &pts_triangle[3*(i_triangle + N)]);
        //vtkIdType newCellId = grid_tmp->InsertNextCell(VTK_TRIANGLE,3,pts_triangle[i_triangle+N].data());
        copyCellData(grid_tmp,S.id_cell[i_triangle],grid_tmp,newCellId);
      }

      //increment ID
      id_new_node++;
    }
  }

  //update grid
  makeCopy(grid_tmp,m_Grid);

  return(0);
}

char InsertPoints::getNewNodeType(const stencil_t &S)
{
  vtkIdType id_node1 = S.p1;
  vtkIdType id_node2 = S.p2;

  EG_VTKDCN(vtkCharArray_t, node_type, m_Grid, "node_type");
  EG_VTKDCC(vtkIntArray, cell_code, m_Grid, "cell_code");
  char type1 = node_type->GetValue(id_node1);
  char type2 = node_type->GetValue(id_node2);
  if (type1 == EG_SIMPLE_VERTEX || type2 == EG_SIMPLE_VERTEX) {
    return EG_SIMPLE_VERTEX;
  }
  //
  // With a feature tree the type of the new node is the type of the EDGE it is inserted on, by the tree's own
  // definition (the same one getEdgeType uses for the node types): a boundary-code seam, a line of the tree, or
  // nothing. Measured 2026-11-10 (the first stage of a launcher, 90 deg crease between wall and base plate): the old rule
  // below typed a node inserted between two feature-edge nodes SIMPLE whenever the parents' snap-point lists were
  // stale (two insertions on neighbouring crease edges in one pass) -- EG_FEATURE_EDGE_VERTEX (1) never reached the
  // tree branch, which asked for >= EG_BOUNDARY_EDGE_VERTEX (2); 6 of 120 crease nodes were simple after 9
  // iterations, two of them were smoothed 4 cm off the crease and the ring lost a node (two triangles cut the
  // corner by 13 mm). And a node inserted on a CHORD between two rim nodes of a flat disc (both on the same line
  // entity) was typed FEATURE_EDGE: 13 interior nodes of a nozzle exit disc, pulled onto the rim by the smoother,
  // 11 slivers below 5 deg that no later pass could touch.
  //
  if (GuiMainWindow::pointer()->getFeatureTree() && S.id_cell.size() == 2) {
    if (cell_code->GetValue(S.id_cell[0]) != cell_code->GetValue(S.id_cell[1])) {
      return EG_BOUNDARY_EDGE_VERTEX;
    }
    if (edgeAlongFeatureLine(id_node1, id_node2)) {
      return EG_FEATURE_EDGE_VERTEX;
    }
    return EG_SIMPLE_VERTEX;
  }
  // without a tree: the potential snap points and the dihedral of the working mesh, as before
  QVector <vtkIdType> PSP1 = getPotentialSnapPoints(id_node1);
  QVector <vtkIdType> PSP2 = getPotentialSnapPoints(id_node2);
  bool complex = false;
  if (PSP1.contains(id_node2) || PSP2.contains(id_node1)) {
    complex = true;
  } else if (type1 >= EG_BOUNDARY_EDGE_VERTEX && type2 >= EG_BOUNDARY_EDGE_VERTEX) {
    if (!PSP1.contains(id_node2) && !PSP2.contains(id_node1) && S.id_cell.size() == 2) {
      int bc1 = cell_code->GetValue(S.id_cell[0]);
      int bc2 = cell_code->GetValue(S.id_cell[1]);
      if (bc1 != bc2) {
        return EG_BOUNDARY_EDGE_VERTEX;
      }
      vec3_t n1 = cellNormal(m_Grid, S.id_cell[0]);
      vec3_t n2 = cellNormal(m_Grid, S.id_cell[1]);
      if (GeometryTools::angle(n1, n2) > m_FeatureAngle) {
        return EG_FEATURE_EDGE_VERTEX;
      }
    }
  }
  if (complex) {
    if (S.id_cell.size() < 1) {
      return EG_BOUNDARY_EDGE_VERTEX;
    } else if (S.id_cell.size() == 1) {
      EG_ERR_RETURN("Invalid surface mesh. Check this with 'Tools -> Check surface integrity'.");
    } else {
      if (cell_code->GetValue(S.id_cell[0]) != cell_code->GetValue(S.id_cell[1])) {
        return EG_BOUNDARY_EDGE_VERTEX;
      } else {
        if (isFeatureNode(id_node1) || isFeatureNode(id_node2)) {
          return EG_FEATURE_EDGE_VERTEX;
        } else {
          return EG_SIMPLE_VERTEX;
        }
      }
    }
  }
  return EG_SIMPLE_VERTEX;
}

int InsertPoints::getNewNodeEntity(const stencil_t &S)
{
  FeatureTree *ftree = GuiMainWindow::pointer()->getFeatureTree();
  if (!ftree) {
    return 0;
  }
  int e1 = FeatureTree::nodeEntity(m_Grid, S.p1);
  int e2 = FeatureTree::nodeEntity(m_Grid, S.p2);
  FeatureTree::EntityType t1 = ftree->entityType(e1);
  FeatureTree::EntityType t2 = ftree->entityType(e2);
  if (t1 == FeatureTree::LineEntity && e1 == e2) {
    // both ends on the same line: the edge runs along it -- unless it is a chord that skips a node of the line
    // (measured 2026-11-10: the fan edges of a nozzle exit disc, both ends on the rim, handed 2 interior nodes the
    // rim line; edgeAlongLine knows the parameters along the line)
    return edgeAlongFeatureLine(S.p1, S.p2) ? e1 : 0;
  }
  if (t1 == FeatureTree::LineEntity && ftree->isEndVertexOf(e2, e1)) {
    return e1;                    // the edge runs from a corner along e1 ...
  }
  if (t2 == FeatureTree::LineEntity && ftree->isEndVertexOf(e1, e2)) {
    return e2;                    // ... and the same the other way round
  }
  if (t1 == FeatureTree::VertexEntity && t2 == FeatureTree::VertexEntity) {
    //
    // Both ends are corners, so neither parent carries a line and there is nothing to
    // inherit. This is where the rear fin leading edge lost its entity: it is a single
    // background edge between two corners, so no node ever carried it and every node
    // refinement put on it fell through to the boundary code pair snap, which cannot tell
    // that edge from the trailing one. The tree names the line instead.
    //
    return ftree->directLineBetweenVertices(e1, e2);
  }
  //
  // Note the old "e1 == e2" shortcut is gone. It also fired for two parents on the SAME
  // corner vertex and handed the new node that vertex, which snapToEntity then pulls onto
  // the corner, collapsing the edge; and it propagated a stale id from an older tree.
  //
  return 0;                       // a chord: it crosses no single entity
}
