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
#include "deletecells.h"

void DeleteCells::setTraceCells(const QVector<vtkIdType> &cells)
{
  m_TraceCells.resize(cells.size());
  std::copy(cells.begin(), cells.end(), m_TraceCells.begin());
}

void DeleteCells::getTraceCells(QVector<vtkIdType> &cells)
{
  cells.resize(m_TraceCells.size());
  std::copy(m_TraceCells.begin(), m_TraceCells.end(), cells.begin());
}

void DeleteCells::operate()
{
  EG_VTKSP(vtkUnstructuredGrid, new_grid);
  QVector<vtkIdType> new_cells;
  QVector<vtkIdType> new_nodes;
  getRestCells(m_Grid, m_DelCells, new_cells);
  getNodesFromCells(new_cells, new_nodes, m_Grid);
  allocateGrid(new_grid, new_cells.size(), new_nodes.size());
  QVector<vtkIdType> old2new_nodes(m_Grid->GetNumberOfPoints(), -1);
  QVector<vtkIdType> old2new_cells(m_Grid->GetNumberOfCells(), -1);
  {
    vtkIdType id_new = 0;
    foreach (vtkIdType id_node, new_nodes) {
      vec3_t x;
      m_Grid->GetPoints()->GetPoint(id_node, x.data());
      new_grid ->GetPoints()->SetPoint(id_new, x.data());
      copyNodeData(m_Grid, id_node, new_grid, id_new);
      old2new_nodes[id_node] = id_new;
      ++id_new;
    }
  }
  {
    foreach (vtkIdType id_cell, new_cells) {
      /*
      vtkIdType *pts, N_pts;
      m_Grid->GetCellPoints(id_cell, N_pts, pts);
      QVector<vtkIdType> new_pts(N_pts);
      for (int i = 0; i < N_pts; ++i) {
        new_pts[i] = old2new_nodes[pts[i]];
      }
      */

      vtkIdType id_new = copyCell(m_Grid, id_cell, new_grid, old2new_nodes);
      copyCellData(m_Grid, id_cell, new_grid, id_new);
      old2new_cells[id_cell] = id_new;
    }
    QList<vtkIdType> new_trace_cells;
    foreach (vtkIdType id_cell, m_TraceCells) {
      if (old2new_cells[id_cell] != -1) {
        new_trace_cells.append(old2new_cells[id_cell]);
      }
    }
    m_TraceCells.resize(new_trace_cells.size());
    std::copy(new_trace_cells.begin(), new_trace_cells.end(), m_TraceCells.begin());
  }
  makeCopy(new_grid, m_Grid);
}

