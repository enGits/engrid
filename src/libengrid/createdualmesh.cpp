//
// This file is part of enGrid.
//
// Copyright 2008-2014 enGits GmbH
//
// enGrid is free software: you can redistribute it and/or modify
// it under the terms of the GNU General Public License as published by
// the Free Software Foundation, either version 3 of the License, or
// (at your option) any later version.
//
// enGrid is distributed in the hope that it will be useful,
// but WITHOUT ANY WARRANTY; without even the implied warranty of
// MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
// GNU General Public License for more details.
//
// You should have received a copy of the GNU General Public License
// along with enGrid. If not, see <http://www.gnu.org/licenses/>.
//
#include "createdualmesh.h"
#include "dualiser.h"
#include "facemeshgrid.h"
#include "guimainwindow.h"

#include <vtkIntArray.h>

#include <iostream>

CreateDualMesh::CreateDualMesh()
{
  EG_TYPENAME;
  m_FeatureAngle = 30.0;
  m_SplitColumns = true;
  m_TopSplit     = 0;
  m_Validate     = true;
  m_Valid        = false;
}

void CreateDualMesh::operate()
{
  using namespace std;
  if (GuiMainWindow::pointer()->getAllVols().size() > 1) {
    EG_ERR_RETURN("The dual mesh is built for a single volume; this grid has several.");
  }
  //
  // the volume code of the primal cells carries over to the dual cells
  //
  EG_VTKDCC(vtkIntArray, cell_code, m_Grid, "cell_code");
  int volume_code = -1;
  vtkIdType num_volume = 0;
  for (vtkIdType id_cell = 0; id_cell < m_Grid->GetNumberOfCells(); ++id_cell) {
    if (isVolume(id_cell, m_Grid)) {
      if (m_Grid->GetCellType(id_cell) == VTK_POLYHEDRON) {
        EG_ERR_RETURN("The grid already holds polyhedra (a dual?); the dual is built from tets, prisms, pyramids and hexes.");
      }
      if (volume_code < 0) {
        volume_code = cell_code->GetValue(id_cell);
      }
      ++num_volume;
    }
  }
  if (num_volume == 0) {
    EG_ERR_RETURN("The grid has no volume cells; create the volume mesh first.");
  }
  //
  // the one-go dual with the defaults of the export (feature angle 30 degrees, prism columns split per side at
  // feature edges, the end rule automatic); the concave faces stay whole -- VTK and DrNUM take them, the split
  // existed for the mesh converter only
  //
  Dualiser dual(m_Grid, m_FeatureAngle, m_SplitColumns);
  dual.setVerbose(true);
  dual.setTopSplit(m_TopSplit);
  dual.setSplitConcave(false);
  dual.operate();
  m_Valid = true;
  if (m_Validate) {
    m_Valid = dual.validate();
  }
  //
  // the grid: polyhedra plus the boundary polygons
  //
  EG_VTKSP(vtkUnstructuredGrid, dual_grid);
  FaceMeshGrid::build(dual, dual_grid, volume_code);
  makeCopy(dual_grid, m_Grid);
  updateCellIndex(m_Grid);
  GuiMainWindow::pointer()->updateBoundaryCodes(true);
  cout << "[dual] the grid is now the dual: " << dual.numCells() << " polyhedra, " << dual.numFaces() << " faces, "
       << dual.totalNumNodes() << " points (primal: " << num_volume << " volume cells)";
  if (m_Validate) {
    cout << (m_Valid ? " -- validation passed" : " -- VALIDATION FAILED (see the report above)");
    if (dual.numResidualFaces() > 0) {
      cout << "; " << dual.numResidualFaces() << " faces with a non-positive sub-tet from the cell centroid (a quality warning)";
    }
  }
  cout << endl;
}
