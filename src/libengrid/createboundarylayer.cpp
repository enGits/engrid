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
#include "createboundarylayer.h"
#include "guimainwindow.h"
#include "createboundarylayershell.h"
#include "deletecells.h"
#include "meshpartition.h"

CreateBoundaryLayer::CreateBoundaryLayer()
{
  EG_TYPENAME;
  m_MarchingDirection = MARCH_REVERSE;
  m_ReverseBoundaryFaces = true;
  m_ForcePrimalLayer = false;
  m_KeepFarfield = false;
  m_InterfaceCode = -1;
}

void CreateBoundaryLayer::operate()
{
  if (m_MarchingDirection == MARCH_AUTO) {
    // The shell grows against the wall-face normals. A closed, consistently oriented surface with
    // positive signed volume has its normals pointing out of the enclosed fluid, i.e. the wall
    // normals point into the body: march against them as they are. Negative volume: flip first.
    double volume, openness;
    surfaceVolumeAndOpenness(m_Grid, volume, openness);
    if (openness > 1e-3) {
      EG_ERR_RETURN(QString("cannot determine the marching direction: the surface is not closed (openness %1); "
                            "choose the direction explicitly").arg(openness));
    }
    m_ReverseBoundaryFaces = (volume < 0);
    cout << "boundary layer marching direction: signed surface volume " << volume
         << (m_ReverseBoundaryFaces ? " -> wall faces flipped before marching" : " -> marching against the wall normals") << endl;
  } else {
    m_ReverseBoundaryFaces = (m_MarchingDirection == MARCH_REVERSE);
  }

  if (!GuiMainWindow::pointer()->checkCadInterfaces()) {
    GuiMainWindow::pointer()->storeCadInterfaces();
  }

  resetOrientation(m_Grid);

  CreateBoundaryLayerShell blayer;
  blayer.setGrid(m_Grid);
  blayer.setAllCells();
  blayer.setReverseBoundaryFaces(m_ReverseBoundaryFaces);
  blayer.setMarchingDirectionA(false);
  blayer.setForcePrimalLayer(m_ForcePrimalLayer);
  blayer();
  if (!blayer.success()) {
    EG_ERR_RETURN("unable to create boundary layer shell");
  }

  vtkUnstructuredGrid *prismatic_grid = blayer.getPrismaticGrid();
  MeshPartition prismatic_part(prismatic_grid, true);

  QVector<vtkIdType> shell_cells;
  getSurfaceCells(blayer.getBoundaryLayerCodes(), shell_cells, m_Grid);
  if (shell_cells.size() == 0) {
    EG_ERR_RETURN("unable to extract outer boundary layer faces");
  }
  if (m_KeepFarfield) {
    // prism/tet chain: the far field stays, the displaced wall faces bound the volume to be filled
    auto iface_bc = GuiMainWindow::pointer()->getBC(BoundaryCondition("layer_top", "patch"));
    m_InterfaceCode = iface_bc.getCode();
    EG_VTKDCC(vtkIntArray, cell_code, m_Grid, "cell_code");
    foreach (vtkIdType id_cell, shell_cells) {
      cell_code->SetValue(id_cell, m_InterfaceCode);
    }
    m_PrismaticGrid = vtkSmartPointer<vtkUnstructuredGrid>::New();
    makeCopy(prismatic_grid, m_PrismaticGrid);
    resetOrientation(m_Grid);
    createIndices(m_Grid);
    GuiMainWindow::pointer()->updateBoundaryCodes(true);
    GuiMainWindow::pointer()->updateActors();
    return;
  }

  MeshPartition shell_part(m_Grid);
  shell_part.setCells(shell_cells);
  EG_VTKSP(vtkUnstructuredGrid, shell_grid);
  shell_part.extractToVtkGrid(shell_grid);
  if (blayer.usePolyhedralBoundaryLayer() && blayer.triangulateFarfield()) {
    blayer.triangulateFarfieldSurface(shell_grid);
  }

  auto new_bc = GuiMainWindow::pointer()->getBC(BoundaryCondition("farfield", "patch"));
  EG_VTKDCC(vtkIntArray, cell_code, shell_grid, "cell_code");
  EG_VTKDCC(vtkIntArray, cell_orgdir, shell_grid, "cell_orgdir");
  EG_VTKDCC(vtkIntArray, cell_curdir, shell_grid, "cell_curdir");
  for (vtkIdType id_cell = 0; id_cell < shell_grid->GetNumberOfCells(); ++id_cell) {
    cell_code->SetValue(id_cell, new_bc.getCode());
    reorientateFace(shell_grid, id_cell);
    cell_orgdir->SetValue(id_cell, cell_curdir->GetValue(id_cell));
  }

  DeleteCells delete_cells;
  MeshPartition all(m_Grid, true);
  delete_cells.setGrid(m_Grid);
  delete_cells.setCellsToDelete(all.getCells());
  delete_cells();

  m_Part.setAllCells();
  m_Part.addPartition(prismatic_part);
  MeshPartition new_shell_part(shell_grid, true);
  m_Part.addPartition(new_shell_part);

  resetOrientation(m_Grid);
  createIndices(m_Grid);
  GuiMainWindow::pointer()->updateBoundaryCodes(true);
  GuiMainWindow::pointer()->updateActors();
}
