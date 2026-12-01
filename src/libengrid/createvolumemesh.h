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
#ifndef createvolumemesh_H
#define createvolumemesh_H

class CreateVolumeMesh;

#include "tetgenoperation.h"
#include "edgelengthsourcemanager.h"


class CreateVolumeMesh : public TetGenOperation
{
  
private: // attributes

  bool m_CreateBoundaryLayer;
  bool m_FirstCall;
  int  m_MaxNumPasses;   ///< TetGen passes: the second and later passes refine against the previous mesh as background (default 2)
  bool m_RefineInPlace;  ///< default true: passes after the first refine the existing mesh with per-tetrahedron volume bounds (TetGen -r); false = remesh against the previous mesh as background (the old two-pass scheme)
  double m_RefineQuality; ///< radius-edge bound of the passes after the first (default 1.6; <= 0 = none, volume-driven only); the first pass keeps 1.2
  bool m_Debug;

  vtkSmartPointer<vtkUnstructuredGrid> m_BackgroundGrid;
  

private: // methods
  
  int  numVolumeCells();
  void triangulateBoundaryLayerInterface(vtkUnstructuredGrid *shell_grid);
  

protected: // methods
  
  void createTetMesh(int max_num_passes, bool preserve_surface);

  virtual void operate();
  

public: // methods

  void setMaxNumPasses(int n) { m_MaxNumPasses = n; }
  void setRefineInPlace(bool r) { m_RefineInPlace = r; }
  void setRefineQuality(double q) { m_RefineQuality = q; }
  
  CreateVolumeMesh();
  void setBoundaryLayerOn();
  void debugOn() { m_Debug = true; }
  void debugOff() { m_Debug = false; }

};

#endif
