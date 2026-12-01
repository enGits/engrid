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
#ifndef createboundarylayer_H
#define createboundarylayer_H

class CreateBoundaryLayer;

#include "operation.h"
#include <vtkSmartPointer.h>

/**
 * Create the prismatic boundary layer on the current surface mesh and
 * replace the grid by the layer cells plus the new outer ("farfield") shell.
 * This is the non-GUI core of GuiCreateBoundaryLayer; the batch driver calls it directly.
 */
class CreateBoundaryLayer : public Operation
{

public: // types

  /// which side of the wall faces the layer grows into
  enum MarchingDirection { MARCH_AUTO,     ///< decide from the signed volume of the closed surface (layer grows into the enclosed fluid)
                           MARCH_NORMAL,   ///< against the wall-face normals as they are (GUI: "march in A" unchecked)
                           MARCH_REVERSE   ///< wall faces flipped first (GUI: "march in A" checked)
                         };

private: // attributes

  MarchingDirection m_MarchingDirection;
  bool m_ReverseBoundaryFaces;
  bool m_ForcePrimalLayer;
  bool m_KeepFarfield;      ///< keep the far-field patches; the displaced wall faces become the interface patch (prism/tet chain)
  int  m_InterfaceCode;     ///< boundary code of the interface patch (keep-far-field mode)
  vtkSmartPointer<vtkUnstructuredGrid> m_PrismaticGrid;  ///< the prism layer (keep-far-field mode), merged after the volume fill

protected: // methods

  virtual void operate();

public: // methods

  CreateBoundaryLayer();

  /// march into the volume on side "A" of the surface (the GUI's "march in A" check box)
  void setReverseBoundaryFaces(bool reverse) { m_MarchingDirection = reverse ? MARCH_REVERSE : MARCH_NORMAL; }

  /// batch: MARCH_AUTO needs a closed surface -- the layer then grows into the enclosed volume
  void setMarchingDirection(MarchingDirection dir) { m_MarchingDirection = dir; }

  /// ignore the polyhedral / merge-top-layer settings and build prisms only
  void setForcePrimalLayer(bool on) { m_ForcePrimalLayer = on; }

  /**
   * Keep the far-field patches in the grid (default: the grid is replaced by the layer plus its outer shell).
   * The displaced wall faces are relabelled as the interface patch "layer_top"; the prism layer is kept aside
   * (getPrismaticGrid()) for merging after the volume fill.
   */
  void setKeepFarfield(bool on) { m_KeepFarfield = on; }
  int  getInterfaceCode() const { return m_InterfaceCode; }
  vtkUnstructuredGrid* getPrismaticGrid() { return m_PrismaticGrid; }

};

#endif
