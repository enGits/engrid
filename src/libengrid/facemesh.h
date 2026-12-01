// ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// +                                                                      +
// + This file is part of enGrid.                                         +
// +                                                                      +
// + Copyright 2008-2026 enGits GmbH                                      +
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
#ifndef facemesh_H
#define facemesh_H

#include "math/mathvector.h"
#include "math/smallsquarematrix.h"

/**
 * A face-based polyhedral mesh: points, faces as node lists with owner/neighbour cells and a boundary
 * code (0 = interior). This is what the OpenFOAM polyMesh format stores and what a dual mesh naturally is.
 * The faces are expected in OpenFOAM order: interior faces first, sorted by owner then neighbour, then
 * the boundary faces grouped by boundary code.
 */
class FaceMesh
{

public:

  virtual ~FaceMesh() {}

  virtual int    totalNumNodes() const = 0;
  virtual vec3_t nodeVector(int i) const = 0;
  virtual int    numFaces() const = 0;
  virtual int    numNodes(int i) const = 0;
  virtual int    nodeIndex(int i, int j) const = 0;
  virtual int    owner(int i) const = 0;
  virtual int    neighbour(int i) const = 0;
  virtual int    boundaryCode(int i) const = 0;
  virtual int    numBCs() const = 0;
  virtual int    numCells() const = 0;

};

#endif
