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
#ifndef FACEMESHGRID_H
#define FACEMESHGRID_H

#include "egvtkobject.h"
#include "facemesh.h"

#include <vector>
#include <QSet>

/**
 * Both directions between a face-based polyhedral mesh (FaceMesh: the one-go dual, the OpenFOAM polyMesh
 * picture) and enGrid's vtkUnstructuredGrid:
 *
 *  - FaceMeshGrid::build turns a FaceMesh into a grid of VTK_POLYHEDRON cells plus one surface cell per
 *    boundary face (triangle, quad or polygon) carrying the boundary code, so that the dual can be displayed
 *    and saved like any other enGrid volume grid ("dual in place");
 *  - GridFaceMesh is a FaceMesh view of a grid (polyhedra or the usual tets, pyramids, wedges, hexes) with the
 *    faces in OpenFOAM order (interior faces first, owner < neighbour, sorted by owner then neighbour; boundary
 *    faces grouped by code), the input of the DNM and polyMesh writers.
 */
class FaceMeshGrid : public EgVtkObject
{

public:

  /**
   * Build the grid of a face mesh.
   * @param mesh the face mesh (faces wound outward from the owner, OpenFOAM order)
   * @param grid the grid to fill (reset)
   * @param volume_code the cell_code of the volume cells
   */
  static void build(const FaceMesh &mesh, vtkUnstructuredGrid *grid, int volume_code);

};

class GridFaceMesh : public EgVtkObject, public FaceMesh
{

protected: // attributes

  std::vector<vec3_t> m_Points;
  std::vector<int>    m_FaceOffset;
  std::vector<int>    m_FaceNodes;
  std::vector<int>    m_Owner;
  std::vector<int>    m_Neighbour;
  std::vector<int>    m_Bc;
  QSet<int>           m_BCs;
  int                 m_NumCells;
  int                 m_NumUnassigned;   ///< boundary faces without a surface cell of the grid (they get m_UnassignedCode)
  int                 m_UnassignedCode;

public: // methods

  GridFaceMesh(vtkUnstructuredGrid *grid);

  int numUnassignedBoundaryFaces() const { return m_NumUnassigned; }
  int unassignedCode() const { return m_UnassignedCode; }

  virtual int    totalNumNodes() const         { return int(m_Points.size()); }
  virtual vec3_t nodeVector(int i) const       { return m_Points[i]; }
  virtual int    numFaces() const              { return int(m_Owner.size()); }
  virtual int    numNodes(int i) const         { return m_FaceOffset[i+1] - m_FaceOffset[i]; }
  virtual int    nodeIndex(int i, int j) const { return m_FaceNodes[m_FaceOffset[i] + j]; }
  virtual int    owner(int i) const            { return m_Owner[i]; }
  virtual int    neighbour(int i) const        { return m_Neighbour[i]; }
  virtual int    boundaryCode(int i) const     { return m_Bc[i]; }
  virtual int    numBCs() const                { return m_BCs.size(); }
  virtual int    numCells() const              { return m_NumCells; }

};

#endif // FACEMESHGRID_H
