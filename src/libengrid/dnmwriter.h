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
#ifndef DNMWRITER_H
#define DNMWRITER_H

#include "iooperation.h"
#include "facemesh.h"

#include <QMap>
#include <QString>

/**
 * Writer of DrNUM's native mesh file (.dnm, HDF5): the face-based mesh the solver reads directly, without the
 * detour via an OpenFOAM polyMesh and drnumMeshConverter. One MSRK group; faces in the solver's order
 * (interior faces first with from < to, sorted by from then to; boundary faces grouped by code); the face
 * node lists wound outward from the "from" cell. Layout as drnum's UnstructuredMesh::writeNativeFromSideCars:
 *
 *   /mesh/nodes/{x,y,z}                 point coordinates
 *   /mesh/faces/nodes                   [n, id_0 .. id_n-1, n, ...] for every face
 *   /mesh/faces/from, /to, /code        owner of every face, neighbour of the interior faces, code of the boundary faces
 *   /mesh/faces/boundary_codes          the codes
 *   /mesh/faces/codes/<code>/ranges     [first face, end) of the code (one group), attribute "name"
 *   /mesh/cells/msrk_group, msrk_group_sizes
 *   attributes of /mesh: num_cells, num_nodes, num_faces, num_boundary_faces, num_msrk_groups
 */
class DnmWriter : public IOOperation
{

protected: // methods

  virtual void operate();

public: // methods

  DnmWriter();

  /**
   * Write a face mesh (e.g. the one-go dual) as a .dnm file.
   * @param mesh the face mesh; any face order is accepted, the writer sorts
   * @param file_name the file to write (created or truncated)
   * @param bc_names boundary code -> patch name; codes without a name get "BC_<code>"
   */
  static void writeFaceMesh(const FaceMesh &mesh, const QString &file_name, const QMap<int, QString> &bc_names);

  /**
   * Write a grid (polyhedra, or tets/pyramids/wedges/hexes) as a .dnm file; the patch names come from the
   * boundary conditions of the main window.
   */
  void writeGrid(vtkUnstructuredGrid *grid, const QString &file_name);

};

#endif // DNMWRITER_H
