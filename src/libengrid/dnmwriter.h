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
 * detour via an OpenFOAM polyMesh and drnumMeshConverter. One MSRK group; the cells renumbered so that cells
 * which share a face are close in index (reverse Cuthill-McKee -- the solver's speed depends on the cell order);
 * faces in the solver's order (interior faces first with from < to, sorted by from then to; boundary faces
 * grouped by code); the face node lists wound outward from the "from" cell. Layout as drnum's
 * UnstructuredMesh::writeNativeFromSideCars, with one dataset more (mesh_cell):
 *
 *   /mesh/nodes/{x,y,z}                 point coordinates
 *   /mesh/faces/nodes                   [n, id_0 .. id_n-1, n, ...] for every face
 *   /mesh/faces/from, /to, /code        of an interior face the cell with the smaller and the one with the larger index in
 *                                       the file; of a boundary face its cell (from) and its code
 *   /mesh/faces/boundary_codes          the codes
 *   /mesh/faces/codes/<code>/ranges     [first face, end) of the code (one group), attribute "name"
 *   /mesh/cells/msrk_group, msrk_group_sizes
 *   /mesh/cells/mesh_cell               for every cell of the file its index in the face mesh the writer was given
 *                                       (the solver does not read it)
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
   * @param mesh the face mesh; any cell and face order is accepted, the writer renumbers the cells and sorts the faces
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
