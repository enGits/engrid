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
#include <vtkVersionMacros.h>
#include "egvtkobject.h"
#include "engrid.h"
#include "guimainwindow.h"

#include <vtkCellData.h>
#include <vtkPointData.h>
#include <vtkCellLinks.h>
#include <vtkCellType.h>
#include <vtkIdList.h>
#include <vtkCell.h>
#include <vtkGenericCell.h>
#include <vtkSignedCharArray.h>
#include <vtkCellArray.h>
#include <vtkSmartPointer.h>
#include <vtkType.h>

int EgVtkObject::DebugLevel;

void EgVtkObject::computeNormals
(
  QVector<vec3_t>     &cell_normals,
  QVector<vec3_t>     &node_normals,
  QVector<vtkIdType>  &cells,
  QVector<vtkIdType>  &nodes,
  vtkUnstructuredGrid *grid
)
{
  using namespace GeometryTools;
  
  cell_normals.resize(cells.size());
  node_normals.fill(vec3_t(0,0,0), nodes.size());
  QVector<int> g2s;
  createNodeMapping(nodes, g2s, grid);
  for (int i_cell = 0; i_cell < cells.count(); ++i_cell) {
    vtkIdType id_cell = cells[i_cell];
    EG_GET_CELL(id_cell, grid);
    cell_normals[i_cell] = cellNormal(grid, id_cell);
    cell_normals[i_cell].normalise();
    for (int i_pts = 0; i_pts < num_pts; ++i_pts) {
      if (g2s[pts[i_pts]] != -1) {
        node_normals[g2s[pts[i_pts]]] += cell_normals[i_cell];
      }
    }
  }
  for (int i_node = 0; i_node < nodes.count(); ++i_node) {
    node_normals[i_node].normalise();
    //cout << node_normals[i_node] << endl;
  }
}

void EgVtkObject::createNodeMapping
(
  QVector<vtkIdType>  &nodes,
  QVector<int>        &_nodes,
  vtkUnstructuredGrid *grid
)
{
  _nodes.fill(-1,grid->GetNumberOfPoints());
  for (int i_nodes = 0; i_nodes < nodes.size(); ++i_nodes) {
    _nodes[nodes[i_nodes]] = i_nodes;
  }
}

void EgVtkObject::createCellMapping
(
  QVector<vtkIdType>  &cells,
  QVector<int>        &_cells,
  vtkUnstructuredGrid *grid
)
{
  _cells.fill(-1,grid->GetNumberOfCells());
  for (int i_cells = 0; i_cells < cells.size(); ++i_cells) {
    _cells[cells[i_cells]] = i_cells;
  }
}

void EgVtkObject::createNodeToBcMapping
(
  QVector<QSet<int> >  &bcs,
  vtkUnstructuredGrid  *grid
)
{
  EG_BUG;
  bcs.fill(QSet<int>(), grid->GetNumberOfPoints());
  grid->BuildLinks();
#if VTK_VERSION_NUMBER >= VTK_VERSION_CHECK(9, 4, 0)
  auto abstract_links = grid->GetLinks();       // VTK 9.4 dropped GetCellLinks()
#else
  auto abstract_links = grid->GetCellLinks();
#endif
  auto cell_links = dynamic_cast<vtkCellLinks*>(abstract_links);
  EG_VTKDCC(vtkIntArray, cell_code, grid, "cell_code");
  for (vtkIdType nodeId = 0; nodeId < grid->GetNumberOfPoints(); ++nodeId) {
    int Ncells = cell_links->GetNcells(nodeId);
    for (int i = 0; i < Ncells; ++i) {
      vtkIdType id_cell = cell_links->GetCells(nodeId)[i];
      vtkIdType ct = grid->GetCellType(id_cell);
      if ((ct == VTK_TRIANGLE) || (ct = VTK_QUAD)) {
        if (cell_code->GetValue(id_cell) > 0) {
          bcs[nodeId].insert(cell_code->GetValue(id_cell));
        }
      }
    }
  }
}

void EgVtkObject::createNodeToCell
(
  QVector<vtkIdType>  &cells,
  QVector<vtkIdType>  &nodes,
  QVector<int>        &_nodes,
  QVector<QSet<int> > &n2c,
  vtkUnstructuredGrid *grid
)
{
  n2c.fill(QSet<int>(), nodes.size());
  for (vtkIdType i_cells = 0; i_cells < cells.size(); ++i_cells) {
    QList<vtkIdType> pts;
    getPointsOfCell(grid, cells[i_cells], pts);
    foreach (vtkIdType id_node, pts) {
      n2c[_nodes[id_node]].insert(i_cells);
    }
  }
}

void EgVtkObject::createNodeToCell
(
  QVector<vtkIdType>     &cells,
  QVector<vtkIdType>     &nodes,
  QVector<int>           &_nodes,
  QVector<QVector<int> > &n2c,
  vtkUnstructuredGrid    *grid
)
{
  n2c.fill(QVector<int>(), nodes.size());
  QVector<int> count(nodes.size(),0);
  std::vector<int*> fill(nodes.size(), NULL);   // write positions in the second pass
  EgCellArrayView view(grid);
  for (int pass = 0; pass < 2; ++pass) {
    if (pass == 1) {
      for (int i = 0; i < nodes.size(); ++i) {
        n2c[i].resize(count[i]);
        fill[i] = n2c[i].data();
      }
    }
    for (vtkIdType i_cells = 0; i_cells < cells.size(); ++i_cells) {
      if (egCellType(grid, cells[i_cells]) == VTK_POLYHEDRON) {
        // a polyhedron lists the points of every face, with repetitions, as before
        QList<vtkIdType> pts;
        getPointsOfCell(grid, cells[i_cells], pts);
        foreach (vtkIdType id_node, pts) {
          int i_nodes = _nodes[id_node];
          if (pass == 0) {
            ++count[i_nodes];
          } else {
            *fill[i_nodes]++ = i_cells;
          }
        }
      } else {
        vtkIdType        num_pts;
        const vtkIdType *pts;
        view.get(cells[i_cells], num_pts, pts);
        for (int j = 0; j < num_pts; ++j) {
          int i_nodes = _nodes[pts[j]];
          if (pass == 0) {
            ++count[i_nodes];
          } else {
            *fill[i_nodes]++ = i_cells;
          }
        }
      }
    }
  }
}

void EgVtkObject::addToN2N(QVector<QSet<int> > &n2n, int n1, int n2)
{
  n2n[n1].insert(n2);
  n2n[n2].insert(n1);
}

void EgVtkObject::createNodeToNode(QVector<vtkIdType> &cells, QVector<vtkIdType> &nodes, QVector<int> &_nodes, QVector<QSet<int> > &n2n, vtkUnstructuredGrid *grid)
{
  n2n.fill(QSet<int>(), nodes.size());
  foreach (vtkIdType id_cell, cells) {
    if (isSurface(id_cell, grid)) {
      EG_GET_CELL(id_cell, grid);
      QVector<int> n(num_pts);
      for (int i = 0; i < num_pts; ++i) {
        n[i] = _nodes[pts[i]];
      }
      for (int i = 0; i < num_pts - 1; ++i) {
        addToN2N(n2n, n[i], n[i+1]);
      }
      addToN2N(n2n, n.last(), n.first());
    } else {
      vtkIdType num_faces = 0;
      vtkIdType type_cell = grid->GetCellType(id_cell);

      if        (type_cell == VTK_TETRA) {
        num_faces = 4;
      } else if (type_cell == VTK_WEDGE) {
        num_faces = 5;
      } else if (type_cell == VTK_PYRAMID) {
        num_faces = 5;
      } else if (type_cell == VTK_HEXAHEDRON) {
        num_faces = 6;
      } else if (type_cell == VTK_POLYHEDRON) {
        vtkSmartPointer<vtkIdList> stream = vtkSmartPointer<vtkIdList>::New();
        grid->GetFaceStream(id_cell, stream);
        num_faces = stream->GetId(0);
      }

      for (int i = 0; i < num_faces; ++i) {
        QVector<vtkIdType> face;
        getFaceOfCell(grid, id_cell, i, face);
        QVector<int> n(face.size());
        for (int j = 0; j < face.size(); ++j) {
          n[j] = _nodes[face[j]];
        }
        for (int j = 0; j < face.size() - 1; ++j) {
          addToN2N(n2n, n[j], n[j+1]);
        }
        addToN2N(n2n, n.last(), n.first());
      }
    }



    /*
    vtkIdType *pts;
    vtkIdType  Npts;
    grid->GetCellPoints(id_cell, Npts, pts);
    vector<int> n(Npts);
    for (int i = 0; i < Npts; ++i) {
      n[i] = _nodes[pts[i]];
    }
    vtkIdType type_cell = grid->GetCellType(id_cell);
    if (type_cell == VTK_TRIANGLE) {
      addToN2N(n2n, n[0], n[1]);
      addToN2N(n2n, n[1], n[2]);
      addToN2N(n2n, n[2], n[0]);
    } else if (type_cell == VTK_QUAD) {
      addToN2N(n2n, n[0], n[1]);
      addToN2N(n2n, n[1], n[2]);
      addToN2N(n2n, n[2], n[3]);
      addToN2N(n2n, n[3], n[0]);
    } else if (type_cell == VTK_POLYGON) {
      EG_BUG;
    } else if (type_cell == VTK_TETRA) {
      addToN2N(n2n, n[0], n[1]);
      addToN2N(n2n, n[0], n[2]);
      addToN2N(n2n, n[0], n[3]);
      addToN2N(n2n, n[1], n[2]);
      addToN2N(n2n, n[1], n[3]);
      addToN2N(n2n, n[2], n[3]);
    } else if (type_cell == VTK_PYRAMID) {
      addToN2N(n2n, n[0], n[1]);
      addToN2N(n2n, n[0], n[3]);
      addToN2N(n2n, n[0], n[4]);
      addToN2N(n2n, n[1], n[2]);
      addToN2N(n2n, n[1], n[4]);
      addToN2N(n2n, n[2], n[3]);
      addToN2N(n2n, n[2], n[4]);
      addToN2N(n2n, n[3], n[4]);
    } else if (type_cell == VTK_WEDGE) {
      addToN2N(n2n, n[0], n[1]);
      addToN2N(n2n, n[0], n[2]);
      addToN2N(n2n, n[0], n[3]);
      addToN2N(n2n, n[1], n[2]);
      addToN2N(n2n, n[1], n[4]);
      addToN2N(n2n, n[2], n[5]);
      addToN2N(n2n, n[3], n[4]);
      addToN2N(n2n, n[3], n[5]);
      addToN2N(n2n, n[4], n[5]);
    } else if (type_cell == VTK_HEXAHEDRON) {
      addToN2N(n2n, n[0], n[1]);
      addToN2N(n2n, n[0], n[3]);
      addToN2N(n2n, n[0], n[4]);
      addToN2N(n2n, n[1], n[2]);
      addToN2N(n2n, n[1], n[5]);
      addToN2N(n2n, n[2], n[3]);
      addToN2N(n2n, n[2], n[6]);
      addToN2N(n2n, n[3], n[7]);
      addToN2N(n2n, n[4], n[5]);
      addToN2N(n2n, n[4], n[7]);
      addToN2N(n2n, n[5], n[6]);
      addToN2N(n2n, n[6], n[7]);
    } else if (type_cell == VTK_POLYHEDRON) {
      EG_BUG;
    }
    */
  }
}

void EgVtkObject::createNodeToNode
(
  QVector<vtkIdType>     &cells,
  QVector<vtkIdType>     &nodes,
  QVector<int>           &_nodes,
  QVector<QVector<int> > &n2n,
  vtkUnstructuredGrid    *grid
)
{
  // the neighbours of every node in insertion order, then re-ordered as the former QSet<int> per node
  // iterated them: that order reaches the results through the smoothing stencils
  std::vector< EgSmallVector<int, 16> > lists(nodes.size());
  EgCellArrayView view(grid);
  foreach (vtkIdType id_cell, cells) {
    if (isSurface(id_cell, grid)) {
      vtkIdType        num_pts;
      const vtkIdType *pts;
      view.get(id_cell, num_pts, pts);
      for (int i = 0; i < num_pts; ++i) {
        int n1 = _nodes[pts[i]];
        int n2 = _nodes[pts[(i + 1) % num_pts]];
        lists[n1].insertUnique(n2);
        lists[n2].insertUnique(n1);
      }
    } else {
      vtkIdType num_faces = 0;
      vtkIdType type_cell = grid->GetCellType(id_cell);
      if        (type_cell == VTK_TETRA) {
        num_faces = 4;
      } else if (type_cell == VTK_WEDGE) {
        num_faces = 5;
      } else if (type_cell == VTK_PYRAMID) {
        num_faces = 5;
      } else if (type_cell == VTK_HEXAHEDRON) {
        num_faces = 6;
      } else if (type_cell == VTK_POLYHEDRON) {
        vtkSmartPointer<vtkIdList> stream = vtkSmartPointer<vtkIdList>::New();
        grid->GetFaceStream(id_cell, stream);
        num_faces = stream->GetId(0);
      }
      for (int i = 0; i < num_faces; ++i) {
        QVector<vtkIdType> face;
        getFaceOfCell(grid, id_cell, i, face);
        for (int j = 0; j < face.size(); ++j) {
          int n1 = _nodes[face[j]];
          int n2 = _nodes[face[(j + 1) % face.size()]];
          lists[n1].insertUnique(n2);
          lists[n2].insertUnique(n1);
        }
      }
    }
  }
  n2n.resize(nodes.size());
  for (int i = 0; i < nodes.size(); ++i) {
    egQSetOrder(lists[i]);
    n2n[i].resize(lists[i].size());
    std::copy(lists[i].begin(), lists[i].end(), n2n[i].begin());
  }
}

void EgVtkObject::getAllCells
(
  QVector<vtkIdType>  &cells,
  vtkUnstructuredGrid *grid
)
{
  int N = 0;
  cells.resize(grid->GetNumberOfCells());
  for (vtkIdType id_cell = 0; id_cell < grid->GetNumberOfCells(); ++id_cell) {
    cells[N] = id_cell;
    ++N;
  }
}

void EgVtkObject::getAllCellsOfType
(
  vtkIdType            type,
  QVector<vtkIdType>  &cells,
  vtkUnstructuredGrid *grid
)
{
  int N = 0;
  for (vtkIdType id_cell = 0; id_cell < grid->GetNumberOfCells(); ++id_cell) {
    if (grid->GetCellType(id_cell) == type) {
      ++N;
    }
  }
  cells.resize(N);
  N = 0;
  for (vtkIdType id_cell = 0; id_cell < grid->GetNumberOfCells(); ++id_cell) {
    if (grid->GetCellType(id_cell) == type) {
      cells[N] = id_cell;
      ++N;
    }
  }
}


void EgVtkObject::getAllVolumeCells
(
  QVector<vtkIdType>  &cells,
  vtkUnstructuredGrid *grid
)
{
  int N = 0;
  for (vtkIdType id_cell = 0; id_cell < grid->GetNumberOfCells(); ++id_cell) {
    if (isVolume(id_cell, grid)) {
      ++N;
    }
  }
  cells.resize(N);
  N = 0;
  for (vtkIdType id_cell = 0; id_cell < grid->GetNumberOfCells(); ++id_cell) {
    if (isVolume(id_cell, grid)) {
      cells[N] = id_cell;
      ++N;
    }
  }
}

void EgVtkObject::getAllSurfaceCells
(
  QVector<vtkIdType>  &cells,
  vtkUnstructuredGrid *grid
)
{
  int N = 0;
  for (vtkIdType id_cell = 0; id_cell < grid->GetNumberOfCells(); ++id_cell) {
    if (isSurface(id_cell, grid)) {
      ++N;
    }
  }
  cells.resize(N);
  N = 0;
  for (vtkIdType id_cell = 0; id_cell < grid->GetNumberOfCells(); ++id_cell) {
    if (isSurface(id_cell, grid)) {
      cells[N] = id_cell;
      ++N;
    }
  }
}

void EgVtkObject::addToC2C(vtkIdType id_cell, QVector<int> &_cells, QVector<QVector<int> > &c2c, int j, vtkIdList *nds, vtkIdList *cls, vtkUnstructuredGrid *grid)
{
  c2c[_cells[id_cell]][j] = -1;
  grid->GetCellNeighbors(id_cell, nds, cls);
  if (isSurface(id_cell, grid)) {
    for (int i = 0; i < cls->GetNumberOfIds(); ++i) {
      if (cls->GetId(i) != id_cell) {
        if (_cells[cls->GetId(i)] != -1) {
          if (isSurface(cls->GetId(i), grid)) {
            c2c[_cells[id_cell]][j] = _cells[cls->GetId(i)];
          }
        }
      }
    }
  } else {
    for (int i = 0; i < cls->GetNumberOfIds(); ++i) {
      if (cls->GetId(i) != id_cell) {
        if (_cells[cls->GetId(i)] != -1) {
          if (isVolume(cls->GetId(i), grid) || c2c[_cells[id_cell]][j] == -1) {
            c2c[_cells[id_cell]][j] = _cells[cls->GetId(i)];
          }
        }
      }
    }
  }
}


void EgVtkObject::createCellToCell(QVector<vtkIdType> &cells, QVector<QVector<int> > &c2c, vtkUnstructuredGrid *grid)
{
  // GetCellNeighbors(vtkIdType id_cell, vtkIdList *ptIds, vtkIdList *id_cells)
  grid->BuildLinks();
  QVector<int> _cells;
  createCellMapping(cells, _cells, grid);
  c2c.fill(QVector<int>(), cells.size());
  EG_VTKSP(vtkIdList, nds);
  EG_VTKSP(vtkIdList, cls);
  for (int i = 0; i < cells.size(); ++i) {
    vtkIdType id_cell = cells[i];
    //vtkIdType *pts;
    //vtkIdType  Npts;
    //grid->GetCellPoints(id_cell, Npts, pts);
    QList<vtkIdType> pts;
    getPointsOfCell(grid, id_cell, pts);
    if (grid->GetCellType(id_cell) == VTK_TRIANGLE) {
      c2c[i].resize(3);
      nds->Reset();
      nds->InsertNextId(pts[0]);
      nds->InsertNextId(pts[1]);
      addToC2C(id_cell, _cells, c2c, 0, nds, cls, grid);
      nds->Reset();
      nds->InsertNextId(pts[1]);
      nds->InsertNextId(pts[2]);
      addToC2C(id_cell, _cells, c2c, 1, nds, cls, grid);
      nds->Reset();
      nds->InsertNextId(pts[2]);
      nds->InsertNextId(pts[0]);
      addToC2C(id_cell, _cells, c2c, 2, nds, cls, grid);
    } else if (grid->GetCellType(id_cell) == VTK_QUAD) {
      c2c[i].resize(4);
      nds->Reset();
      nds->InsertNextId(pts[0]);
      nds->InsertNextId(pts[1]);
      addToC2C(id_cell, _cells, c2c, 0, nds, cls, grid);
      nds->Reset();
      nds->InsertNextId(pts[1]);
      nds->InsertNextId(pts[2]);
      addToC2C(id_cell, _cells, c2c, 1, nds, cls, grid);
      nds->Reset();
      nds->InsertNextId(pts[2]);
      nds->InsertNextId(pts[3]);
      addToC2C(id_cell, _cells, c2c, 2, nds, cls, grid);
      nds->Reset();
      nds->InsertNextId(pts[3]);
      nds->InsertNextId(pts[0]);
      addToC2C(id_cell, _cells, c2c, 3, nds, cls, grid);
    } else if (grid->GetCellType(id_cell) == VTK_POLYGON) {
      c2c[i].resize(pts.size());
      pts.append(pts[0]);
      for (int i = 0; i < pts.size() - 1; ++i) {
        nds->Reset();
        nds->InsertNextId(pts[i]);
        nds->InsertNextId(pts[i+1]);
        addToC2C(id_cell, _cells, c2c, i, nds, cls, grid);
      }
    } else if (grid->GetCellType(id_cell) == VTK_TETRA) {
      c2c[i].resize(4);
      nds->Reset();
      nds->InsertNextId(pts[0]);
      nds->InsertNextId(pts[1]);
      nds->InsertNextId(pts[2]);
      addToC2C(id_cell, _cells, c2c, 0, nds, cls, grid);
      nds->Reset();
      nds->InsertNextId(pts[0]);
      nds->InsertNextId(pts[1]);
      nds->InsertNextId(pts[3]);
      addToC2C(id_cell, _cells, c2c, 1, nds, cls, grid);
      nds->Reset();
      nds->InsertNextId(pts[0]);
      nds->InsertNextId(pts[3]);
      nds->InsertNextId(pts[2]);
      addToC2C(id_cell, _cells, c2c, 2, nds, cls, grid);
      nds->Reset();
      nds->InsertNextId(pts[1]);
      nds->InsertNextId(pts[2]);
      nds->InsertNextId(pts[3]);
      addToC2C(id_cell, _cells, c2c, 3, nds, cls, grid);
    } else if (grid->GetCellType(id_cell) == VTK_PYRAMID) {
      c2c[i].resize(5);
      nds->Reset();
      nds->InsertNextId(pts[0]);
      nds->InsertNextId(pts[1]);
      nds->InsertNextId(pts[2]);
      nds->InsertNextId(pts[3]);
      addToC2C(id_cell, _cells, c2c, 0, nds, cls, grid);
      nds->Reset();
      nds->InsertNextId(pts[0]);
      nds->InsertNextId(pts[1]);
      nds->InsertNextId(pts[4]);
      addToC2C(id_cell, _cells, c2c, 1, nds, cls, grid);
      nds->Reset();
      nds->InsertNextId(pts[1]);
      nds->InsertNextId(pts[2]);
      nds->InsertNextId(pts[4]);
      addToC2C(id_cell, _cells, c2c, 2, nds, cls, grid);
      nds->Reset();
      nds->InsertNextId(pts[2]);
      nds->InsertNextId(pts[3]);
      nds->InsertNextId(pts[4]);
      addToC2C(id_cell, _cells, c2c, 3, nds, cls, grid);
      nds->Reset();
      nds->InsertNextId(pts[3]);
      nds->InsertNextId(pts[0]);
      nds->InsertNextId(pts[4]);
      addToC2C(id_cell, _cells, c2c, 4, nds, cls, grid);
    } else if (grid->GetCellType(id_cell) == VTK_WEDGE) {
      c2c[i].resize(5);
      nds->Reset();
      nds->InsertNextId(pts[0]);
      nds->InsertNextId(pts[1]);
      nds->InsertNextId(pts[2]);
      addToC2C(id_cell, _cells, c2c, 0, nds, cls, grid);
      nds->Reset();
      nds->InsertNextId(pts[3]);
      nds->InsertNextId(pts[4]);
      nds->InsertNextId(pts[5]);
      addToC2C(id_cell, _cells, c2c, 1, nds, cls, grid);
      nds->Reset();
      nds->InsertNextId(pts[0]);
      nds->InsertNextId(pts[1]);
      nds->InsertNextId(pts[4]);
      nds->InsertNextId(pts[3]);
      addToC2C(id_cell, _cells, c2c, 2, nds, cls, grid);
      nds->Reset();
      nds->InsertNextId(pts[1]);
      nds->InsertNextId(pts[4]);
      nds->InsertNextId(pts[5]);
      nds->InsertNextId(pts[2]);
      addToC2C(id_cell, _cells, c2c, 3, nds, cls, grid);
      nds->Reset();
      nds->InsertNextId(pts[0]);
      nds->InsertNextId(pts[2]);
      nds->InsertNextId(pts[5]);
      nds->InsertNextId(pts[3]);
      addToC2C(id_cell, _cells, c2c, 4, nds, cls, grid);
    } else if (grid->GetCellType(id_cell) == VTK_HEXAHEDRON) {
      c2c[i].resize(6);
      nds->Reset();
      nds->InsertNextId(pts[0]);
      nds->InsertNextId(pts[3]);
      nds->InsertNextId(pts[2]);
      nds->InsertNextId(pts[1]);
      addToC2C(id_cell, _cells, c2c, 0, nds, cls, grid);
      nds->Reset();
      nds->InsertNextId(pts[4]);
      nds->InsertNextId(pts[5]);
      nds->InsertNextId(pts[6]);
      nds->InsertNextId(pts[7]);
      addToC2C(id_cell, _cells, c2c, 1, nds, cls, grid);
      nds->Reset();
      nds->InsertNextId(pts[0]);
      nds->InsertNextId(pts[1]);
      nds->InsertNextId(pts[5]);
      nds->InsertNextId(pts[4]);
      addToC2C(id_cell, _cells, c2c, 2, nds, cls, grid);
      nds->Reset();
      nds->InsertNextId(pts[3]);
      nds->InsertNextId(pts[7]);
      nds->InsertNextId(pts[6]);
      nds->InsertNextId(pts[2]);
      addToC2C(id_cell, _cells, c2c, 3, nds, cls, grid);
      nds->Reset();
      nds->InsertNextId(pts[0]);
      nds->InsertNextId(pts[4]);
      nds->InsertNextId(pts[7]);
      nds->InsertNextId(pts[3]);
      addToC2C(id_cell, _cells, c2c, 4, nds, cls, grid);
      nds->Reset();
      nds->InsertNextId(pts[1]);
      nds->InsertNextId(pts[2]);
      nds->InsertNextId(pts[6]);
      nds->InsertNextId(pts[5]);
      addToC2C(id_cell, _cells, c2c, 5, nds, cls, grid);
    } else if (grid->GetCellType(id_cell) == VTK_POLYHEDRON) {
      EG_VTKSP(vtkIdList, stream);
      grid->GetFaceStream(id_cell, stream);
      int num_faces = stream->GetId(0);
      c2c[i].resize(num_faces);
      int id = 1;
      for (int i_face = 0; i_face < num_faces; ++i_face) {
        nds->Reset();
        int num_pts = stream->GetId(id++);
        for (int i_pt = 0; i_pt < num_pts; ++i_pt) {
          nds->InsertNextId(stream->GetId(id++));
        }
        addToC2C(id_cell, _cells, c2c, i_face, nds, cls, grid);
      }
    }
  }
}

bool EgVtkObject::isVolume(vtkIdType id_cell, vtkUnstructuredGrid *grid)
{
  bool isVol = false;
  if      (grid->GetCellType(id_cell) == VTK_TETRA)      isVol = true;
  else if (grid->GetCellType(id_cell) == VTK_PYRAMID)    isVol = true;
  else if (grid->GetCellType(id_cell) == VTK_WEDGE)      isVol = true;
  else if (grid->GetCellType(id_cell) == VTK_HEXAHEDRON) isVol = true;
  else if (grid->GetCellType(id_cell) == VTK_POLYHEDRON) isVol = true;
  return isVol;
}

bool EgVtkObject::isSurface(vtkIdType id_cell, vtkUnstructuredGrid *grid)
{
  int type_cell = egCellType(grid, id_cell);
  return type_cell == VTK_TRIANGLE || type_cell == VTK_QUAD || type_cell == VTK_POLYGON;
}

void EgVtkObject::updateCellIndex(vtkUnstructuredGrid *grid)
{
  if (!grid->GetCellData()->GetArray("cell_index")) {
    EG_VTKSP(vtkLongArray_t, cell_index);
    cell_index->SetName("cell_index");
    cell_index->SetNumberOfValues(grid->GetNumberOfCells());
    grid->GetCellData()->AddArray(cell_index);
  }
  EG_VTKDCC(vtkLongArray_t, cell_index, grid, "cell_index");
  for (vtkIdType id_cell = 0; id_cell < grid->GetNumberOfCells(); ++id_cell) {
    cell_index->SetValue(id_cell, id_cell);
  }
}

void EgVtkObject::updateNodeIndex(vtkUnstructuredGrid *grid)
{
  if (!grid->GetPointData()->GetArray("node_index")) {
    EG_VTKSP(vtkLongArray_t, node_index);
    node_index->SetName("node_index");
    node_index->SetNumberOfValues(grid->GetNumberOfPoints());
    grid->GetPointData()->AddArray(node_index);
  }
  EG_VTKDCN(vtkLongArray_t, node_index, grid, "node_index");
  for (vtkIdType pointId = 0; pointId < grid->GetNumberOfPoints(); ++pointId) {
    node_index->SetValue(pointId, pointId);
  }
}

void EgVtkObject::addToPolyData
(
  QVector<vtkIdType>  &cells,
  vtkPolyData         *pdata,
  vtkUnstructuredGrid *grid
)
{
  updateCellIndex(grid);
  updateNodeIndex(grid);
  QVector<vtkIdType> nodes;
  QVector<int>       _nodes;
  getNodesFromCells(cells, nodes, grid);
  createNodeMapping(nodes, _nodes, grid);
  EG_VTKSP(vtkDoubleArray, pcoords);
  pcoords->SetNumberOfComponents(3);
  pcoords->SetNumberOfTuples(nodes.size());
  EG_VTKSP(vtkPoints, points);
  points->SetData(pcoords);
  pdata->SetPoints(points);
  pdata->Allocate(cells.size());
  if (!pdata->GetCellData()->GetArray("cell_index")) {
    EG_VTKSP(vtkLongArray_t, cell_index);
    cell_index->SetName("cell_index");
    //cell_index->SetNumberOfValues(cells.size());
    pdata->GetCellData()->AddArray(cell_index);
  }
  if (!pdata->GetPointData()->GetArray("node_index")) {
    EG_VTKSP(vtkLongArray_t, node_index);
    node_index->SetName("node_index");
    //node_index->SetNumberOfValues(nodes.size());
    pdata->GetPointData()->AddArray(node_index);
  }
  EG_VTKDCC(vtkLongArray_t, pd_cell_index, pdata, "cell_index");
  EG_VTKDCN(vtkLongArray_t, pd_node_index, pdata, "node_index");
  pd_cell_index->SetNumberOfValues(cells.size());
  pd_node_index->SetNumberOfValues(nodes.size());
  for (int i_cell = 0; i_cell < cells.size(); ++i_cell) {
    vtkIdType id_cell = cells[i_cell];
    vtkIdType cell_type = grid->GetCellType(id_cell);
    if ((cell_type != VTK_TRIANGLE) && (cell_type != VTK_QUAD)) {
      EG_ERR_RETURN("unsupported cell type for this operation");
    }
    EG_GET_CELL(id_cell, grid);
    vtkSmartPointer<vtkIdList> new_pts = vtkSmartPointer<vtkIdList>::New();
    new_pts->SetNumberOfIds(num_pts);
    for (int i = 0; i < num_pts; ++i) {
      new_pts->SetId(i, _nodes[pts[i]]);
    }
    vtkIdType new_cell_id = pdata->InsertNextCell(cell_type, new_pts);
    pd_cell_index->SetValue(new_cell_id, id_cell);
  }
  for (int i_node = 0; i_node < nodes.size(); ++i_node) {
    vec3_t x;
    grid->GetPoints()->GetPoint(nodes[i_node], x.data());
    pdata->GetPoints()->SetPoint(i_node, x.data());
    pd_node_index->SetValue(i_node, nodes[i_node]);
  }
}

#define EGVTKOBJECT_COPYCELLDATA(FIELD,TYPE) \
{ \
  static int eg_hint_old_ = -1; \
  static int eg_hint_new_ = -1; \
  vtkDataArray *eg_old_ = egGetDataArray(old_grid->GetCellData(), FIELD, eg_hint_old_); \
  if (eg_old_) { \
    vtkDataArray *eg_new_ = egGetDataArray(new_grid->GetCellData(), FIELD, eg_hint_new_); \
    TYPE *var1 = vtkArrayDownCast<TYPE>(eg_old_); \
    TYPE *var2 = eg_new_ ? vtkArrayDownCast<TYPE>(eg_new_) : NULL; \
    if (!var1 || !var2) { \
      EG_ERR_RETURN(QString("data array '") + FIELD + "' is missing in the target grid or has the wrong type"); \
    } \
    var2->SetValue(newId, var1->GetValue(oldId)); \
  } \
}

void EgVtkObject::copyCellData
(
  vtkUnstructuredGrid *old_grid, 
  vtkIdType            oldId, 
  vtkUnstructuredGrid *new_grid,
  vtkIdType            newId
)
{
  EGVTKOBJECT_COPYCELLDATA("vtk_type",    vtkIntArray);
  EGVTKOBJECT_COPYCELLDATA("cell_code",   vtkIntArray);
  EGVTKOBJECT_COPYCELLDATA("cell_orgdir", vtkIntArray);
  EGVTKOBJECT_COPYCELLDATA("cell_curdir", vtkIntArray);
  EGVTKOBJECT_COPYCELLDATA("cell_voldir", vtkIntArray);
  EGVTKOBJECT_COPYCELLDATA("cell_index",  vtkLongArray_t);
  EGVTKOBJECT_COPYCELLDATA("cell_subres", vtkDoubleArray);
  EGVTKOBJECT_COPYCELLDATA("cell_layer_step", vtkIntArray);
  EGVTKOBJECT_COPYCELLDATA("cell_layer_rim", vtkIntArray);
}

// the fields the per-element copies above handle, for the bulk copies
static const char *eg_cell_data_fields[] = { "vtk_type", "cell_code", "cell_orgdir", "cell_curdir", "cell_voldir", "cell_index", "cell_subres", "cell_layer_step", "cell_layer_rim", NULL };
static const char *eg_node_data_fields[] = { "node_status", "node_layer", "node_index", "node_specified_density", "node_meshdensity_desired", "node_layer_type", "node_feature_edges",
                                             "node_type", "node_feature_entity", "node_pindex", "base_node_id", "layer_y0", "layer_height", "layer_s", "layer_n", "node_curvature_radius", "node_curvature_source", NULL };

static void egCopyFields(vtkDataSetAttributes *old_data, vtkDataSetAttributes *new_data, const char **fields,
                         vtkIdType old_start, vtkIdType new_start, vtkIdType num, vtkIdList *old_ids, vtkIdList *new_ids)
{
  for (const char **name = fields; *name; ++name) {
    vtkDataArray *a_old = old_data->GetArray(*name);
    if (a_old) {
      vtkDataArray *a_new = new_data->GetArray(*name);
      if (!a_new || a_new->GetDataType() != a_old->GetDataType()) {
        EG_ERR_RETURN(QString("data array '") + *name + "' is missing in the target grid or has the wrong type");
      }
      if (old_ids) {
        a_new->InsertTuples(new_ids, old_ids, a_old);
      } else if (num > 0) {
        a_new->InsertTuples(new_start, num, old_start, a_old);
      }
    }
  }
}

void EgVtkObject::copyCellData(vtkUnstructuredGrid *old_grid, vtkIdType old_start, vtkUnstructuredGrid *new_grid, vtkIdType new_start, vtkIdType num)
{
  egCopyFields(old_grid->GetCellData(), new_grid->GetCellData(), eg_cell_data_fields, old_start, new_start, num, NULL, NULL);
}

void EgVtkObject::copyCellData(vtkUnstructuredGrid *old_grid, vtkIdList *old_ids, vtkUnstructuredGrid *new_grid, vtkIdList *new_ids)
{
  egCopyFields(old_grid->GetCellData(), new_grid->GetCellData(), eg_cell_data_fields, 0, 0, 0, old_ids, new_ids);
}

void EgVtkObject::copyNodeData(vtkUnstructuredGrid *old_grid, vtkIdType old_start, vtkUnstructuredGrid *new_grid, vtkIdType new_start, vtkIdType num)
{
  egCopyFields(old_grid->GetPointData(), new_grid->GetPointData(), eg_node_data_fields, old_start, new_start, num, NULL, NULL);
}

void EgVtkObject::copyNodeData(vtkUnstructuredGrid *old_grid, vtkIdList *old_ids, vtkUnstructuredGrid *new_grid, vtkIdList *new_ids)
{
  egCopyFields(old_grid->GetPointData(), new_grid->GetPointData(), eg_node_data_fields, 0, 0, 0, old_ids, new_ids);
}

#define EGVTKOBJECT_COPYNODEDATA(FIELD,TYPE) \
{ \
  static int eg_hint_old_ = -1; \
  static int eg_hint_new_ = -1; \
  vtkDataArray *eg_old_ = egGetDataArray(old_grid->GetPointData(), FIELD, eg_hint_old_); \
  if (eg_old_) { \
    vtkDataArray *eg_new_ = egGetDataArray(new_grid->GetPointData(), FIELD, eg_hint_new_); \
    TYPE *var1 = vtkArrayDownCast<TYPE>(eg_old_); \
    TYPE *var2 = eg_new_ ? vtkArrayDownCast<TYPE>(eg_new_) : NULL; \
    if (!var1 || !var2) { \
      EG_ERR_RETURN(QString("data array '") + FIELD + "' is missing in the target grid or has the wrong type"); \
    } \
    var2->SetValue(newId, var1->GetValue(oldId)); \
  } \
}

void EgVtkObject::copyNodeData
(
  vtkUnstructuredGrid *old_grid, 
  vtkIdType            oldId, 
  vtkUnstructuredGrid *new_grid,
  vtkIdType            newId
)
{
  EGVTKOBJECT_COPYNODEDATA("node_status", vtkIntArray);
  EGVTKOBJECT_COPYNODEDATA("node_layer", vtkIntArray);
  EGVTKOBJECT_COPYNODEDATA("node_index", vtkLongArray_t);
  EGVTKOBJECT_COPYNODEDATA("node_specified_density", vtkIntArray);
  EGVTKOBJECT_COPYNODEDATA("node_meshdensity_desired",  vtkDoubleArray);
  EGVTKOBJECT_COPYNODEDATA("node_curvature_radius",  vtkDoubleArray);
  EGVTKOBJECT_COPYNODEDATA("node_curvature_source",  vtkIntArray);
  //EGVTKOBJECT_COPYNODEDATA("node_meshdensity_current",  vtkDoubleArray);
  EGVTKOBJECT_COPYNODEDATA("node_type",  vtkCharArray_t);
  EGVTKOBJECT_COPYNODEDATA("node_feature_entity", vtkIntArray);
  EGVTKOBJECT_COPYNODEDATA("node_pindex", vtkLongArray_t);
  EGVTKOBJECT_COPYNODEDATA("base_node_id", vtkLongArray_t);
  EGVTKOBJECT_COPYNODEDATA("layer_y0", vtkDoubleArray);
  EGVTKOBJECT_COPYNODEDATA("layer_height", vtkDoubleArray);
  EGVTKOBJECT_COPYNODEDATA("layer_s", vtkDoubleArray);
  EGVTKOBJECT_COPYNODEDATA("layer_n", vtkIntArray);
}

#define EGVTKOBJECT_CREATECELLFIELD(FIELD,TYPE,OW) \
if (!grid->GetCellData()->GetArray(FIELD)) { \
  EG_VTKSP(TYPE, var); \
  var->SetName(FIELD); \
  var->SetNumberOfValues(Ncells); \
  grid->GetCellData()->AddArray(var); \
  for (vtkIdType i = 0; i < Ncells; ++i) { /* the grid holds no cells yet right after allocateGrid: zero the allocated count, not GetNumberOfCells() (2026-10-22) */ \
    var->SetValue(i,0); \
  } \
} else if (OW) { \
  EG_VTKDCC(TYPE, var, grid, FIELD); \
  var->SetNumberOfValues(Ncells); \
  for (vtkIdType i = 0; i < Ncells; ++i) { /* the grid holds no cells yet right after allocateGrid: zero the allocated count, not GetNumberOfCells() (2026-10-22) */ \
    var->SetValue(i,0); \
  } \
}

#define EGVTKOBJECT_CREATENODEFIELD(FIELD,TYPE,OW) \
if (!grid->GetPointData()->GetArray(FIELD)) { \
  EG_VTKSP(TYPE, var); \
  var->SetName(FIELD); \
  var->SetNumberOfValues(Nnodes); \
  grid->GetPointData()->AddArray(var); \
  for (vtkIdType i = 0; i < Nnodes; ++i) { \
    var->SetValue(i,0); \
  } \
} else if (OW) { \
  EG_VTKDCN(TYPE, var, grid, FIELD); \
  var->SetNumberOfValues(Nnodes); \
  for (vtkIdType i = 0; i < Nnodes; ++i) { \
    var->SetValue(i,0); \
  } \
}

void EgVtkObject::createBasicFields(vtkUnstructuredGrid *grid, vtkIdType num_cells, vtkIdType num_nodes, bool overwrite)
{
  if (num_cells == -1) {
    num_cells = grid->GetNumberOfCells();
  }
  if (num_nodes == -1) {
    num_nodes = grid->GetNumberOfPoints();
  }
  createBasicNodeFields(grid, num_nodes, overwrite);
  createBasicCellFields(grid, num_cells, overwrite);
}

void EgVtkObject::createBasicCellFields(vtkUnstructuredGrid *grid, vtkIdType Ncells, bool overwrite)
{
  EGVTKOBJECT_CREATECELLFIELD("vtk_type" ,         vtkIntArray, overwrite);
  EGVTKOBJECT_CREATECELLFIELD("cell_code",         vtkIntArray, overwrite);
  EGVTKOBJECT_CREATECELLFIELD("cell_index",        vtkLongArray_t, overwrite);
  EGVTKOBJECT_CREATECELLFIELD("cell_orgdir",       vtkIntArray, overwrite); // original orientation
  EGVTKOBJECT_CREATECELLFIELD("cell_curdir",       vtkIntArray, overwrite); // current orientation
  EGVTKOBJECT_CREATECELLFIELD("cell_voldir",       vtkIntArray, overwrite); // volume orientation -- only valid for a single (i.e. the current) volume
  EGVTKOBJECT_CREATECELLFIELD("cell_mesh_quality", vtkDoubleArray, overwrite); // generic field to store different quality measures
  EGVTKOBJECT_CREATECELLFIELD("cell_subres",       vtkDoubleArray, overwrite); // mesh size for sub-cell resolution (DrNUM)
  EGVTKOBJECT_CREATECELLFIELD("cell_layer_step",   vtkIntArray, overwrite);    // 1 = a pyramid or tetrahedron of the prism layer closing a step between columns of different layer counts (DivideShellLayer); the dualiser continues its column split along them
  EGVTKOBJECT_CREATECELLFIELD("cell_layer_rim",    vtkIntArray, overwrite);    // 1 = a side face of the prism layer where it ends on a patch without a layer (TerminateShellLayer): it belongs to the layer, not to the fill
}

void EgVtkObject::createBasicNodeFields(vtkUnstructuredGrid *grid, vtkIdType Nnodes, bool overwrite)
{
  EGVTKOBJECT_CREATENODEFIELD("node_status",               vtkIntArray,    overwrite);
  EGVTKOBJECT_CREATENODEFIELD("node_layer",                vtkIntArray,    overwrite);
  EGVTKOBJECT_CREATENODEFIELD("node_index",                vtkLongArray_t, overwrite);
  EGVTKOBJECT_CREATENODEFIELD("node_specified_density",    vtkIntArray,    overwrite); //density index from table
  EGVTKOBJECT_CREATENODEFIELD("node_meshdensity_desired",  vtkDoubleArray, overwrite); //what we want
  EGVTKOBJECT_CREATENODEFIELD("node_curvature_radius",    vtkDoubleArray, overwrite); // the radius the "nodes per quarter circle" rule used at the node (UpdateDesiredMeshDensity)
  EGVTKOBJECT_CREATENODEFIELD("node_curvature_source",    vtkIntArray,    overwrite); // where node_curvature_radius came from: 0 facet value, 1 normal fit, 2 line fit, 3 budget exhausted, 4 flat facet, 5 corner (UpdateDesiredMeshDensity)
  EGVTKOBJECT_CREATENODEFIELD("node_type",                 vtkCharArray_t,   overwrite); //node type
  EGVTKOBJECT_CREATENODEFIELD("node_type_counter",         vtkIntArray,    overwrite);
  EGVTKOBJECT_CREATENODEFIELD("node_layer_type",           vtkIntArray,    overwrite); // the layer's classification: 0 none, 1 normal, 2 edge, 3 corner
  EGVTKOBJECT_CREATENODEFIELD("node_feature_edges",        vtkIntArray,    overwrite); // feature edges at the node (layer feature angle)
  // reference into the FeatureTree of the background geometry; entity ids start at 1, so the
  // zero-fill of the macro means "no entity" and a node created by a path which does not set
  // it is detectable rather than claiming entity 0
  EGVTKOBJECT_CREATENODEFIELD("node_feature_entity",       vtkIntArray,    overwrite); // counter field to delay node type demotion
  EGVTKOBJECT_CREATENODEFIELD("node_pindex",               vtkLongArray_t, overwrite);
  EGVTKOBJECT_CREATENODEFIELD("node_mesh_quality",         vtkDoubleArray, overwrite); // generic field to store different quality measures
  EGVTKOBJECT_CREATENODEFIELD("base_node_id",              vtkLongArray_t, overwrite); // wall node index for extruded BL nodes (debug)
  // the layer spacing per wall node (VolumeMesher::layerFields): y0, s and N from the layer rules and the layer
  // thickness the shell takes as its height field; in the lists so that they follow the nodes through every copy
  // and split (an array outside the lists is left stale by allocateGrid, 2026-10-21)
  EGVTKOBJECT_CREATENODEFIELD("layer_y0",                  vtkDoubleArray, overwrite);
  EGVTKOBJECT_CREATENODEFIELD("layer_height",              vtkDoubleArray, overwrite);
  EGVTKOBJECT_CREATENODEFIELD("layer_s",                   vtkDoubleArray, overwrite);
  EGVTKOBJECT_CREATENODEFIELD("layer_n",                   vtkIntArray,    overwrite);
}

void EgVtkObject::allocateGrid(vtkUnstructuredGrid *grid, vtkIdType Ncells, vtkIdType Nnodes, bool create_fields)
{
  grid->Reset();
  EG_VTKSP(vtkPoints, points);
  // TetGen and the geometry operations use doubles. Rounding their coordinates
  // to vtkPoints' default float storage can collapse or invert valid cells.
  points->SetDataTypeToDouble();
  points->SetNumberOfPoints(Nnodes);
  grid->SetPoints(points);
  grid->Allocate(Ncells,max(vtkIdType(1),Ncells/10));
  if (create_fields) {
    createBasicFields(grid, Ncells, Nnodes, true);
  }
}

vec3_t EgVtkObject::cellCentre(vtkUnstructuredGrid *grid, vtkIdType id_cell)
{
  vec3_t x,xc(0,0,0);
  EG_GET_CELL(id_cell, grid);
  double f = 1.0/num_pts;
  for (int i_pts = 0; i_pts < num_pts; ++i_pts) {
    grid->GetPoint(pts[i_pts], x.data());
    xc += f*x;
  }
  return xc;
}

double EgVtkObject::faceAngle(vtkUnstructuredGrid *grid, vtkIdType id_face1, vtkIdType id_face2)
{
  QList<vtkIdType> edge_nodes;
  sharedNodesOfCells(grid, id_face1, id_face2, edge_nodes);
  if (edge_nodes.size() != 2) {
    EG_BUG;
  }
  vec3_t x1, x2;
  grid->GetPoint(edge_nodes[0], x1.data());
  grid->GetPoint(edge_nodes[1], x2.data());
  vec3_t xf1 = cellCentre(grid, id_face1);
  vec3_t xf2 = cellCentre(grid, id_face2);
  vec3_t xe  = 0.5*(x1 + x2);
  vec3_t xfe = 0.5*(xf1 + xf2);
  vec3_t n1  = cellNormal(grid, id_face1);
  vec3_t n2  = cellNormal(grid, id_face2);
  vec3_t ve  = xe - xfe;
  double alpha = angle(n1, n2);
  if ((n1 + n2)*ve < 0) {
    return -alpha;
  }
  return alpha;
}

void EgVtkObject::getRestCells(vtkUnstructuredGrid      *grid, 
                               const QVector<vtkIdType> &cells,
                               QVector<vtkIdType>       &rest_cells)
{
  QVector<bool> is_in_cells(grid->GetNumberOfCells(), false);
  foreach (vtkIdType id_cell, cells) {
    is_in_cells[id_cell] = true;
  }
  rest_cells.resize(grid->GetNumberOfCells() - cells.size());
  int i_rest_cells = 0;
  for (vtkIdType id_cell = 0; id_cell < grid->GetNumberOfCells(); ++id_cell) {
    if (!is_in_cells[id_cell]) {
      rest_cells[i_rest_cells] = id_cell;
      ++i_rest_cells;
    }
  }
}

void EgVtkObject::makeCopy(vtkUnstructuredGrid *src, vtkUnstructuredGrid *dst, bool copy_data)
{
  allocateGrid(dst, src->GetNumberOfCells(), src->GetNumberOfPoints(), copy_data);
  for (vtkIdType id_node = 0; id_node < src->GetNumberOfPoints(); ++id_node) {
    vec3_t x;
    src->GetPoints()->GetPoint(id_node, x.data());
    dst->GetPoints()->SetPoint(id_node, x.data());
  }
  if (copy_data) {
    copyNodeData(src, 0, dst, 0, src->GetNumberOfPoints());
  }
  for (vtkIdType id_cell = 0; id_cell < src->GetNumberOfCells(); ++id_cell) {
    vtkIdType id_new_cell = copyCell(src, id_cell, dst);
    /*
    if (id_cell == 2995) {
      vtkUnstructuredGrid *G = dst;
      EG_VTKSP(vtkIdList, stream);
      vtkIdType type_cell = G->GetCellType(id_cell);
      if (type_cell == VTK_POLYHEDRON) {
        G->GetFaceStream(id_cell, stream);
      } else {
        G->GetCellPoints(id_cell, stream);
      }
      QList<int> ids;
      vtkIdList2QContainer(stream, ids);
      vtkIdType *pointer = stream->GetPointer(18);
      cerr << "break" << endl;
    }
    */
  }
  /*
  if (!dbg) return;

  {
    vtkIdType id_cell = 2995;
    vtkUnstructuredGrid *G = src;
    EG_VTKSP(vtkIdList, stream);
    vtkIdType type_cell = G->GetCellType(id_cell);
    if (type_cell == VTK_POLYHEDRON) {
      G->GetFaceStream(id_cell, stream);
    } else {
      G->GetCellPoints(id_cell, stream);
    }
    QList<int> ids;
    vtkIdList2QContainer(stream, ids);
    vtkIdType *pointer = stream->GetPointer(18);
    cerr << "break" << endl;
  }
  {
    vtkIdType id_cell = 2995;
    vtkUnstructuredGrid *G = dst;
    EG_VTKSP(vtkIdList, stream);
    vtkIdType type_cell = G->GetCellType(id_cell);
    if (type_cell == VTK_POLYHEDRON) {
      G->GetFaceStream(id_cell, stream);
    } else {
      G->GetCellPoints(id_cell, stream);
    }
    QList<int> ids;
    vtkIdList2QContainer(stream, ids);
    vtkIdType *pointer = stream->GetPointer(18);
    cerr << "break" << endl;
  }
  */
  if (copy_data) {
    copyCellData(src, 0, dst, 0, src->GetNumberOfCells());   // the new cell ids equal the old ones
  }
}

void EgVtkObject::makeCopyNoAlloc(vtkUnstructuredGrid *src, vtkUnstructuredGrid *dst)
{
  for (vtkIdType id_node = 0; id_node < src->GetNumberOfPoints(); ++id_node) {
    vec3_t x;
    src->GetPoints()->GetPoint(id_node, x.data());
    dst->GetPoints()->SetPoint(id_node, x.data());
  }
  copyNodeData(src, 0, dst, 0, src->GetNumberOfPoints());
  for (vtkIdType id_cell = 0; id_cell < src->GetNumberOfCells(); ++id_cell) {
    vtkIdType cell_type = src->GetCellType(id_cell);
    vtkIdType id_new_cell;
    if (cell_type == VTK_POLYHEDRON) {
      vtkSmartPointer<vtkIdList> stream = vtkSmartPointer<vtkIdList>::New();
      src->GetFaceStream(id_cell, stream);
      id_new_cell = dst->InsertNextCell(cell_type, stream);
    } else {
      EG_GET_CELL(id_cell, src);
      id_new_cell = dst->InsertNextCell(cell_type, num_pts, pts);
    }
  }
  copyCellData(src, 0, dst, 0, src->GetNumberOfCells());   // the new cell ids equal the old ones
}

void EgVtkObject::reorientateFace(vtkUnstructuredGrid *grid, vtkIdType id_face)
{
  EG_VTKDCC(vtkIntArray, cell_curdir, grid, "cell_curdir");
  EG_GET_CELL(id_face, grid);
  QVector<vtkIdType> new_pts(num_pts);
  for (int i = 0; i < num_pts; ++i) {
    new_pts[i] = pts[num_pts - i - 1];
  }
  if (cell_curdir->GetValue(id_face) == 0) {
    cell_curdir->SetValue(id_face, 1);
  } else {
    cell_curdir->SetValue(id_face, 0);
  }
  grid->ReplaceCell(id_face, num_pts, new_pts.data());
}

void EgVtkObject::surfaceVolumeAndOpenness(vtkUnstructuredGrid *grid, double &volume, double &openness)
{
  volume = 0;
  vec3_t area_sum(0, 0, 0);
  double area_total = 0;
  for (vtkIdType id_cell = 0; id_cell < grid->GetNumberOfCells(); ++id_cell) {
    if (!isSurface(id_cell, grid)) {
      continue;
    }
    EG_GET_CELL(id_cell, grid);
    QVector<vec3_t> x(num_pts);
    vec3_t xc(0, 0, 0);
    for (int i = 0; i < num_pts; ++i) {
      grid->GetPoint(pts[i], x[i].data());
      xc += x[i];
    }
    xc *= 1.0/num_pts;
    vec3_t A(0, 0, 0);   // area vector by the right-hand rule (fan around the centre)
    for (int i = 0; i < num_pts; ++i) {
      vec3_t u = x[i] - xc;
      vec3_t v = x[(i + 1) % num_pts] - xc;
      A += 0.5*u.cross(v);
    }
    volume     += (xc*A)/3.0;
    area_sum   += A;
    area_total += A.abs();
  }
  openness = (area_total > 0) ? area_sum.abs()/area_total : 1.0;
}

void EgVtkObject::resetOrientation(vtkUnstructuredGrid *grid)
{
  EG_VTKDCC(vtkIntArray, cell_orgdir, grid, "cell_orgdir");
  EG_VTKDCC(vtkIntArray, cell_curdir, grid, "cell_curdir");
  EG_VTKDCC(vtkIntArray, cell_voldir, grid, "cell_voldir");
  QVector<vtkIdType> faces;
  getAllSurfaceCells(faces, grid);
  foreach (vtkIdType id_face, faces) {
    if (cell_curdir->GetValue(id_face) != cell_orgdir->GetValue(id_face)) {
      reorientateFace(grid, id_face);
      cell_curdir->SetValue(id_face, cell_orgdir->GetValue(id_face));
    }
    cell_voldir->SetValue(id_face, 0);
  }
}

vtkIdType EgVtkObject::findVolumeCell(vtkUnstructuredGrid *grid, vtkIdType id_surf, g2l_t _nodes, l2g_t cells, g2l_t _cells, l2l_t n2c)
{
  EG_GET_CELL(id_surf, grid);
  QVector<QSet<int> > inters(num_pts-1);
  qcontIntersection(n2c[_nodes[pts[0]]], n2c[_nodes[pts[1]]], inters[0]);
  int i_pts = 2;
  while (i_pts < num_pts) {
    qcontIntersection(inters[i_pts-2], n2c[_nodes[pts[i_pts]]], inters[i_pts-1]);
    ++i_pts;
  }
  if (inters[num_pts-2].size() == 0) {
    return -1;
  } else if (inters[num_pts-2].size() > 2) {
    EG_BUG;
  }
  vtkIdType id_vol = -1;
  foreach (int i_cells, inters[num_pts-2]) {
    if (cells[i_cells] != id_surf) {
      id_vol = cells[i_cells];
    }
  }
  return id_vol;
}

void EgVtkObject::setBoundaryCodes(const QSet<int> &bcs)
{
  m_BoundaryCodes = bcs;
}

QSet<int> EgVtkObject::getBoundaryCodes()
{
  return m_BoundaryCodes;
}

void EgVtkObject::createIndices(vtkUnstructuredGrid *grid)
{
  if (!grid->GetCellData()->GetArray("cell_index")) {
    EG_VTKSP(vtkLongArray_t, var);
    var->SetName("cell_index");
    var->SetNumberOfValues(grid->GetNumberOfCells());
    grid->GetCellData()->AddArray(var);
  } else {
    EG_VTKDCC(vtkLongArray_t, var, grid, "cell_index");
    var->SetNumberOfValues(grid->GetNumberOfCells());
  }
  EG_VTKDCC(vtkLongArray_t, cell_index, grid, "cell_index");
  for (vtkIdType id_cell = 0; id_cell < grid->GetNumberOfCells(); ++id_cell) {
    cell_index->SetValue(id_cell, id_cell);
  }
  
  if (!grid->GetCellData()->GetArray("vtk_type")) {
    EG_VTKSP(vtkIntArray, var);
    var->SetName("vtk_type");
    var->SetNumberOfValues(grid->GetNumberOfCells());
    grid->GetCellData()->AddArray(var);
  } else {
    EG_VTKDCC(vtkIntArray, var, grid, "vtk_type");
    var->SetNumberOfValues(grid->GetNumberOfCells());
  }
  EG_VTKDCC(vtkIntArray, vtk_type, grid, "vtk_type");
  for (vtkIdType id_cell = 0; id_cell < grid->GetNumberOfCells(); ++id_cell) {
    vtk_type->SetValue(id_cell, grid->GetCellType(id_cell));
  }
  
  if (!grid->GetCellData()->GetArray("node_index")) {
    EG_VTKSP(vtkLongArray_t, var);
    var->SetName("node_index");
    var->SetNumberOfValues(grid->GetNumberOfPoints());
    grid->GetPointData()->AddArray(var);
  } else {
    EG_VTKDCC(vtkLongArray_t, var, grid, "node_index");
    var->SetNumberOfValues(grid->GetNumberOfPoints());
  }
  EG_VTKDCN(vtkLongArray_t, node_index, grid, "node_index");
  for (vtkIdType id_node = 0; id_node < grid->GetNumberOfPoints(); ++id_node) {
    node_index->SetValue(id_node, id_node);
  }
}

BoundaryCondition EgVtkObject::getBC(int bc)
{
  return GuiMainWindow::pointer()->getBC(bc);
}

int EgVtkObject::getSet(QString group, QString key, int value, int& variable)
{
  QSettings *qset = GuiMainWindow::settings();
  QString typed_key = "int/" + key;
  if(group!=QObject::tr("General")) qset->beginGroup(group);
  //if key=value pair not found in settings file, write it
  if (!qset->contains(typed_key)) qset->setValue(typed_key,value);
  //read key value from settings file and assign it to variable
  variable = (qset->value(typed_key,variable)).toInt();
  if(group!=QObject::tr("General")) qset->endGroup();
  return(variable);
}

double EgVtkObject::getSet(QString group, QString key, double value, double& variable)
{
  QSettings *qset = GuiMainWindow::settings();
  QString typed_key = "double/" + key;
  if(group!=QObject::tr("General")) qset->beginGroup(group);
  //if key=value pair not found in settings file, write it
  if (!qset->contains(typed_key)) qset->setValue(typed_key,value);
  //read key value from settings file and assign it to variable
  variable = (qset->value(typed_key,variable)).toDouble();
  if(group!=QObject::tr("General")) qset->endGroup();
  return(variable);
}

bool EgVtkObject::getSet(QString group, QString key, bool value, bool& variable)
{
  QSettings *qset = GuiMainWindow::settings();
  QString typed_key = "bool/" + key;
  if(group!=QObject::tr("General")) qset->beginGroup(group);
  Qt::CheckState state = (Qt::CheckState) ( value ? 2 : 0 );
  //if key=value pair not found in settings file, write it
  if (!qset->contains(typed_key)) qset->setValue(typed_key,state);
  //read key value from settings file and assign it to variable
  variable = (qset->value(typed_key,variable)).toBool();
  if(group!=QObject::tr("General")) qset->endGroup();
  return(variable);
}

QString EgVtkObject::getSet(QString group, QString key, QString value, QString& variable)
{
  QSettings *qset = GuiMainWindow::settings();
  QString typed_key;
  typed_key = QObject::tr("QString/") + key;
  if (group != QObject::tr("General")) qset->beginGroup(group);
  //if key=value pair not found in settings file, write it
  if (!qset->contains(typed_key)) qset->setValue(typed_key, value);
  //read key value from settings file and assign it to variable
  variable = (qset->value(typed_key)).toString();
  if (group != QObject::tr("General")) qset->endGroup();
  return(variable);
}

QString EgVtkObject::getSet(QString group, QString key, QString value, QString& variable, int type)
{
  QSettings *qset = GuiMainWindow::settings();
  QString typed_key;
  if (type == 0) {
    typed_key = QObject::tr("QString/") + key;
  }
  else if (type == 1) {
    typed_key = QObject::tr("Filename/") + key;
  }
  else {
    typed_key = QObject::tr("Directory/") + key;
  }
  if (group != QObject::tr("General")) qset->beginGroup(group);
  //if key=value pair not found in settings file, write it
  if (!qset->contains(typed_key)) qset->setValue(typed_key, value);
  //read key value from settings file and assign it to variable
  variable = (qset->value(typed_key)).toString();
  if (group != QObject::tr("General")) qset->endGroup();
  return(variable);
}

void EgVtkObject::writeGrid(vtkUnstructuredGrid *grid, QString name)
{
  QVector<vtkIdType> cells;
  getAllCells(cells, grid);
  name = GuiMainWindow::pointer()->getCwd() + "/" + name + ".vtu";
  writeCells(grid, cells, name);
}

void EgVtkObject::getAllNodeDataNames(QVector<QString> &field_names, vtkUnstructuredGrid *grid)
{
  int N = grid->GetPointData()->GetNumberOfArrays();
  field_names.resize(N);
  for (int i = 0; i < N; ++i) {
    field_names[i] = grid->GetPointData()->GetArrayName(i);
  }
}

void EgVtkObject::getAllCellDataNames(QVector<QString> &field_names, vtkUnstructuredGrid *grid)
{
  int N = grid->GetCellData()->GetNumberOfArrays();
  field_names.resize(N);
  for (int i = 0; i < N; ++i) {
    field_names[i] = grid->GetCellData()->GetArrayName(i);
  }
}

QString EgVtkObject::stripFromExtension(QString file_name)
{
  int i = file_name.size() - 1;
  while ((i > 0) && (file_name[i] != '.') && (file_name[i] != '/') && (file_name[i] != '\\')) {
    --i;
  }
  if (file_name[i] == '.') {
    return file_name.left(i);
  }
  return file_name;
}

QString EgVtkObject::getExtension(QString file_name)
{
  int i = file_name.size();
  while ((i > 0) && (file_name[i] != '.') && (file_name[i] != '/') && (file_name[i] != '\\')) {
    --i;
  }
  if (file_name[i] == '.') {
    return (file_name.right(file_name.size() - i - 1)).toLower();
  }
  return "";
}

///////////////////////////////////////////

void EgVtkObject::getFaceOfCell(vtkUnstructuredGrid *grid, vtkIdType id_cell, int i_face, QVector<vtkIdType> &ids)
{
  vtkIdType type_cell = grid->GetCellType(id_cell);
  ids.clear();
  EG_VTKSP(vtkIdList, stream);
  QVector<vtkIdType> pts;
  if (type_cell == VTK_POLYHEDRON) {
    grid->GetFaceStream(id_cell, stream);
  } else {
    grid->GetCellPoints(id_cell, stream);
  }
  vtkIdList2QContainer(stream, pts);

  if (type_cell == VTK_TETRA) {
    if      (i_face == 0) { ids.resize(3);  ids[0] = pts[2];  ids[1] = pts[1];  ids[2] = pts[0]; }
    else if (i_face == 1) { ids.resize(3);  ids[0] = pts[1];  ids[1] = pts[3];  ids[2] = pts[0]; }
    else if (i_face == 2) { ids.resize(3);  ids[0] = pts[3];  ids[1] = pts[2];  ids[2] = pts[0]; }
    else if (i_face == 3) { ids.resize(3);  ids[0] = pts[2];  ids[1] = pts[3];  ids[2] = pts[1]; }

  } else if (type_cell == VTK_PYRAMID) {
    if      (i_face == 0) { ids.resize(4);  ids[0] = pts[0];  ids[1] = pts[3];  ids[2] = pts[2];  ids[3] = pts[1]; }
    else if (i_face == 1) { ids.resize(3);  ids[0] = pts[0];  ids[1] = pts[1];  ids[2] = pts[4]; }
    else if (i_face == 2) { ids.resize(3);  ids[0] = pts[1];  ids[1] = pts[2];  ids[2] = pts[4]; }
    else if (i_face == 3) { ids.resize(3);  ids[0] = pts[2];  ids[1] = pts[3];  ids[2] = pts[4]; }
    else if (i_face == 4) { ids.resize(3);  ids[0] = pts[3];  ids[1] = pts[0];  ids[2] = pts[4]; }

  } else if (type_cell == VTK_WEDGE) {
    if      (i_face == 0) { ids.resize(3);  ids[0] = pts[0];  ids[1] = pts[1];  ids[2] = pts[2]; }
    else if (i_face == 1) { ids.resize(3);  ids[0] = pts[3];  ids[1] = pts[5];  ids[2] = pts[4]; }
    else if (i_face == 2) { ids.resize(4);  ids[0] = pts[3];  ids[1] = pts[4];  ids[2] = pts[1];  ids[3] = pts[0]; }
    else if (i_face == 3) { ids.resize(4);  ids[0] = pts[1];  ids[1] = pts[4];  ids[2] = pts[5];  ids[3] = pts[2]; }
    else if (i_face == 4) { ids.resize(4);  ids[0] = pts[0];  ids[1] = pts[2];  ids[2] = pts[5];  ids[3] = pts[3]; }

  } else if (type_cell == VTK_HEXAHEDRON) {
    if      (i_face == 0) { ids.resize(4);  ids[0] = pts[0];  ids[1] = pts[3];  ids[2] = pts[2];  ids[3] = pts[1]; }
    else if (i_face == 1) { ids.resize(4);  ids[0] = pts[4];  ids[1] = pts[5];  ids[2] = pts[6];  ids[3] = pts[7]; }
    else if (i_face == 2) { ids.resize(4);  ids[0] = pts[0];  ids[1] = pts[1];  ids[2] = pts[5];  ids[3] = pts[4]; }
    else if (i_face == 3) { ids.resize(4);  ids[0] = pts[3];  ids[1] = pts[7];  ids[2] = pts[6];  ids[3] = pts[2]; }
    else if (i_face == 4) { ids.resize(4);  ids[0] = pts[0];  ids[1] = pts[4];  ids[2] = pts[7];  ids[3] = pts[3]; }
    else if (i_face == 5) { ids.resize(4);  ids[0] = pts[1];  ids[1] = pts[2];  ids[2] = pts[6];  ids[3] = pts[5]; }

  } else if (type_cell == VTK_POLYHEDRON) {
    vtkIdType num_faces = pts[0];
    if (i_face >= num_faces) {
      EG_BUG;
    }
    int id = 1;
    for (int i = 0; i < i_face; ++i) {
      id += pts[id] + 1;
    }
    ids.resize(pts[id]);
    for (int i = 0; i < ids.size(); ++i) {
      ids[i] = pts[id + 1 + i];
    }

  } else {
    EG_BUG; // not implemented
  }
}

vec3_t EgVtkObject::getNormalOfCell(vtkUnstructuredGrid *grid, vtkIdType id_cell, int i_face)
{
  QVector<vtkIdType> ids;
  getFaceOfCell(grid, id_cell, i_face, ids);
  if (ids.size() == 0) {
    EG_BUG;
  }
  QVector<vec3_t> x(ids.size() + 1);
  vec3_t xc(0,0,0);
  for (int i = 0; i < ids.size(); ++i) {
    grid->GetPoint(ids[i], x[i].data());
    xc += x[i];
  }
  x[ids.size()] = x[0];
  xc *= 1.0/ids.size();
  vec3_t n(0,0,0);
  for (int i = 0; i < ids.size(); ++i) {
    vec3_t u = x[i] - xc;
    vec3_t v = x[i+1] - xc;
    n += 0.5*u.cross(v);
  }
  return n;
}

vec3_t EgVtkObject::getCentreOfCellFace(vtkUnstructuredGrid *grid, vtkIdType id_cell, int i_face)
{
  QVector<vtkIdType> ids;
  getFaceOfCell(grid, id_cell, i_face, ids);
  if (ids.size() == 0) {
    EG_BUG;
  }
  vec3_t xc(0,0,0), x;
  for (int i = 0; i < ids.size(); ++i) {
    grid->GetPoint(ids[i], x.data());
    xc += x;
  }
  xc *= 1.0/ids.size();
  return xc;
}

void EgVtkObject::getEdgeOfCell(vtkUnstructuredGrid *grid, vtkIdType id_cell, int i_edge, QVector<vtkIdType> &ids)
{
  ids.clear();
  EG_GET_CELL(id_cell, grid);
  if (type_cell == VTK_TETRA) {
    ids.resize(2);
    if      (i_edge == 0) { ids[0] = pts[0]; ids[1] = pts[1]; }
    else if (i_edge == 1) { ids[0] = pts[0]; ids[1] = pts[2]; }
    else if (i_edge == 2) { ids[0] = pts[0]; ids[1] = pts[3]; }
    else if (i_edge == 3) { ids[0] = pts[1]; ids[1] = pts[2]; }
    else if (i_edge == 4) { ids[0] = pts[1]; ids[1] = pts[3]; }
    else if (i_edge == 5) { ids[0] = pts[2]; ids[1] = pts[3]; }
  } else {
    EG_BUG; // not implemented
  }
}

bool EgVtkObject::saveGrid(vtkUnstructuredGrid* a_grid, QString file_name)
{
  file_name += ".vtu";
  addVtkTypeInfo(a_grid);
  addCellQualityInfo(a_grid);
  createIndices(a_grid);
  EG_VTKSP(vtkXMLUnstructuredGridWriter,vtu);
  vtu->SetFileName(qPrintable(file_name));
  vtu->SetDataModeToBinary();
  vtu->SetInputData(a_grid);
  vtu->Write();
  if(vtu->GetErrorCode()) {
    return false;
  }
  else {
    return true;
  }
}

void EgVtkObject::addVtkTypeInfo(vtkUnstructuredGrid* a_grid)
{
  EG_VTKSP(vtkIntArray, vtk_type);
  vtk_type->SetName("vtk_type");
  vtk_type->SetNumberOfValues(a_grid->GetNumberOfCells());
  //EG_VTKDCC(vtkDoubleArray, cell_VA, a_grid, "cell_VA");
  for (vtkIdType cellId = 0; cellId < a_grid->GetNumberOfCells(); ++cellId) {
    vtk_type->SetValue(cellId, a_grid->GetCellType(cellId));
    //cell_VA->SetValue(cellId, GeometryTools::cellVA(a_grid, cellId, true));
  }
  a_grid->GetCellData()->AddArray(vtk_type);
}

void EgVtkObject::addCellQualityInfo(vtkUnstructuredGrid* a_grid)
{
  EG_VTKSP(vtkDoubleArray, volume);
  EG_VTKSP(vtkDoubleArray, edge_max);
  EG_VTKSP(vtkDoubleArray, edge_min);
  EG_VTKSP(vtkDoubleArray, tri_max);
  EG_VTKSP(vtkDoubleArray, tri_min);
  EG_VTKSP(vtkDoubleArray, pyr_min);
  EG_VTKSP(vtkDoubleArray, jac_min);
  volume->SetName("cell_volume");
  edge_max->SetName("cell_edge_max");
  edge_min->SetName("cell_edge_min");
  tri_max->SetName("cell_tri_angle_max");
  tri_min->SetName("cell_tri_angle_min");
  pyr_min->SetName("cell_face_pyramid_min");
  jac_min->SetName("cell_jacobian_min");
  vtkIdType n_cells = a_grid->GetNumberOfCells();
  volume->SetNumberOfValues(n_cells);
  edge_max->SetNumberOfValues(n_cells);
  edge_min->SetNumberOfValues(n_cells);
  tri_max->SetNumberOfValues(n_cells);
  tri_min->SetNumberOfValues(n_cells);
  pyr_min->SetNumberOfValues(n_cells);
  jac_min->SetNumberOfValues(n_cells);
  //
  // Two signed measures which show an inverted cell where the volume does not (a folded prism keeps a positive
  // volume from the decomposition about its centre -- ConcaveConvexKnife S1, 2026-10-16: 6.45e-7 on the prism
  // whose top triangle had flipped):
  //  cell_face_pyramid_min -- checkMesh's face pyramids: the volume of the pyramid from each face to the cell
  //                           centre (OpenFOAM's estimate of the centre), as a fraction of the cell's volume,
  //                           the smallest of them; negative = the centre lies outside that face = inverted
  //  cell_jacobian_min     -- the scaled Jacobian at the corners (the triple product of the three edges at a
  //                           corner over the product of their lengths, VTK's orientation), the smallest;
  //                           negative = a folded corner; tets, wedges, pyramids (base corners), hexahedra
  // VTK's faces of its linear 3D cells have outward normals.
  //
  auto point = [&](vtkIdType id) { vec3_t x; a_grid->GetPoint(id, x.data()); return x; };
  auto scaled_triple = [](const vec3_t &e1, const vec3_t &e2, const vec3_t &e3) -> double {
    double l = e1.abs()*e2.abs()*e3.abs();
    if (l < 1e-300) return 0.0;
    vec3_t c = e2.cross(e3);
    return (e1*c)/l;
  };
  auto face_pyramid_min = [&](vtkGenericCell *cell) -> double {
    int n_faces = cell->GetNumberOfFaces();
    if (n_faces < 4) return 1.0;
    std::vector<vec3_t> fc(n_faces), fn(n_faces);   // face centres (OpenFOAM: the area-weighted fan about the mean) and area vectors
    vec3_t c_est(0,0,0);
    for (int i = 0; i < n_faces; ++i) {
      vtkCell *face = cell->GetFace(i);
      int n = face->GetNumberOfPoints();
      vec3_t mean(0,0,0);
      for (int j = 0; j < n; ++j) mean += point(face->GetPointId(j));
      mean *= 1.0/n;
      vec3_t sum_n(0,0,0), sum_ac(0,0,0);
      double sum_a = 0;
      for (int j = 0; j < n; ++j) {
        vec3_t p1 = point(face->GetPointId(j)), p2 = point(face->GetPointId((j + 1) % n));
        vec3_t u1 = p1 - mean, u2 = p2 - mean;
        vec3_t nf = 0.5*u1.cross(u2);
        double a = nf.abs();
        sum_n += nf;
        sum_a += a;
        sum_ac += a*((1.0/3.0)*(p1 + p2 + mean));
      }
      fn[i] = sum_n;
      fc[i] = (sum_a > 1e-300) ? (1.0/sum_a)*sum_ac : mean;
      c_est += fc[i];
    }
    c_est *= 1.0/n_faces;
    vec3_t c_vol(0,0,0);
    double v3 = 0;
    for (int i = 0; i < n_faces; ++i) {
      double pyr3 = fn[i]*(fc[i] - c_est);
      c_vol += pyr3*((3.0/4.0)*fc[i] + (1.0/4.0)*c_est);
      v3 += pyr3;
    }
    vec3_t cc = (fabs(v3) > 1e-300) ? (1.0/v3)*c_vol : c_est;
    double v3_total = 0, pyr3_min = EG_LARGE_REAL;
    for (int i = 0; i < n_faces; ++i) {
      double pyr3 = fn[i]*(fc[i] - cc);
      v3_total += pyr3;
      pyr3_min = std::min(pyr3_min, pyr3);
    }
    if (cell->GetCellType() == VTK_POLYHEDRON && v3_total < 0) {   // enGrid's polyhedra are not guaranteed outward: take the orientation of the whole
      v3_total = -v3_total;
      pyr3_min = EG_LARGE_REAL;
      for (int i = 0; i < n_faces; ++i) pyr3_min = std::min(pyr3_min, -(fn[i]*(fc[i] - cc)));
    }
    if (fabs(v3_total) < 1e-300) return (pyr3_min < 0) ? -1.0 : 0.0;
    return pyr3_min/fabs(v3_total);
  };
  auto jacobian_min = [&](vtkGenericCell *cell) -> double {
    int type = cell->GetCellType();
    vtkIdType *ids = cell->GetPointIds()->GetPointer(0);
    double j_min = 1.0;
    if (type == VTK_TETRA) {
      vec3_t p[4];
      for (int i = 0; i < 4; ++i) p[i] = point(ids[i]);
      // the base (0,1,2) has its normal toward 3: positive for a sound cell, the same sign at every corner
      double j = scaled_triple(p[1] - p[0], p[2] - p[0], p[3] - p[0]);
      j_min = std::min(j_min, j);
      j_min = std::min(j_min, scaled_triple(p[2] - p[1], p[0] - p[1], p[3] - p[1]));
      j_min = std::min(j_min, scaled_triple(p[0] - p[2], p[1] - p[2], p[3] - p[2]));
      j_min = std::min(j_min, scaled_triple(p[1] - p[3], p[0] - p[3], p[2] - p[3]));
    } else if (type == VTK_WEDGE) {
      vec3_t p[6];
      for (int i = 0; i < 6; ++i) p[i] = point(ids[i]);
      // the base (0,1,2) has its normal away from (3,4,5): the triple product with the column is negative for a sound cell
      for (int k = 0; k < 3; ++k) {
        int k1 = (k + 1) % 3, k2 = (k + 2) % 3;
        j_min = std::min(j_min, -scaled_triple(p[k1] - p[k], p[k2] - p[k], p[k + 3] - p[k]));
        j_min = std::min(j_min,  scaled_triple(p[k1 + 3] - p[k + 3], p[k2 + 3] - p[k + 3], p[k] - p[k + 3]));
      }
    } else if (type == VTK_PYRAMID) {
      vec3_t p[5];
      for (int i = 0; i < 5; ++i) p[i] = point(ids[i]);
      // the base (0,1,2,3) has its normal toward the apex
      for (int k = 0; k < 4; ++k) {
        j_min = std::min(j_min, scaled_triple(p[(k + 1) % 4] - p[k], p[(k + 3) % 4] - p[k], p[4] - p[k]));
      }
    } else if (type == VTK_HEXAHEDRON) {
      vec3_t p[8];
      for (int i = 0; i < 8; ++i) p[i] = point(ids[i]);
      // the bottom (0,1,2,3) has its normal toward the top (4,5,6,7)
      for (int k = 0; k < 4; ++k) {
        int k1 = (k + 1) % 4, k3 = (k + 3) % 4;
        j_min = std::min(j_min,  scaled_triple(p[k1] - p[k], p[k3] - p[k], p[k + 4] - p[k]));
        j_min = std::min(j_min, -scaled_triple(p[k1 + 4] - p[k + 4], p[k3 + 4] - p[k + 4], p[k] - p[k + 4]));
      }
    }
    return j_min;
  };
  // the three angles of a triangle, degrees
  auto tri_angles = [&](vtkIdType a, vtkIdType b, vtkIdType c, double &lo, double &hi) {
    vec3_t x[3];
    a_grid->GetPoint(a, x[0].data());
    a_grid->GetPoint(b, x[1].data());
    a_grid->GetPoint(c, x[2].data());
    for (int i = 0; i < 3; ++i) {
      vec3_t u = x[(i + 1) % 3] - x[i], v = x[(i + 2) % 3] - x[i];
      double alpha = GeometryTools::rad2deg(GeometryTools::angle(u, v));
      lo = std::min(lo, alpha);
      hi = std::max(hi, alpha);
    }
  };
  EG_VTKSP(vtkGenericCell, cell);
  for (vtkIdType id_cell = 0; id_cell < n_cells; ++id_cell) {
    a_grid->GetCell(id_cell, cell);
    double l_max = 0, l_min = EG_LARGE_REAL;
    for (int i = 0; i < cell->GetNumberOfEdges(); ++i) {
      vtkCell *edge = cell->GetEdge(i);
      if (edge->GetNumberOfPoints() < 2) continue;
      vec3_t x1, x2;
      a_grid->GetPoint(edge->GetPointId(0), x1.data());
      a_grid->GetPoint(edge->GetPointId(edge->GetNumberOfPoints() - 1), x2.data());
      double l = (x1 - x2).abs();
      l_max = std::max(l_max, l);
      l_min = std::min(l_min, l);
    }
    if (l_min > l_max) l_min = 0;
    double v = GeometryTools::cellVA(a_grid, id_cell, true);
    if (a_grid->GetCellType(id_cell) == VTK_POLYHEDRON) {
      // the divergence theorem over the faces, each face a fan about its first node
      v = 0;
      for (int i = 0; i < cell->GetNumberOfFaces(); ++i) {
        vtkCell *face = cell->GetFace(i);
        vec3_t x0;
        a_grid->GetPoint(face->GetPointId(0), x0.data());
        for (int j = 1; j + 1 < face->GetNumberOfPoints(); ++j) {
          vec3_t x1, x2;
          a_grid->GetPoint(face->GetPointId(j), x1.data());
          a_grid->GetPoint(face->GetPointId(j + 1), x2.data());
          v += (x0*(x1.cross(x2)))/6.0;
        }
      }
      v = fabs(v);
    }
    volume->SetValue(id_cell, v);
    edge_max->SetValue(id_cell, l_max);
    edge_min->SetValue(id_cell, l_min);
    double a_lo = 0, a_hi = 0;
    if (a_grid->GetCellType(id_cell) == VTK_WEDGE) {
      a_lo = 180; a_hi = 0;
      tri_angles(cell->GetPointId(0), cell->GetPointId(1), cell->GetPointId(2), a_lo, a_hi);
      tri_angles(cell->GetPointId(3), cell->GetPointId(4), cell->GetPointId(5), a_lo, a_hi);
    } else if (a_grid->GetCellType(id_cell) == VTK_TRIANGLE) {
      a_lo = 180; a_hi = 0;
      tri_angles(cell->GetPointId(0), cell->GetPointId(1), cell->GetPointId(2), a_lo, a_hi);
    }
    tri_max->SetValue(id_cell, a_hi);
    tri_min->SetValue(id_cell, a_lo);
    if (cell->GetCellDimension() == 3) {
      pyr_min->SetValue(id_cell, face_pyramid_min(cell));
      jac_min->SetValue(id_cell, jacobian_min(cell));
    } else {
      pyr_min->SetValue(id_cell, 1.0);
      jac_min->SetValue(id_cell, 1.0);
    }
  }
  a_grid->GetCellData()->AddArray(volume);
  a_grid->GetCellData()->AddArray(edge_max);
  a_grid->GetCellData()->AddArray(edge_min);
  a_grid->GetCellData()->AddArray(tri_max);
  a_grid->GetCellData()->AddArray(tri_min);
  a_grid->GetCellData()->AddArray(pyr_min);
  a_grid->GetCellData()->AddArray(jac_min);
}

vtkIdType EgVtkObject::addGrid(vtkUnstructuredGrid *main_grid, vtkUnstructuredGrid *grid_to_add, vtkIdType offset)
{
  EG_VTKSP(vtkUnstructuredGrid, main_copy);
  makeCopy(main_grid, main_copy);
  allocateGrid(main_grid, main_copy->GetNumberOfCells() + grid_to_add->GetNumberOfCells(), main_copy->GetNumberOfPoints() + grid_to_add->GetNumberOfPoints());
  makeCopyNoAlloc(main_copy, main_grid);
  for (vtkIdType id_node = 0; id_node < grid_to_add->GetNumberOfPoints(); ++id_node) {
    vec3_t x;
    grid_to_add->GetPoints()->GetPoint(id_node, x.data());
    main_grid->GetPoints()->SetPoint(offset + id_node, x.data());
    copyNodeData(grid_to_add, id_node, main_grid, offset + id_node);
  }
  for (vtkIdType id_cell = 0; id_cell < grid_to_add->GetNumberOfCells(); ++id_cell) {
    /*
    vtkIdType N_pts, *pts;
    vtkIdType type_cell = grid_to_add->GetCellType(id_cell);
    grid_to_add->GetCellPoints(id_cell, N_pts, pts);
    QVector <vtkIdType> new_pts(N_pts);
    for(int i=0;i<N_pts;i++) new_pts[i] = offset + pts[i];
    */
    vtkIdType id_new_cell = copyCell(grid_to_add, id_cell, main_grid, offset);
    copyCellData(grid_to_add, id_cell, main_grid, id_new_cell);
  }
  return( offset + grid_to_add->GetNumberOfPoints() );
}

QSet<int> EgVtkObject::getAllBoundaryCodes(vtkUnstructuredGrid *grid)
{
  EG_VTKDCC(vtkIntArray, cell_code, grid, "cell_code");
  QSet<int> bcs;
  for (vtkIdType id_cell = 0; id_cell < grid->GetNumberOfCells(); ++id_cell) {
    if (isSurface(id_cell, grid)) {
      bcs.insert(cell_code->GetValue(id_cell));
    }
  }
  return bcs;
}

bool EgVtkObject::cellContainsNode(vtkUnstructuredGrid *grid, vtkIdType id_cell, vtkIdType id_node)
{
  if (grid->GetCellType(id_cell) == VTK_POLYHEDRON) {
    QVector<vtkIdType> pts;
    getPointsOfCell(grid, id_cell, pts);
    return pts.contains(id_node);
  }
  EG_GET_CELL(id_cell, grid);
  for (int i = 0; i < num_pts; ++i) {
    if (pts[i] == id_node) {
      return true;
    }
  }
  return false;
}

void EgVtkObject::createPolyDataC2C(vtkPolyData *poly_data, QVector<QVector<vtkIdType> > &c2c)
{
  c2c.clear();
  c2c.resize(poly_data->GetNumberOfCells());
  QVector<QSet<vtkIdType> > n2c;
  createPolyDataN2C(poly_data, n2c);
  EG_FORALL_CELLS(id_poly, poly_data) {
    EG_GET_CELL(id_poly, poly_data);
    QSet<vtkIdType> ids;
    for (int i = 0; i < num_pts; ++i) {
      vtkIdType p1 = pts[i];
      vtkIdType p2 = pts[0];
      if (i < num_pts - 1) {
        p2 = pts[i+1];
      }
      QSet<vtkIdType> shared_polys = n2c[p1];
      shared_polys.intersect(n2c[p2]);
      if (shared_polys.size() == 0) {
        EG_BUG;
      }
      if (shared_polys.size() > 2) {
        EG_BUG;
      }
      foreach (vtkIdType id_neigh, shared_polys) {
        if (id_neigh != id_poly) {
          ids.insert(id_neigh);
        }
      }
    }
    {
      c2c[id_poly].resize(ids.size());
      int i = 0;
      foreach (vtkIdType id_neigh, ids) {
        c2c[id_poly][i] = id_neigh;
        ++i;
      }
    }
  }
}

void EgVtkObject::createPolyDataN2C(vtkPolyData *poly_data, QVector<QSet<vtkIdType> > &n2c)
{
  n2c.clear();
  n2c.resize(poly_data->GetNumberOfPoints());
  EG_FORALL_CELLS(id_face, poly_data) {
    EG_GET_CELL(id_face, poly_data);
    for (int i = 0; i < num_pts; ++i) {
      n2c[pts[i]].insert(id_face);
    }
  }
}

void EgVtkObject::createPolyDataN2N(vtkPolyData *poly_data, QVector<QSet<vtkIdType> > &n2n)
{
  n2n.clear();
  n2n.resize(poly_data->GetNumberOfPoints());
  EG_FORALL_CELLS(id_face, poly_data) {
    EG_GET_CELL(id_face, poly_data);
    n2n[pts[0]].insert(pts[num_pts - 1]);
    n2n[pts[num_pts-1]].insert(pts[0]);
    for (int i = 1; i < num_pts; ++i) {
      n2n[pts[i]].insert(pts[i-1]);
      n2n[pts[i-1]].insert(pts[i]);
    }
  }
}

void EgVtkObject::checkGridConsitency(vtkUnstructuredGrid *grid)
{
  vtkIdType num_cells = grid->GetNumberOfCells();
  vtkIdType num_nodes = grid->GetNumberOfPoints();
  for (vtkIdType id_cell = 0; id_cell < num_cells; ++id_cell) {
    QList<vtkIdType> pts;
    getPointsOfCell(grid, id_cell, pts);
    foreach (vtkIdType id_node, pts) {
      if (id_node >= num_nodes) {
        EG_BUG;
      }
    }
  }
}

QString EgVtkObject::getXmlSection(QString name)
{
  return GuiMainWindow::pointer()->getXmlSection(name);
}

void EgVtkObject::getSurfaceCells(int bc,  QVector<vtkIdType>  &cells,  vtkUnstructuredGrid *grid)
{
  int N = 0;
  EG_VTKDCC(vtkIntArray, cell_code, grid, "cell_code");
  for (vtkIdType id_cell = 0; id_cell < grid->GetNumberOfCells(); ++id_cell) {
    if (isSurface(id_cell, grid)) {
      if (bc == cell_code->GetValue(id_cell)) {
        ++N;
      }
    }
  }
  cells.resize(N);
  N = 0;
  for (vtkIdType id_cell = 0; id_cell < grid->GetNumberOfCells(); ++id_cell) {
    if (isSurface(id_cell, grid)) {
      if (bc == cell_code->GetValue(id_cell)) {
        cells[N] = id_cell;
        ++N;
      }
    }
  }
}
