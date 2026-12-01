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
#include "facemeshgrid.h"

#include <vtkCell.h>
#include <vtkIdList.h>
#include <vtkIntArray.h>

#include <algorithm>
#include <unordered_map>

void FaceMeshGrid::build(const FaceMesh &mesh, vtkUnstructuredGrid *grid, int volume_code)
{
  FaceMeshGrid helper;
  const int num_faces = mesh.numFaces();
  const int num_cells = mesh.numCells();
  const int num_nodes = mesh.totalNumNodes();
  int num_boundary = 0;
  for (int f = 0; f < num_faces; ++f) {
    if (mesh.boundaryCode(f) != 0) {
      ++num_boundary;
    }
  }
  //
  // cell -> faces (CSR)
  //
  std::vector<int> offset(num_cells + 1, 0);
  for (int f = 0; f < num_faces; ++f) {
    ++offset[mesh.owner(f) + 1];
    if (mesh.neighbour(f) >= 0) {
      ++offset[mesh.neighbour(f) + 1];
    }
  }
  for (int c = 0; c < num_cells; ++c) {
    offset[c + 1] += offset[c];
  }
  std::vector<int> cell_faces(offset.back());
  {
    std::vector<int> cursor(offset.begin(), offset.end() - 1);
    for (int f = 0; f < num_faces; ++f) {
      cell_faces[cursor[mesh.owner(f)]++] = f;
      if (mesh.neighbour(f) >= 0) {
        cell_faces[cursor[mesh.neighbour(f)]++] = f;
      }
    }
  }
  //
  // the grid: every dual cell a polyhedron (faces wound outward), every boundary face a surface cell with its code
  //
  helper.allocateGrid(grid, num_cells + num_boundary, num_nodes, true);
  for (int i = 0; i < num_nodes; ++i) {
    vec3_t x = mesh.nodeVector(i);
    grid->GetPoints()->SetPoint(i, x.data());
  }
  EG_VTKDCC(vtkIntArray, cell_code, grid, "cell_code");
  std::vector<vtkIdType> stream;
  for (int c = 0; c < num_cells; ++c) {
    stream.clear();
    const int nf = offset[c + 1] - offset[c];
    for (int k = offset[c]; k < offset[c + 1]; ++k) {
      const int f = cell_faces[k];
      const int n = mesh.numNodes(f);
      stream.push_back(n);
      if (mesh.owner(f) == c) {
        for (int j = 0; j < n; ++j) {
          stream.push_back(mesh.nodeIndex(f, j));
        }
      } else {
        for (int j = n - 1; j >= 0; --j) {
          stream.push_back(mesh.nodeIndex(f, j));
        }
      }
    }
    vtkIdType id_cell = grid->InsertNextCell(VTK_POLYHEDRON, nf, stream.data());
    cell_code->SetValue(id_cell, volume_code);
  }
  std::vector<vtkIdType> pts;
  for (int f = 0; f < num_faces; ++f) {
    const int bc = mesh.boundaryCode(f);
    if (bc == 0) {
      continue;
    }
    const int n = mesh.numNodes(f);
    pts.resize(n);
    for (int j = 0; j < n; ++j) {
      pts[j] = mesh.nodeIndex(f, j);
    }
    int type = VTK_POLYGON;
    if (n == 3) {
      type = VTK_TRIANGLE;
    } else if (n == 4) {
      type = VTK_QUAD;
    }
    vtkIdType id_cell = grid->InsertNextCell(type, n, pts.data());
    cell_code->SetValue(id_cell, bc);
  }
}

namespace {

struct NodeSetHash
{
  size_t operator()(const std::vector<vtkIdType> &v) const
  {
    size_t h = 1469598103934665603ull;
    for (vtkIdType id : v) {
      h ^= size_t(id) + 0x9e3779b97f4a7c15ull + (h << 6) + (h >> 2);
    }
    return h;
  }
};

typedef std::unordered_map<std::vector<vtkIdType>, int, NodeSetHash> node_set_map_t;

struct face_rec_t
{
  std::vector<vtkIdType> nodes;   ///< in the owner's outward order
  int owner;
  int neighbour;
};

/// Newell normal and vertex mean of a polygon given by grid point ids
void polygonGeometry(vtkUnstructuredGrid *grid, const std::vector<vtkIdType> &nodes, vec3_t &normal, vec3_t &centre)
{
  normal = vec3_t(0, 0, 0);
  centre = vec3_t(0, 0, 0);
  const size_t n = nodes.size();
  for (size_t j = 0; j < n; ++j) {
    vec3_t a, b;
    grid->GetPoint(nodes[j], a.data());
    grid->GetPoint(nodes[(j + 1) % n], b.data());
    normal[0] += (a[1] - b[1]) * (a[2] + b[2]);
    normal[1] += (a[2] - b[2]) * (a[0] + b[0]);
    normal[2] += (a[0] - b[0]) * (a[1] + b[1]);
    centre += a;
  }
  normal *= 0.5;
  centre *= 1.0 / double(n);
}

} // namespace

GridFaceMesh::GridFaceMesh(vtkUnstructuredGrid *grid)
{
  m_NumCells       = 0;
  m_NumUnassigned  = 0;
  m_UnassignedCode = 0;
  const vtkIdType num_grid_cells = grid->GetNumberOfCells();
  EG_VTKDCC(vtkIntArray, cell_code, grid, "cell_code");
  //
  // the volume cells get dense indices; the surface cells give the boundary codes by node set
  //
  std::vector<vtkIdType> vol_cells;
  node_set_map_t surface_code;
  int max_code = 0;
  std::vector<vtkIdType> key;
  for (vtkIdType id_cell = 0; id_cell < num_grid_cells; ++id_cell) {
    if (isVolume(id_cell, grid)) {
      vol_cells.push_back(id_cell);
    } else if (isSurface(id_cell, grid)) {
      vtkIdType num_pts;
      const vtkIdType *pts;
      grid->GetCellPoints(id_cell, num_pts, pts);
      key.assign(pts, pts + num_pts);
      std::sort(key.begin(), key.end());
      const int code = cell_code->GetValue(id_cell);
      surface_code[key] = code;
      max_code = std::max(max_code, code);
    }
  }
  m_NumCells = int(vol_cells.size());
  m_UnassignedCode = max_code + 1;
  //
  // the faces of every volume cell, wound outward from the cell; a face seen twice is interior
  //
  node_set_map_t face_index;
  std::vector<face_rec_t> faces;
  faces.reserve(4 * vol_cells.size());
  EG_VTKSP(vtkIdList, stream);
  std::vector<std::vector<vtkIdType>> cell_face_nodes;
  for (int c = 0; c < m_NumCells; ++c) {
    const vtkIdType id_cell = vol_cells[c];
    cell_face_nodes.clear();
    if (grid->GetCellType(id_cell) == VTK_POLYHEDRON) {
      // the stream of a polyhedron is trusted as outward (our own builder writes it that way; a vertex-mean
      // test would flip correct faces of concave cells)
      grid->GetFaceStream(id_cell, stream);
      vtkIdType idx = 0;
      const vtkIdType nf = stream->GetId(idx++);
      for (vtkIdType i = 0; i < nf; ++i) {
        const vtkIdType n = stream->GetId(idx++);
        cell_face_nodes.emplace_back();
        std::vector<vtkIdType> &nodes = cell_face_nodes.back();
        nodes.resize(n);
        for (vtkIdType j = 0; j < n; ++j) {
          nodes[j] = stream->GetId(idx++);
        }
      }
    } else {
      // tets, pyramids, wedges, hexes: VTK's faces are outward for a positively oriented cell; the vertex-mean
      // test guards the orientation (these cells are convex)
      vtkCell *cell = grid->GetCell(id_cell);
      vec3_t xc(0, 0, 0);
      for (vtkIdType j = 0; j < cell->GetNumberOfPoints(); ++j) {
        vec3_t x;
        grid->GetPoint(cell->GetPointId(j), x.data());
        xc += x;
      }
      xc *= 1.0 / double(cell->GetNumberOfPoints());
      for (int i = 0; i < cell->GetNumberOfFaces(); ++i) {
        vtkCell *face = cell->GetFace(i);
        cell_face_nodes.emplace_back();
        std::vector<vtkIdType> &nodes = cell_face_nodes.back();
        nodes.resize(face->GetNumberOfPoints());
        for (vtkIdType j = 0; j < face->GetNumberOfPoints(); ++j) {
          nodes[j] = face->GetPointId(j);
        }
        vec3_t normal, centre;
        polygonGeometry(grid, nodes, normal, centre);
        if (normal * (centre - xc) < 0) {
          std::reverse(nodes.begin(), nodes.end());
        }
      }
    }
    for (std::vector<vtkIdType> &nodes : cell_face_nodes) {
      key = nodes;
      std::sort(key.begin(), key.end());
      node_set_map_t::iterator it = face_index.find(key);
      if (it == face_index.end()) {
        face_index[key] = int(faces.size());
        face_rec_t rec;
        rec.nodes.swap(nodes);
        rec.owner = c;
        rec.neighbour = -1;
        faces.push_back(rec);
      } else {
        face_rec_t &rec = faces[it->second];
        if (rec.neighbour >= 0) {
          EG_ERR_RETURN(QString("GridFaceMesh: a face is shared by three cells (%1, %2, %3)").arg(rec.owner).arg(rec.neighbour).arg(c));
        }
        rec.neighbour = c;
      }
    }
  }
  //
  // owner < neighbour (the winding follows the owner), the boundary codes, the OpenFOAM order
  //
  std::vector<int> bc(faces.size(), 0);
  std::vector<int> interior, boundary;
  for (size_t f = 0; f < faces.size(); ++f) {
    face_rec_t &rec = faces[f];
    if (rec.neighbour >= 0) {
      if (rec.owner > rec.neighbour) {
        std::swap(rec.owner, rec.neighbour);
        std::reverse(rec.nodes.begin(), rec.nodes.end());
      }
      interior.push_back(int(f));
    } else {
      key = rec.nodes;
      std::sort(key.begin(), key.end());
      node_set_map_t::iterator it = surface_code.find(key);
      if (it != surface_code.end()) {
        bc[f] = it->second;
      } else {
        bc[f] = m_UnassignedCode;
        ++m_NumUnassigned;
      }
      boundary.push_back(int(f));
    }
  }
  std::sort(interior.begin(), interior.end(), [&faces](int a, int b) {
    if (faces[a].owner != faces[b].owner) return faces[a].owner < faces[b].owner;
    return faces[a].neighbour < faces[b].neighbour;
  });
  std::sort(boundary.begin(), boundary.end(), [&faces, &bc](int a, int b) {
    if (bc[a] != bc[b]) return bc[a] < bc[b];
    return faces[a].owner < faces[b].owner;
  });
  //
  // compact the nodes to those used and fill the face mesh
  //
  std::vector<int> node_map(grid->GetNumberOfPoints(), -1);
  m_Points.clear();
  m_FaceOffset.assign(1, 0);
  m_FaceNodes.clear();
  m_Owner.clear();
  m_Neighbour.clear();
  m_Bc.clear();
  m_BCs.clear();
  std::vector<int> order(interior);
  order.insert(order.end(), boundary.begin(), boundary.end());
  for (int f : order) {
    const face_rec_t &rec = faces[f];
    for (vtkIdType id_node : rec.nodes) {
      if (node_map[id_node] < 0) {
        node_map[id_node] = int(m_Points.size());
        vec3_t x;
        grid->GetPoint(id_node, x.data());
        m_Points.push_back(x);
      }
      m_FaceNodes.push_back(node_map[id_node]);
    }
    m_FaceOffset.push_back(int(m_FaceNodes.size()));
    m_Owner.push_back(rec.owner);
    m_Neighbour.push_back(rec.neighbour);
    m_Bc.push_back(bc[f]);
    if (bc[f] != 0) {
      m_BCs.insert(bc[f]);
    }
  }
}
