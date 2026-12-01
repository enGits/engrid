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
#include "blenderreader.h"

#include <vtkPolygon.h>
#include <vtkIdList.h>
#include "guimainwindow.h"
#include "pointfinder.h"

BlenderReader::BlenderReader()
{
  setFormat("Blender/Engrid files(*.begc *.BEGC)");
  getSet("General", "tolerance for importing geometries (% of smallest edge length)", 0.1, m_RelativeTolerance);
  m_RelativeTolerance *= 1e-2;
  m_Append = false;
}

void BlenderReader::operate()
{
  try {
    QFileInfo file_info(GuiMainWindow::pointer()->getFilename());
    readInputFileName(file_info.completeBaseName() + "." + defaultExtension(), false);
    if (isValid()) {
      QVector<vec3_t>         nodes;
      QVector<QVector<int> >  faces;
      QVector<QString>        part_name;
      readRaw(nodes, faces, part_name);
      importFaces(nodes, faces, part_name);
    }
  } catch (Error err) {
    err.display();
  }
}

void BlenderReader::readRaw(QVector<vec3_t> &nodes, QVector<QVector<int> > &faces, QVector<QString> &part_name)
{
  // read raw data from exported file
  QFile file(getFileName());
  file.open(QIODevice::ReadOnly | QIODevice::Text);
  QTextStream f(&file);
  QList<vec3_t> rnodes;
  QList<QVector<int> > rfaces;
  int num_parts;
  f >> num_parts;
  part_name.resize(num_parts);
  for (int i_part = 0; i_part < num_parts; ++i_part) {
    f >> part_name[i_part];
  }
  for (int i_part = 0; i_part < num_parts; ++i_part) {
    int num_nodes, num_faces;
    f >> num_nodes >> num_faces;
    for (int i = 0; i < num_nodes; ++i) {
      vec3_t x;
      f >> x[0] >> x[1] >> x[2];
      rnodes.push_back(x);
    }
    for (int i = 0; i < num_faces; ++i) {
      int N;
      f >> N;
      QVector<int> face(N+1);
      face[0] = i_part;
      for (int j = 0; j < N; ++j) {
        f >> face[j+1];
      }
      rfaces.push_back(face);
    }
  }
  nodes.resize(rnodes.size());
  std::copy(rnodes.begin(), rnodes.end(), nodes.begin());
  faces.resize(rfaces.size());
  std::copy(rfaces.begin(), rfaces.end(), faces.begin());
}

void BlenderReader::importFaces(QVector<vec3_t> &nodes, QVector<QVector<int> > &faces, QVector<QString> &part_name)
{
  //
  // The import shared by every reader of a named polygon soup (the Blender export, the OBJ reader): the merge of
  // coincident nodes, the faces with no area, the unused nodes, the polygons, the grid and the boundary conditions.
  // A derived reader may split its parts between the merge and the grid (refineParts: the connected components of
  // a thin object) and add to the case once the boundary conditions stand (finishImport: the rules it derives).
  //
  {
    {
      // find smallest edge length
      double L = 1e99;
      foreach (QVector<int> face, faces) {
        for (int i = 1; i < face.size(); ++i) {
          int n1 = face[i];
          int n2 = face[1];
          if (i < face.size() - 1) {
            n2 = face[i+1];
          }
          double l = (nodes[n1] - nodes[n2]).abs();
          if (l > 0) {
            // a zero-length edge (a duplicated corner) is a defect, not the scale of the geometry: with it L was 0 and the
            // merge tolerance below with it, so rims 5e-6 apart stayed open (measured 2026-11-11: 64 open edges)
            L = min(l, L);
          }
        }
      }
      if (L >= 1e99) {
        L = 0;
      }

      cout << "smallest edge length is " << L << endl;

      // delete duplicate nodes
      PointFinder finder;
      finder.setPoints(nodes);
      QList<vec3_t> non_dup;
      QVector<int> o2n(nodes.size());
      int num_non_dup = 0;
      for (int i = 0; i < nodes.size(); ++i) {
        o2n[i] = num_non_dup;
        bool dup = false;
        QVector<int> close_points;
        finder.getClosePoints(nodes[i], close_points);
        foreach (int j, close_points) {
          if (i > j) {
            double l = (nodes[i] - nodes[j]).abs();
            if (l < m_RelativeTolerance*L || l == 0) {
              o2n[i] = o2n[j];
              dup = true;
              break;
            }
          }
        }
        if (!dup) {
          non_dup.push_back(nodes[i]);
          ++num_non_dup;
        }
      }

      //
      // A corner listed twice in a row (the duplicated corner of 40036c6a: two vertices 5e-6 apart, merged above;
      // the interstage discs of that launcher have 33 corners for a 32-gon) is one corner of the face. With it the face
      // counted as collapsed, one disc was dropped for its non-manifold edges and the other's triangulation came out
      // one triangle short, which stopped the import. A face left with fewer than three corners is collapsed indeed
      // and goes through the check below.
      //
      {
        int num_repeated = 0, num_faces_hit = 0;
        for (int i_face = 0; i_face < faces.size(); ++i_face) {
          QVector<int> raw_face = faces[i_face];
          QVector<int> face;
          face.push_back(raw_face[0]);
          for (int i = 1; i < raw_face.size(); ++i) {
            int i_prev = (i == 1) ? raw_face.size() - 1 : i - 1;
            if (raw_face.size() > 2 && o2n[raw_face[i]] == o2n[raw_face[i_prev]]) {
              ++num_repeated;
              continue;
            }
            face.push_back(raw_face[i]);
          }
          if (face.size() != raw_face.size()) {
            ++num_faces_hit;
            faces[i_face] = face;
          }
        }
        if (num_repeated > 0) {
          cout << "BlenderReader: " << num_repeated << " corner(s) listed twice in a row dropped from " << num_faces_hit << " face(s)" << endl;
        }
      }

      refineParts(nodes, faces, o2n, part_name);
      QVector<QString> sorted_part_name = part_name;
      std::sort(sorted_part_name.begin(), sorted_part_name.end());
      QVector<int> part_bc(part_name.size());
      for (int i_part = 0; i_part < part_name.size(); ++i_part) {
        part_bc[i_part] = sorted_part_name.indexOf(part_name[i_part]) + 1;
      }

      //
      // Drop a face which carries no geometry AND is the non-manifold defect itself.
      //
      // A face whose corners are collinear to within the merge tolerance has no area and is
      // invisible in the modeller. Removing one is only safe where it repairs the surface
      // rather than tearing it: removing a face decrements each of its edges by one, so it
      // may only go if none of its edges is a clean two-face edge. A flat face sitting in an
      // otherwise sound fan is left alone and reported -- taking it out would leave a hole,
      // and a hole is a worse defect than a sliver.
      //
      {
        typedef QPair<int,int> edge_t;   // foreach cannot take a type with a comma in it
        double tolerance = m_RelativeTolerance*L;
        QHash<edge_t, int> edge_count;
        foreach (QVector<int> face, faces) {
          int num_corners = face.size() - 1;
          for (int i = 1; i <= num_corners; ++i) {
            int n1 = o2n[face[i]];
            int n2 = o2n[face[i < num_corners ? i + 1 : 1]];
            edge_t edge(min(n1, n2), max(n1, n2));
            edge_count[edge] = edge_count.value(edge, 0) + 1;
          }
        }
        QVector<bool> drop(faces.size(), false);
        int num_dropped = 0;
        int num_kept    = 0;
        for (int i_face = 0; i_face < faces.size(); ++i_face) {
          QVector<int> face = faces[i_face];
          int num_corners = face.size() - 1;
          bool collapsed = false;
          for (int i = 1; i <= num_corners; ++i) {
            for (int j = i + 1; j <= num_corners; ++j) {
              if (o2n[face[i]] == o2n[face[j]]) {
                collapsed = true;
              }
            }
          }
          double area = 0;
          for (int i = 2; i < num_corners; ++i) {
            vec3_t a = nodes[face[i]]     - nodes[face[1]];
            vec3_t b = nodes[face[i + 1]] - nodes[face[1]];
            area += 0.5*((a.cross(b)).abs());
          }
          double longest_edge = 0;
          QVector<edge_t> face_edges;
          for (int i = 1; i <= num_corners; ++i) {
            int n1 = o2n[face[i]];
            int n2 = o2n[face[i < num_corners ? i + 1 : 1]];
            face_edges.push_back(edge_t(min(n1, n2), max(n1, n2)));
            longest_edge = max(longest_edge, (nodes[face[i < num_corners ? i + 1 : 1]] - nodes[face[i]]).abs());
          }
          // the distance of the nearest corner from the line through the others
          double height = (longest_edge > 0) ? 2*area/longest_edge : 0;
          if (!collapsed && height >= tolerance) {
            continue;
          }
          bool tears = false;
          foreach (edge_t edge, face_edges) {
            if (edge_count.value(edge, 0) == 2) {
              tears = true;
            }
          }
          if (tears) {
            ++num_kept;
            cout << "BlenderReader: WARNING -- " << qPrintable(part_name[face[0]])
                 << " has a face with no area (height " << height << ") on nodes";
            for (int i = 1; i <= num_corners; ++i) {
              cout << " " << face[i];
            }
            cout << "; keeping it, removing it would leave a hole" << endl;
            continue;
          }
          drop[i_face] = true;
          ++num_dropped;
          foreach (edge_t edge, face_edges) {
            edge_count[edge] = edge_count.value(edge, 0) - 1;
          }
          cout << "BlenderReader: dropping a face of " << qPrintable(part_name[face[0]])
               << " with no area (height " << height << ") on nodes";
          for (int i = 1; i <= num_corners; ++i) {
            cout << " " << face[i];
          }
          cout << "; its edges belong to no sound pair of faces" << endl;
        }
        if (num_dropped > 0) {
          QVector<QVector<int> > good_faces;
          for (int i_face = 0; i_face < faces.size(); ++i_face) {
            if (!drop[i_face]) {
              good_faces.push_back(faces[i_face]);
            }
          }
          faces = good_faces;
        }
        //
        // A node which no face uses would be left in the grid as an isolated point: the CAD interface indexes
        // it with a local id of -1 and crashes (a deleted face leaves its vertices behind in the modeller;
        // measured 2026-11-09 on the generic launcher). Every unused node goes, whether a face was dropped or not.
        //
        {
          QVector<bool> used(num_non_dup, false);
          foreach (QVector<int> face, faces) {
            for (int i = 1; i < face.size(); ++i) {
              used[o2n[face[i]]] = true;
            }
          }
          QList<vec3_t> kept;
          QVector<int>  compact(num_non_dup, -1);
          int i_node = 0;
          foreach (vec3_t x, non_dup) {
            if (used[i_node]) {
              compact[i_node] = kept.size();
              kept.push_back(x);
            }
            ++i_node;
          }
          if (num_dropped > 0) {
            cout << "BlenderReader: dropped " << num_dropped << " face(s) with no area and "
                 << num_non_dup - kept.size() << " node(s) left unused" << endl;
          } else if (num_non_dup - kept.size() > 0) {
            cout << "BlenderReader: WARNING -- dropped " << num_non_dup - kept.size() << " node(s) used by no face" << endl;
          }
          for (int i = 0; i < o2n.size(); ++i) {
            o2n[i] = compact[o2n[i]];
          }
          non_dup     = kept;
          num_non_dup = kept.size();
        }
      }

      EG_VTKSP(vtkUnstructuredGrid, new_grid);

      // one cell per triangle or quad, a face with more corners gives (corners - 2) triangles
      vtkIdType num_cells = 0;
      foreach (QVector<int> face, faces) {
        int num_corners = face.size() - 1;
        num_cells += (num_corners > 4) ? num_corners - 2 : 1;
      }
      allocateGrid(new_grid, num_cells, non_dup.size());
      EG_VTKDCC(vtkIntArray, cell_code, new_grid, "cell_code");
      EG_VTKDCC(vtkIntArray, orgdir, new_grid, "cell_orgdir");
      EG_VTKDCC(vtkIntArray, voldir, new_grid, "cell_voldir");
      EG_VTKDCC(vtkIntArray, curdir, new_grid, "cell_curdir");
      vtkIdType id_node = 0;
      foreach (vec3_t x, non_dup) {
        new_grid->GetPoints()->SetPoint(id_node, x.data());
        ++id_node;
      }

      //
      // A face with more than four corners (Blender's n-gon: a face with a cut-out, a face left untriangulated)
      // is triangulated here by ear clipping; it used to be dropped without a word, which left the cube of
      // ConcaveConvexKnife without its end faces (a 9-gon and three 7-gons around the fin roots, 2026-10-03) and
      // the surface mesher failing two stages later on the open rims. A polygon the ear clipping cannot
      // triangulate (self-intersecting, collapsed) is an error naming the object.
      //
      int num_ngons = 0, max_corners = 0;
      foreach (QVector<int> face, faces) {
        int num_corners = face.size() - 1;
        if (num_corners < 3) {
          continue;   // a collapsed face the check above kept for its edges: it is no cell
        }
        if (num_corners == 3) {
          vtkIdType pts[3];
          pts[0] = o2n[face[1]];
          pts[1] = o2n[face[2]];
          pts[2] = o2n[face[3]];
          vtkIdType id_cell = new_grid->InsertNextCell(VTK_TRIANGLE, 3, pts);
          cell_code->SetValue(id_cell, part_bc[face[0]]);
          orgdir->SetValue(id_cell, 0);
          voldir->SetValue(id_cell, 0);
          curdir->SetValue(id_cell, 0);
        } else if (num_corners == 4) {
          vtkIdType pts[4];
          pts[0] = o2n[face[1]];
          pts[1] = o2n[face[2]];
          pts[2] = o2n[face[3]];
          pts[3] = o2n[face[4]];
          vtkIdType id_cell = new_grid->InsertNextCell(VTK_QUAD, 4, pts);
          cell_code->SetValue(id_cell, part_bc[face[0]]);
          orgdir->SetValue(id_cell, 0);
          voldir->SetValue(id_cell, 0);
          curdir->SetValue(id_cell, 0);
        } else if (num_corners > 4) {
          vtkSmartPointer<vtkPolygon> polygon = vtkSmartPointer<vtkPolygon>::New();
          polygon->GetPointIds()->SetNumberOfIds(num_corners);
          polygon->GetPoints()->SetNumberOfPoints(num_corners);
          for (int i = 0; i < num_corners; ++i) {
            polygon->GetPointIds()->SetId(i, i);
            polygon->GetPoints()->SetPoint(i, nodes[face[i + 1]].data());
          }
          vtkSmartPointer<vtkIdList> tris = vtkSmartPointer<vtkIdList>::New();
#if VTK_VERSION_NUMBER >= VTK_VERSION_CHECK(9, 4, 0)
          int ok = polygon->TriangulateLocalIds(0, tris);   // VTK 9.4 renamed Triangulate(vtkIdList*) (local ids)
#else
          int ok = polygon->Triangulate(tris);
#endif
          if (!ok || tris->GetNumberOfIds() != 3*(num_corners - 2)) {
            EG_ERR_RETURN(QString("BlenderReader: a face of '%1' with %2 corners cannot be triangulated (%3 triangles); "
                                  "triangulate the object in Blender, or check it for a self-intersection or a collapsed corner")
                          .arg(part_name[face[0]]).arg(num_corners).arg(tris->GetNumberOfIds()/3));
          }
          for (vtkIdType t = 0; t < tris->GetNumberOfIds(); t += 3) {
            vtkIdType pts[3];
            for (int i = 0; i < 3; ++i) {
              pts[i] = o2n[face[tris->GetId(t + i) + 1]];
            }
            vtkIdType id_cell = new_grid->InsertNextCell(VTK_TRIANGLE, 3, pts);
            cell_code->SetValue(id_cell, part_bc[face[0]]);
            orgdir->SetValue(id_cell, 0);
            voldir->SetValue(id_cell, 0);
            curdir->SetValue(id_cell, 0);
          }
          ++num_ngons;
          max_corners = max(max_corners, num_corners);
        }
      }
      if (num_ngons > 0) {
        cout << "BlenderReader: " << num_ngons << " face(s) with more than four corners triangulated (the largest has " << max_corners << " corners)" << endl;
      }

      if (m_Append) {
        EG_BUG;
        MeshPartition new_part(new_grid);
        new_part.setAllCells();
        m_Part.addPartition(new_part);
      } else {
        makeCopy(new_grid, m_Grid);
      }

      updateNodeIndex(m_Grid);
      updateCellIndex(m_Grid);

      // check and set the boundary names if required
      int update_required = true;
      QSet<int> old_bcs = GuiMainWindow::pointer()->getAllBoundaryCodes();
      if (old_bcs.size() == part_name.size()) {
        QSet<QString> old_names;
        foreach (int bc, old_bcs) {
          old_names.insert(GuiMainWindow::pointer()->getBC(bc).getName());
        }
        QSet<QString> new_names;
        foreach (QString name, part_name) {
          new_names.insert(name);
        }
        if (old_names == new_names) {
          update_required = false;
          cout << "no update required" << endl;
        }
      }
      if (update_required) {
        GuiMainWindow::pointer()->resetXmlDoc();
        GuiMainWindow::pointer()->clearBCs();
        for (int i_part = 0; i_part < part_name.size(); ++i_part) {
          GuiMainWindow::pointer()->setBC(part_bc[i_part], BoundaryCondition(part_name[i_part], "patch", part_bc[i_part]));
        }
      }
      finishImport();
    }
  }
}
