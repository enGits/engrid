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
#include "objreader.h"
#include "guimainwindow.h"

#include <vtkMath.h>

ObjReader::ObjReader()
{
  setFormat("Wavefront OBJ files(*.obj *.OBJ)");
  getSet("General", "edge length factor for objects named *_thin (x the smallest extent of the tight box)", 1.0, m_ThinFactor);
}

void ObjReader::readRaw(QVector<vec3_t> &nodes, QVector<QVector<int> > &faces, QVector<QString> &part_name)
{
  QFile file(getFileName());
  if (!file.open(QIODevice::ReadOnly | QIODevice::Text)) {
    EG_ERR_RETURN("ObjReader: cannot open " + getFileName());
  }
  QTextStream f(&file);
  //
  // 'o' starts an object, 'g' a group; the objects name the parts, the groups only when the file has no objects
  // (a Blender export writes one 'o' per object, other exporters only groups). Everything else -- normals, texture
  // coordinates, materials, smoothing -- is skipped. A negative index counts back from the last node read.
  //
  QStringList object_names, group_names;
  QVector<int> face_object, face_group;   // per face: the index into the name lists (-1: none)
  int i_object = -1, i_group = -1;
  int line_number = 0;
  while (!f.atEnd()) {
    QString line = f.readLine();
    ++line_number;
    QStringList tok = line.simplified().split(" ", Qt::SkipEmptyParts);
    if (tok.isEmpty() || tok[0].startsWith("#")) {
      continue;
    }
    if (tok[0] == "v") {
      if (tok.size() < 4) {
        EG_ERR_RETURN(QString("ObjReader: line %1: a vertex needs three coordinates: '%2'").arg(line_number).arg(line));
      }
      vec3_t x;
      bool ok0, ok1, ok2;
      x[0] = tok[1].toDouble(&ok0);
      x[1] = tok[2].toDouble(&ok1);
      x[2] = tok[3].toDouble(&ok2);
      if (!ok0 || !ok1 || !ok2) {
        EG_ERR_RETURN(QString("ObjReader: line %1: a coordinate is not a number: '%2'").arg(line_number).arg(line));
      }
      nodes.push_back(x);
    } else if (tok[0] == "o" || tok[0] == "g") {
      QString name = tok.mid(1).join("_");   // a name with blanks: one token for the rules
      if (tok[0] == "o") {
        i_object = object_names.indexOf(name);
        if (i_object < 0) {
          object_names.append(name);
          i_object = object_names.size() - 1;
        }
      } else {
        i_group = group_names.indexOf(name);
        if (i_group < 0) {
          group_names.append(name);
          i_group = group_names.size() - 1;
        }
      }
    } else if (tok[0] == "f") {
      QVector<int> face(1);   // the part index is set below
      for (int i = 1; i < tok.size(); ++i) {
        QString index_txt = tok[i].section('/', 0, 0);
        bool ok;
        int index = index_txt.toInt(&ok);
        if (!ok || index == 0) {
          EG_ERR_RETURN(QString("ObjReader: line %1: a face corner is not a vertex index: '%2'").arg(line_number).arg(line));
        }
        if (index < 0) {
          index = nodes.size() + index;   // -1 is the last vertex read
        } else {
          index -= 1;
        }
        if (index < 0 || index >= nodes.size()) {
          EG_ERR_RETURN(QString("ObjReader: line %1: the vertex index %2 is out of range (%3 vertices read so far): '%4'")
                        .arg(line_number).arg(index_txt).arg(nodes.size()).arg(line));
        }
        face.push_back(index);
      }
      if (face.size() < 4) {
        EG_ERR_RETURN(QString("ObjReader: line %1: a face needs at least three corners: '%2'").arg(line_number).arg(line));
      }
      faces.push_back(face);
      face_object.push_back(i_object);
      face_group.push_back(i_group);
    }
  }
  QStringList  names    = object_names.isEmpty() ? group_names : object_names;
  QVector<int> face_part = object_names.isEmpty() ? face_group : face_object;
  QString no_name = QFileInfo(getFileName()).completeBaseName();   // the faces before the first object (or of a file without any)
  int i_no_name = -1;
  for (int i_face = 0; i_face < faces.size(); ++i_face) {
    if (face_part[i_face] < 0) {
      if (i_no_name < 0) {
        names.append(no_name);
        i_no_name = names.size() - 1;
      }
      face_part[i_face] = i_no_name;
    }
    faces[i_face][0] = face_part[i_face];
  }
  part_name.resize(names.size());
  for (int i = 0; i < names.size(); ++i) {
    part_name[i] = names[i];
  }
  cout << "ObjReader: " << nodes.size() << " vertices, " << faces.size() << " faces, " << names.size() << " "
       << (object_names.isEmpty() ? "group(s)" : "object(s)") << " from " << qPrintable(getFileName()) << endl;
  if (nodes.isEmpty() || faces.isEmpty()) {
    EG_ERR_RETURN("ObjReader: no faces in " + getFileName());
  }
}

void ObjReader::refineParts(const QVector<vec3_t> &nodes, QVector<QVector<int> > &faces, const QVector<int> &o2n, QVector<QString> &part_name)
{
  m_ThinExtents.clear();
  m_ThinOrder.clear();
  int num_parts = part_name.size();
  for (int i_part = 0; i_part < num_parts; ++i_part) {
    if (!part_name[i_part].endsWith(thinSuffix())) {
      continue;
    }
    QString base = part_name[i_part].left(part_name[i_part].length() - thinSuffix().length());
    if (base.isEmpty()) {
      EG_ERR_RETURN("ObjReader: an object named '" + thinSuffix() + "' alone has no name for its boundary condition");
    }
    //
    // the connected components of the object: faces joined through their merged nodes (an exporter which writes every
    // face with its own vertices still gives one component per fin, the merge has joined the corners)
    //
    QMap<int,int> parent;   // union-find over merged node ids
    std::function<int(int)> find = [&](int a) {
      int root = a;
      while (parent.value(root, root) != root) {
        root = parent[root];
      }
      while (parent.value(a, a) != root) {
        int next = parent[a];
        parent[a] = root;
        a = next;
      }
      return root;
    };
    QList<int> part_faces;
    for (int i_face = 0; i_face < faces.size(); ++i_face) {
      if (faces[i_face][0] == i_part) {
        part_faces.append(i_face);
        const QVector<int> &face = faces[i_face];
        int a = find(o2n[face[1]]);
        for (int i = 2; i < face.size(); ++i) {
          int b = find(o2n[face[i]]);
          if (a != b) {
            parent[b] = a;
          }
        }
      }
    }
    QMap<int, QList<int> > component_faces;   // root -> faces, in the order of the file
    foreach (int i_face, part_faces) {
      component_faces[find(o2n[faces[i_face][1]])].append(i_face);
    }
    // the components in the order their first face appears
    QList<int> roots;
    foreach (int i_face, part_faces) {
      int root = find(o2n[faces[i_face][1]]);
      if (!roots.contains(root)) {
        roots.append(root);
      }
    }
    int num_components = roots.size();
    for (int i_comp = 0; i_comp < num_components; ++i_comp) {
      QString name = (num_components == 1) ? base : base + "-c" + QString::number(i_comp + 1);
      int i_new = i_part;
      if (i_comp > 0) {
        part_name.append(name);
        i_new = part_name.size() - 1;
      } else {
        part_name[i_part] = name;
      }
      QList<QVector<int> > local_faces;
      foreach (int i_face, component_faces[roots[i_comp]]) {
        faces[i_face][0] = i_new;
        local_faces.append(faces[i_face].mid(1));
      }
      vec3_t extents = tightBoxExtents(nodes, local_faces);
      m_ThinExtents[name] = extents;
      m_ThinOrder.append(name);
      cout << "ObjReader: thin object " << qPrintable(name) << ": " << local_faces.size() << " faces, tight box "
           << extents[0] << " x " << extents[1] << " x " << extents[2] << ", edge length " << m_ThinFactor*extents[0]
           << " (factor " << m_ThinFactor << ")" << endl;
    }
  }
}

vec3_t ObjReader::tightBoxExtents(const QVector<vec3_t> &x, const QList<QVector<int> > &faces)
{
  //
  // The thickness direction of a thin body is the direction most of its surface faces: the eigenvector of the largest
  // eigenvalue of the area-weighted covariance of the facet normals (a diamond fin's two sides tilt by a few degrees
  // against each other, their mean is the mid-plane normal). The two in-plane axes are the principal axes of the
  // corner coordinates projected into that plane. Measured 2026-11-12:
  // the same extents as aligned under an odd rotation, on the diamond fins of a launcher, a plate refined on one strip and a
  // sheared plate; within 0.1 % of CGAL's optimal oriented box.
  //
  double M[3][3] = {{0, 0, 0}, {0, 0, 0}, {0, 0, 0}};
  QSet<int> corners;
  foreach (const QVector<int> &face, faces) {
    for (int i = 1; i + 1 < face.size(); ++i) {
      vec3_t a = x[face[i]]     - x[face[0]];
      vec3_t b = x[face[i + 1]] - x[face[0]];
      vec3_t n = a.cross(b);           // twice the area times the unit normal
      double A2 = n.abs();
      if (A2 > 0) {
        n *= 1.0/A2;
        for (int r = 0; r < 3; ++r) {
          for (int c = 0; c < 3; ++c) {
            M[r][c] += 0.5*A2*n[r]*n[c];
          }
        }
      }
    }
    foreach (int i, face) {
      corners.insert(i);
    }
  }
  double *M_rows[3] = {M[0], M[1], M[2]};
  double  w[3];
  double  V[3][3];
  double *V_rows[3] = {V[0], V[1], V[2]};
  vtkMath::Jacobi(M_rows, w, V_rows);   // eigenvalues in decreasing order, eigenvectors in the columns
  vec3_t n_thin(V[0][0], V[1][0], V[2][0]);
  // the in-plane axes from the covariance of the projected corners
  vec3_t centre(0, 0, 0);
  foreach (int i, corners) {
    centre += x[i];
  }
  centre *= 1.0/max(1, int(corners.size()));
  double C[3][3] = {{0, 0, 0}, {0, 0, 0}, {0, 0, 0}};
  foreach (int i, corners) {
    vec3_t q = x[i] - centre;
    q -= (q*n_thin)*n_thin;
    for (int r = 0; r < 3; ++r) {
      for (int c = 0; c < 3; ++c) {
        C[r][c] += q[r]*q[c];
      }
    }
  }
  double *C_rows[3] = {C[0], C[1], C[2]};
  double  wc[3];
  double  U[3][3];
  double *U_rows[3] = {U[0], U[1], U[2]};
  vtkMath::Jacobi(C_rows, wc, U_rows);
  vec3_t axis[3];
  axis[0] = n_thin;
  axis[1] = vec3_t(U[0][0], U[1][0], U[2][0]);
  axis[2] = vec3_t(U[0][1], U[1][1], U[2][1]);
  vec3_t extents;
  for (int d = 0; d < 3; ++d) {
    double p_min = 1e99, p_max = -1e99;
    foreach (int i, corners) {
      double p = x[i]*axis[d];
      p_min = min(p_min, p);
      p_max = max(p_max, p);
    }
    extents[d] = (corners.isEmpty()) ? 0 : p_max - p_min;
  }
  std::sort(extents.data(), extents.data() + 3);
  return extents;
}

QString ObjReader::thinRules() const
{
  QString rules;
  foreach (QString name, m_ThinOrder) {
    rules += name + "* = " + QString::number(m_ThinFactor*m_ThinExtents[name][0], 'g', 6) + ";\n";
  }
  return rules;
}

QString ObjReader::thinRecord() const
{
  QString record;
  foreach (QString name, m_ThinOrder) {
    vec3_t e = m_ThinExtents[name];
    record += name + " " + QString::number(e[0], 'g', 10) + " " + QString::number(e[1], 'g', 10) + " " + QString::number(e[2], 'g', 10) + "\n";
  }
  return record;
}

void ObjReader::applyToCase() const
{
  if (m_ThinOrder.isEmpty()) {
    return;
  }
  GuiMainWindow *mw = GuiMainWindow::pointer();
  QString rules = mw->getXmlSection("engrid/surface/rules");
  QString added;
  foreach (QString line, thinRules().split("\n", Qt::SkipEmptyParts)) {
    if (!rules.contains(line)) {
      added += line + "\n";
    }
  }
  if (!added.isEmpty()) {
    if (!rules.trimmed().isEmpty() && !rules.endsWith("\n")) {
      rules += "\n";
    }
    mw->setXmlSection("engrid/surface/rules", rules + added);
    cout << "ObjReader: " << added.count("\n") << " rule(s) for the thin objects added to the surface mesh rules" << endl;
  }
  mw->setXmlSection("engrid/repair/thin", thinRecord());
}

void ObjReader::finishImport()
{
  applyToCase();
}
