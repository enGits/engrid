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

#include "cgaltricadinterface.h"
#include "guimainwindow.h"
#include "meshpartition.h"

#include <CGAL/exceptions.h>
#include <variant>

CgalTriCadInterface::CgalTriCadInterface(vtkUnstructuredGrid *grid)
{
  m_BGrid = vtkUnstructuredGrid::New();
  makeCopy(grid, m_BGrid);
  m_BPart.setGrid(m_BGrid, true);

  double feature_angle = GeometryTools::deg2rad(GuiMainWindow::pointer()->featureAngle());   // the case's angle

  // build triangle tree
  {
    m_Triangles.clear();
    QVector<vtkIdType> tris;
    getAllCellsOfType(VTK_TRIANGLE, tris, m_BGrid);
    m_Triangles.fill(Triangle(), tris.size());
    m_Tri2Grid.fill(-1, tris.size());
    int i = 0;
    foreach (vtkIdType id_cell, tris) {
      EG_GET_CELL(id_cell, m_BGrid);
      vec3_t a, b, c;
      m_BGrid->GetPoint(pts[0], a.data());
      m_BGrid->GetPoint(pts[1], b.data());
      m_BGrid->GetPoint(pts[2], c.data());
      m_Triangles[i] = Triangle(Point(a[0], a[1], a[2]), Point(b[0], b[1], b[2]), Point(c[0], c[1], c[2]));
      m_Tri2Grid[i] = id_cell;
      ++i;
    }
    m_TriangleTree.rebuild(m_Triangles.begin(), m_Triangles.end());
    m_TriangleTree.accelerate_distance_queries();
  }

  // build edge tree
  {
    m_Segments.clear();
    m_LineSegments.clear();
    m_LineTrees.clear();
    QList<Segment> segs;
    QMap<QPair<int,int>, QList<Segment> > line_segs;
    EG_VTKDCC(vtkIntArray, cell_code, m_BGrid, "cell_code");
    EG_FORALL_NODES(id_node1, m_BGrid) {
      for (int i = 0; i < m_BPart.n2nGSize(id_node1); ++i) {
        vtkIdType id_node2 = m_BPart.n2nGG(id_node1, i);
        if (id_node1 < id_node2) {
          QVector<vtkIdType> id_face;
          m_BPart.getEdgeFaces(id_node1, id_node2, id_face);
          if (id_face.size() == 2) {
            bool append_edge = false;
            if (cell_code->GetValue(id_face[0]) != cell_code->GetValue(id_face[1])) {
              append_edge = true;
            } else {
              vec3_t n1 = GeometryTools::cellNormal(m_BGrid, id_face[0]);
              vec3_t n2 = GeometryTools::cellNormal(m_BGrid, id_face[1]);
              double alpha = GeometryTools::angle(n1, n2);
              if (alpha >= feature_angle) {
                append_edge = true;
              }
            }
            if (append_edge) {
              vec3_t x1, x2;
              m_BGrid->GetPoint(id_node1, x1.data());
              m_BGrid->GetPoint(id_node2, x2.data());
              Segment seg(Point(x1[0], x1[1], x1[2]), Point(x2[0], x2[1], x2[2]));
              segs.append(seg);
              int bc1 = cell_code->GetValue(id_face[0]);
              int bc2 = cell_code->GetValue(id_face[1]);
              line_segs[qMakePair(min(bc1, bc2), max(bc1, bc2))].append(seg);
            }
          }
        }
      }
    }
    m_Segments.resize(segs.size());
    std::copy(segs.begin(), segs.end(), m_Segments.begin());
    m_SegmentTree.rebuild(m_Segments.begin(), m_Segments.end());
    m_SegmentTree.accelerate_distance_queries();
    //
    // one tree per feature line, so that a node can be snapped back onto its own line
    //
    for (auto i = line_segs.begin(); i != line_segs.end(); ++i) {
      QSharedPointer<QVector<Segment> > seg_vector(new QVector<Segment>(i.value().size()));
      std::copy(i.value().begin(), i.value().end(), seg_vector->begin());
      QSharedPointer<SegmentTree> tree(new SegmentTree());
      tree->rebuild(seg_vector->begin(), seg_vector->end());
      tree->accelerate_distance_queries();
      m_LineSegments[i.key()] = seg_vector;
      m_LineTrees[i.key()]    = tree;
    }
  }

  setName("CgalTriCadInterface");
  computeSurfaceCurvature();
  //m_ShootRayImplemented = true;
}

void CgalTriCadInterface::computeSurfaceCurvature()
{
  double feature_angle = GeometryTools::deg2rad(GuiMainWindow::pointer()->featureAngle());   // the case's angle
  computeFacetCurvature(m_BGrid, m_BPart, feature_angle, m_CornerRadius, m_FacetWidth);
}

void CgalTriCadInterface::setLastRadius(vtkIdType id_face, vec3_t x)
{
  EG_GET_CELL(id_face, m_BGrid);
  m_LastFacetWidth = m_FacetWidth[id_face];
  if (num_pts != 3) {
    m_LastRadius = min(m_CornerRadius[3*id_face], min(m_CornerRadius[3*id_face + 1], m_CornerRadius[3*id_face + 2]));
    return;
  }
  vec3_t a, b, c;
  m_BGrid->GetPoint(pts[0], a.data());
  m_BGrid->GetPoint(pts[1], b.data());
  m_BGrid->GetPoint(pts[2], c.data());
  double w[3];
  barycentricWeights(a, b, c, x, w);
  m_LastRadius = interpolateRadius(&m_CornerRadius[3*id_face], w);
}

CgalTriCadInterface::Ray CgalTriCadInterface::createRay(vec3_t x1, vec3_t v)
{
  Point p1(x1[0], x1[1], x1[2]);
  vec3_t x2 = x1 + v;
  Point p2(x2[0], x2[1], x2[2]);
  return Ray(p1, p2);
}

vec3_t CgalTriCadInterface::snap(vec3_t x, bool)
{
  vec3_t x_snap = x;
  try {
    Point p(x[0], x[1], x[2]);
    TrianglePointAndPrimitiveId result = m_TriangleTree.closest_point_and_primitive(p);
    Point cp = result.first;
    TriangleIterator T = result.second;
    int id = (T - m_Triangles.begin());
    vtkIdType id_face = m_Tri2Grid[id];
    m_LastNormal = GeometryTools::cellNormal(m_BGrid, id_face);
    m_LastNormal.normalise();
    x_snap = vec3_t(cp[0], cp[1], cp[2]);
    setLastRadius(id_face, x_snap);
  } catch (CGAL::Failure_exception) {
    x_snap = x;
  }
  return x_snap;
}

vec3_t CgalTriCadInterface::snapWithNormal(vec3_t x, vec3_t n_surf, bool correct_curvature)
{
  vec3_t x_snap = x;
  try {
    x_snap = snap(x, correct_curvature);
    if (n_surf*m_LastNormal < 0) {
      x_snap = x;
      double dist_min = EG_LARGE_REAL;
      Ray ray = createRay(x, n_surf);
      std::list<Intersection> intersections;
      m_TriangleTree.all_intersections(ray, std::back_inserter(intersections));
      for (std::list<Intersection>::iterator i = intersections.begin(); i != intersections.end(); ++i) {
        int id = (i->second - m_Triangles.begin());
        vtkIdType id_face = m_Tri2Grid[id];
        vec3_t n = GeometryTools::cellNormal(m_BGrid, id_face);
        n.normalise();
        if (n*n_surf > 0) {
          if (std::holds_alternative<Point>(i->first)) {
            Point p = std::get<Point>(i->first);
            vec3_t xs(p[0], p[1], p[2]);
            double dist = (x - xs).abs();
            if (dist < dist_min) {
              dist_min = dist;
              x_snap = xs;
              m_LastNormal = n;
              setLastRadius(id_face, xs);
            }
          }
        }
      }
    }
  } catch (CGAL::Failure_exception) {
    x_snap = x;
  }
  return x_snap;
}

vec3_t CgalTriCadInterface::snapNode(vtkIdType id_node, vec3_t x, bool correct_curvature)
{
  vec3_t x_snap = x;
  try {
    x_snap = snap(x, correct_curvature);
    vec3_t n_node = fpart().globalNormal(id_node);
    if (n_node*m_LastNormal < 0) {
      // The node normal disagrees with the closest surface: either the node sits on the wrong side
      // of a thin sheet (then the correct surface is at most a sheet thickness away along the node
      // normal), or the node normal itself is wrong (folded cells in the foreground mesh). Only a
      // hit close to the node can be the former, so keep the closest point as the fallback and
      // bound the search; otherwise a wrong node normal snaps the node onto a far away patch.
      vec3_t x_closest = x_snap;
      double dist_closest = (x - x_closest).abs();
      double dist_limit = max(10*dist_closest, fpart().getMinSurfaceStencilEdgeLength(id_node));
      x_snap = x_closest;
      double dist_min = EG_LARGE_REAL;
      Ray ray = createRay(x, n_node);
      std::list<Intersection> intersections;
      m_TriangleTree.all_intersections(ray, std::back_inserter(intersections));
      for (std::list<Intersection>::iterator i = intersections.begin(); i != intersections.end(); ++i) {
        int id = (i->second - m_Triangles.begin());
        vtkIdType id_face = m_Tri2Grid[id];
        vec3_t n = GeometryTools::cellNormal(m_BGrid, id_face);
        n.normalise();
        if (n*n_node > 0) {
          if (std::holds_alternative<Point>(i->first)) {
            Point p = std::get<Point>(i->first);
            vec3_t xs(p[0], p[1], p[2]);
            double dist = (x - xs).abs();
            if (dist < dist_min && dist <= dist_limit) {
              dist_min = dist;
              x_snap = xs;
              m_LastNormal = n;
              setLastRadius(id_face, xs);
            }
          }
        }
      }
    }
  } catch (CGAL::Failure_exception) {
    x_snap = x;
  }
  return x_snap;
}

vec3_t CgalTriCadInterface::snapToEdge(vec3_t x)
{
  vec3_t x_snap = x;
  try {
    Point p(x[0], x[1], x[2]);
    Point cp = m_SegmentTree.closest_point(p);
    x_snap = vec3_t(cp[0], cp[1], cp[2]);
  } catch (CGAL::Failure_exception) {
    x_snap = x;
  }
  return x_snap;
}

vec3_t CgalTriCadInterface::snapToEdge(vec3_t x, int bc1, int bc2)
{
  QPair<int,int> key = qMakePair(min(bc1, bc2), max(bc1, bc2));
  if (!m_LineTrees.contains(key)) {
    return snapToEdge(x);
  }
  vec3_t x_snap = x;
  try {
    Point p(x[0], x[1], x[2]);
    Point cp = m_LineTrees[key]->closest_point(p);
    x_snap = vec3_t(cp[0], cp[1], cp[2]);
  } catch (CGAL::Failure_exception) {
    x_snap = x;
  }
  return x_snap;
}

vec3_t CgalTriCadInterface::snapToCorner(vec3_t)
{
  notImplemented();
  return vec3_t();
}

CgalTriCadInterface::HitType CgalTriCadInterface::shootRay(vec3_t x, vec3_t v, vec3_t &x_hit, vec3_t &n_hit, double &r)
{
  notImplemented();
  return CgalTriCadInterface::HitType();
}

void CgalTriCadInterface::computeIntersections(vec3_t x, vec3_t v, QVector<QPair<vec3_t, vtkIdType> > &intersections)
{
  try {
    Ray ray = createRay(x, v);
    std::list<Intersection> inters;
    m_TriangleTree.all_intersections(ray, std::back_inserter(inters));
    int i_intersections = 0;
    for (std::list<Intersection>::iterator i = inters.begin(); i != inters.end(); ++i) {
      if (std::holds_alternative<Point>(i->first)) {
        ++i_intersections;
      }
    }
    intersections.resize(i_intersections);
    i_intersections = 0;
    for (std::list<Intersection>::iterator i = inters.begin(); i != inters.end(); ++i) {
      int id = (i->second - m_Triangles.begin());
      if (std::holds_alternative<Point>(i->first)) {
        intersections[i_intersections].second = m_Tri2Grid[id];
        Point p = std::get<Point>(i->first);
        vec3_t xs(p[0], p[1], p[2]);
        intersections[i_intersections].first = xs;
        ++i_intersections;
      }
    }
  } catch (CGAL::Failure_exception) {
    intersections.clear();
  }
}
