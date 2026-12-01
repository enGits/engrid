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

#ifndef CGALTRICADINTERFACE_H
#define CGALTRICADINTERFACE_H

#include <CGAL/Simple_cartesian.h>
#include <CGAL/AABB_tree.h>
#include <CGAL/AABB_traits_3.h>
#include <CGAL/AABB_triangle_primitive_3.h>
#include <CGAL/AABB_segment_primitive_3.h>


#include "cadinterface.h"

#include <QMap>
#include <QPair>
#include <QSharedPointer>

class CgalTriCadInterface : public CadInterface
{

private: // types

  typedef CGAL::Simple_cartesian<double> K;

  typedef K::FT         FT;
  typedef K::Ray_3      Ray;
  typedef K::Line_3     Line;
  typedef K::Point_3    Point;
  typedef K::Segment_3  Segment;
  typedef K::Triangle_3 Triangle;

  typedef QVector<Triangle>::iterator                       TriangleIterator;
  typedef CGAL::AABB_triangle_primitive_3<K,TriangleIterator> TrianglePrimitive;
  typedef CGAL::AABB_traits_3<K, TrianglePrimitive>           TriangleTraits;
  typedef CGAL::AABB_tree<TriangleTraits>                   TriangleTree;
  typedef TriangleTree::Point_and_primitive_id              TrianglePointAndPrimitiveId;

  typedef QVector<Segment>::iterator                       SegmentIterator;
  typedef CGAL::AABB_segment_primitive_3<K, SegmentIterator> SegmentPrimitive;
  typedef CGAL::AABB_traits_3<K, SegmentPrimitive>           SegmentTraits;
  typedef CGAL::AABB_tree<SegmentTraits>                   SegmentTree;

  //typedef boost::optional<TriangleTree::Intersection_and_primitive_id<Ray>::Type> Intersection;
  typedef TriangleTree::Intersection_and_primitive_id<Ray>::Type Intersection;

private: // attributes

  QVector<Triangle>    m_Triangles;
  TriangleTree         m_TriangleTree;
  QVector<Segment>     m_Segments;
  SegmentTree          m_SegmentTree;

  /**
   * The feature lines, split by the pair of boundary codes they separate, so that a node
   * on a rim can be snapped back onto its own rim instead of onto whichever line happens
   * to be nearest. The key is (min(bc1,bc2), max(bc1,bc2)); lines found by the feature
   * angle within a single patch are keyed (bc,bc).
   */
  QMap<QPair<int,int>, QSharedPointer<QVector<Segment> > > m_LineSegments;
  QMap<QPair<int,int>, QSharedPointer<SegmentTree> >       m_LineTrees;
  vtkUnstructuredGrid *m_BGrid;
  MeshPartition        m_BPart;
  QVector<vtkIdType>   m_Tri2Grid;
  QVector<double>      m_CornerRadius; ///< radius of curvature per facet corner (3 per cell of m_BGrid), for the mesh resolution
  QVector<double>      m_FacetWidth;   ///< width of every facet of m_BGrid (the stencil floor of the curvature estimate on the mesh)


private: // methods

  void computeSurfaceCurvature();
  void setLastRadius(vtkIdType id_face, vec3_t x);   ///< m_LastRadius and m_LastFacetWidth for the point x of the facet id_face
  Ray createRay(vec3_t x1, vec3_t v);


public:

  CgalTriCadInterface(vtkUnstructuredGrid *grid);
  virtual ~CgalTriCadInterface() { m_BGrid->Delete(); }   ///< the copy of the geometry is ours (measured 2026-11-12: without this, 30 density iterations with the 3D feature resolution leaked 390 MB on the launcher)
  virtual HitType shootRay(vec3_t x, vec3_t v, vec3_t &x_hit, vec3_t &n_hit, double &r);
  virtual vec3_t snap(vec3_t x, bool correct_curvature = false);
  virtual vec3_t snapWithNormal(vec3_t x, vec3_t n, bool correct_curvature = false);
  virtual vec3_t snapNode(vtkIdType id_node, vec3_t x, bool correct_curvature);
  virtual vec3_t snapToEdge(vec3_t x);
  virtual vec3_t snapToEdge(vec3_t x, int bc1, int bc2);
  virtual vec3_t snapToCorner(vec3_t x);
  virtual void computeIntersections(vec3_t x, vec3_t v, QVector<QPair<vec3_t, vtkIdType> > &intersections);

};

#endif // CGALTRICADINTERFACE_H
