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
// 
#ifndef TETGENOPERATION_H
#define TETGENOPERATION_H

#include <CGAL/Simple_cartesian.h>
#include <CGAL/AABB_tree.h>
#include <CGAL/AABB_traits_3.h>
#include <CGAL/AABB_triangle_primitive_3.h>
#include <CGAL/AABB_segment_primitive_3.h>

#include "operation.h"
#include "tetgen.h"
#include "edgelengthsourcemanager.h"

class TetGenOperation;

class TetGenOperation : public Operation
{

protected: // data types

  struct segment_t
  {
    int node1, node2;
  };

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


protected: // attributes

  double m_MinimalEdgeLength;
  double m_MaximalEdgeLength;
  double m_GrowthFactor;
  double m_NodesPerQuarterCircle;
  double m_2dFeatureResolution;
  double m_3dFeatureResolution;
  double m_FeatureAngle;
  int    m_NumHolePoints;   ///< hole points handed to TetGen in the last PLC call
  bool   m_SurfaceClosed;   ///< every surface component of the last PLC call was closed (TetGen removes the exterior and the holes itself -> direct read-back)
  int    m_OrgDir;
  int    m_CurDir;
  int    m_VolDir;

  EdgeLengthSourceManager m_ELSManager;

  QString m_TetGenPath;


protected: // methods

  void copyToTetGen(tetgenio &tgio, vtkUnstructuredGrid *alt_grid = NULL);
  void copyFromTetGen(tetgenio &tgio);

  void tetgen(QString flags, vtkUnstructuredGrid *background_grid = NULL);

  /**
   * Refine the tetrahedral mesh held in m_Grid in place (TetGen -r): every tetrahedron gets a maximal volume from the
   * edge length sources evaluated at its centroid (the same 0.66 x source length that the background metric uses),
   * TetGen subdivides where the bound is violated and keeps the boundary (-Y). No background mesh, no size
   * interpolation by point location.
   * The bound is applied gradually: per round a tetrahedron may at most be split to an eighth of its volume, so a
   * large far-field tetrahedron that only touches a fine region is not refined to the fine size throughout (the
   * children are re-evaluated in the next round); rounds repeat until no tetrahedron violates its bound.
   * @param quality the -q argument, e.g. "1.2/0"
   * @param max_rounds the maximal number of refinement rounds
   * @return the number of rounds run
   */
  /// stops with the count and the place when TetGen left tetrahedra of zero or negative volume (a folded surface)
  void checkTetVolumes(const QString &stage);

  int  tetgenRefine(QString quality, int max_rounds = 10);
  /// fill the refinement input; returns the number of tetrahedra whose volume exceeds their bound from the sources
  int  copyToTetGenForRefinement(tetgenio &tgio);

  /**
   * Hand TetGen one hole point inside every inner closed shell of the surface (the body, or the top of its prism
   * layer), so that TetGen removes the tetrahedra inside itself and the read-back needs no classification.
   * The outer shell is the closed component with the largest enclosed volume; the point lies a small fraction of an
   * edge length off the largest triangle of the inner shell, on the enclosed side.
   * @return the number of hole points (0 if the surface is not closed -- then nothing is added)
   */
  int  addHolePoints(tetgenio &tgio);

  /**
   * Read TetGen's result back without any classification: TetGen (-Y) keeps the input points with their indices and
   * the boundary triangles, so the grid's own triangles are kept, TetGen's new points are appended and the
   * tetrahedra replaced. Valid after a refinement round, and after a PLC pass whose interior was removed by hole
   * points.
   * @return false if TetGen did not preserve the input points (the caller falls back to copyFromTetGen)
   */
  bool copyFromTetGenDirect(tetgenio &tgio);
  void readSettings();

  QString qualityText();


public:

  TetGenOperation();

};

#endif // TETGENOPERATION_H
