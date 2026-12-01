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
#ifndef CADINTERFACE_H
#define CADINTERFACE_H

#include "engrid.h"
#include "meshpartition.h"
#include "surfacealgorithm.h"

#include <QVector>
#include <QPair>

class CadInterface : public SurfaceAlgorithm
{

private: // attributes

  QString m_Name; ///< The name of the CAD interface


protected: // attributes

  vtkUnstructuredGrid* m_FGrid;               ///< the foreground grid to project
  MeshPartition        m_FPart;               ///< MeshPartition for the foreground grid (own, tracking the grid)
  MeshPartition       *m_FPartShared;         ///< a partition of the foreground grid handed in by the caller (shared between the interfaces), or NULL
  QVector<vec3_t>      m_RayPoints;           ///< template for ray cloud to snap points
  vec3_t               m_LastNormal;          ///< last surface normal which was encountered
  double               m_LastRadius;          ///< last surface radius which was encountered
  double               m_LastFacetWidth;      ///< width of the coplanar input facet (strip) the last snap hit; 0 if the geometry has no facets
  bool                 m_Failed;              ///< did the last operation fail
  bool                 m_ShootRayImplemented; ///< flag to determine if shootRay has been implemented
  double               m_CriticalSnapLength;  ///< relative distance to decide between project or real snap


protected: // methods

  /**
   * @brief issue an error message about not implemented functionality
   * Not all functionality will be implemented in every derived class of CadInterface.
   * Certain meshing processes might still work. For this reason an error message will be displayed,
   * rather than preventing instantiation by using abstract methods (=0).
   */
  void notImplemented();

  /**
   * @brief radius of curvature of a faceted input surface, per facet corner, and the width of every facet
   *
   * The facets of an exported surface are chords of the true surface: two facets meeting at an edge with the dihedral
   * angle theta touch the surface half their heights h away from the edge, so R = h / theta (exact for any chord
   * lengths on a circle). Every edge with two faces and theta below the feature angle hands the value to the end of
   * the edge nearer to the centroid of each face (a long facet has a different width at each end: the frustum).
   * Creases (theta >= feature angle) and open edges carry no curvature; they split the faces around a node into
   * sectors, and every corner of a face gets the smallest radius of the edges of its own sector at that node (the
   * base plate of a cylinder stays flat at the rim, the wall keeps its radius). A corner without a value is flat
   * (EG_LARGE_REAL). Measured 2026-11-11: within 1 % of the true radius on cylinders of 16 to 128 segments, both
   * rings of a frustum and every stage of a launcher; flat plates and boxes flat.
   * @param grid           the input surface (triangles; polygons are treated by their area and longest edge)
   * @param part           a partition of all its cells (neighbour tables)
   * @param feature_angle  the case's feature angle in radians
   * @param corner_radius  on return 3 values per cell (index 3*id_cell + corner; only the first three corners of a polygon)
   * @param facet_width    on return the width of every cell: the extent of its coplanar region (faces joined across
   *                       edges turning less than 0.06 degrees, so a flat strip tiled by many triangles counts as one
   *                       facet) along the minor axis of that region's nodes in the plane; a triangle straddling two
   *                       strips takes the width of its neighbours across non-crease edges
   */
  static void computeFacetCurvature(vtkUnstructuredGrid *grid, MeshPartition &part, double feature_angle,
                                    QVector<double> &corner_radius, QVector<double> &facet_width);

  /**
   * @brief the radius at a point of a facet from the three corner radii: the curvature 1/R is interpolated linearly
   * (a flat corner contributes nothing, so a facet between a rim and a flat interior coarsens linearly instead of
   * taking the rim's radius everywhere)
   * @param R   the three corner radii (EG_LARGE_REAL = flat)
   * @param w   the barycentric weights of the point
   */
  static double interpolateRadius(const double *R, const double *w);

  /// barycentric weights w of x in the triangle a, b, c (x is assumed to lie in its plane; clamped to the triangle)
  static void barycentricWeights(vec3_t a, vec3_t b, vec3_t c, vec3_t x, double *w);

  /**
   * @brief set the name
   * The CAD interface should be given a name. This will be used to display messages.
   * A name could, for example, be "triangulated geometry CAD interface".
   * @param name the name to set
   */
  void setName(QString name) { m_Name = name; }


public: // data types

  enum HitType { Miss, HitIn, HitOut };


  //enum PositionType { Inside, Outside, Surface };


public:

  CadInterface();

  void setForegroundGrid(vtkUnstructuredGrid* grid);

  /**
   * Use a partition of the foreground grid (all cells) which the caller owns and keeps valid. The smoother
   * hands one partition to every interface instead of letting each of them build its own tables of the
   * same grid. setForegroundGrid() returns to the own partition.
   */
  void setForegroundPartition(MeshPartition *part);

  MeshPartition& fpart() { return m_FPartShared ? *m_FPartShared : m_FPart; } ///< the partition of the foreground grid in use

  QString name() { return m_Name; }

  /**
   * @brief vital interface method to the geometry
   * This method is a major part of interfacing geometries. The idea is to provide something like
   * a virtual laser scanner. The concept of a ray-tracing interface has been taken from the
   * open-source CAD software BRL-CAD (see http://brlcad.org).
   * @param x the origin of the ray
   * @param v the direction of the ray
   * @param x_hit if the ray hits this contains the intersection point between ray and geometry
   * @param n_hit if the ray hits this contains the geometry normal vector at the intersection point
   * @param r if the ray hits this contains the surface radius at the intersection point
   * @return the result (Miss, HitIn, HitOut)
   */
  virtual HitType shootRay(vec3_t x, vec3_t v, vec3_t &x_hit, vec3_t &n_hit, double &r);

  /**
   * @brief compute all intersections of a ray and the CAD geometry.
   * @param x the origin of the ray
   * @param v the direction of the ray
   * @param intersections will hold all intersections with the goemtry
   */
  virtual void computeIntersections(vec3_t x, vec3_t v, QVector<QPair<vec3_t,vtkIdType> > &intersections) { notImplemented(); }

  /**
   * @brief check if shootRay is available (implemented)
   * @return true id shootRay is available
   */
  bool shootRayAvailable() { return m_ShootRayImplemented; }

  /**
   * @brief snap a point to the geometry
   * If you want to snap a node of the grid, consider using snapNode because it might be faster.
   * Curvature correction only applies to certain geometric models (e.g. STL).
   * @param x the position of the point to snap
   * @param correct_curvature flag to determine if corveture correction shall be used
   * @return the snapped position
   */
  virtual vec3_t snap(vec3_t x, bool correct_curvature = false);

  virtual vec3_t snapWithNormal(vec3_t x, vec3_t, bool correct_curvature = false) { return snap(x, correct_curvature); }
  virtual vec3_t snapToEdge(vec3_t x) { notImplemented(); return vec3_t(); }

  /**
   * Snap to one identified feature line rather than to the nearest one.
   *
   * A feature line is identified by the pair of boundary codes it separates. Snapping to
   * the nearest line pulls a node across a thin sheet as soon as the opposite rim is
   * closer than the local mesh size, which is the normal case on a one cell wide strip
   * (a wing tip). Falls back to the unrestricted snap if the line is unknown here.
   */
  virtual vec3_t snapToEdge(vec3_t x, int, int) { return snapToEdge(x); }
  virtual vec3_t snapToCorner(vec3_t x) { notImplemented(); return vec3_t(); }

  /**
   * @brief snap a node of the foreground grid
   * Curvature correction only applies to certain geometric models (e.g. STL).
   * @param id_node the node to snap
   * @param correct_curvature flag to determine if corveture correction shall be used
   * @return the snapped position
   */
  virtual vec3_t  snapNode(vtkIdType id_node, bool correct_curvature = false);

  /**
   * @brief snap a node of the foreground grid using an alternate position
   * Curvature correction only applies to certain geometric models (e.g. STL).
   * @param id_node the node to snap
   * @param x the position to snap
   * @param correct_curvature flag to determine if curvature correction shall be used
   * @return the snapped position
   */
  virtual vec3_t  snapNode(vtkIdType id_node, vec3_t x, bool correct_curvature = false);

  /**
   * @brief project a point onto the geometry
   * If you want to project a node of the mesh, consider using projectNode because it might be faster.
   * This methods project in forward and backward direction and takes the closer point.
   * Curvature correction only applies to certain geometric models (e.g. STL).
   * @param x the position of the point to project
   * @param v the direction of projection
   * @param strict_direction if set to true only the forward direction will be considered
   * @param correct_curvature set this to true if you want to use curvature correction
   * @return the projected point
   */
  virtual vec3_t project(vec3_t x, vec3_t v, bool strict_direction = false, bool correct_curvature = false);

  /**
   * @brief project a node of the foreground mesh onto the geometry
   * This methods project in forward and backward direction and takes the closer point.
   * Curvature correction only applies to certain geometric models (e.g. STL).
   * @param id_node the node to project
   * @param strict_direction if set to true only the forward direction will be considered
   * @param correct_curvature set this to true if you want to use curvature correction
   * @return the projected point
   */
  virtual vec3_t projectNode(vtkIdType id_node, bool strict_direction = false, bool correct_curvature = false);

  /**
   * @brief project a node of the foreground mesh onto the geometry using an alternate position
   * This methods project in forward and backward direction and takes the closer point.
   * Curvature correction only applies to certain geometric models (e.g. STL).
   * @param id_node the node to project
   * @param x the position to project
   * @param strict_direction if set to true only the forward direction will be considered
   * @param correct_curvature set this to true if you want to use curvature correction
   * @return the projected point
   */
  virtual vec3_t projectNode(vtkIdType id_node, vec3_t x, bool strict_direction = false, bool correct_curvature = false);

  /**
   * @brief project a node of the foreground mesh onto the geometry using an alternate position and direction
   * This methods project in forward and backward direction and takes the closer point.
   * Curvature correction only applies to certain geometric models (e.g. STL).
   * @param id_node the node to project
   * @param x the position to project
   * @param v the direction of projection
   * @param strict_direction if set to true only the forward direction will be considered
   * @param correct_curvature set this to true if you want to use curvature correction
   * @return the projected point
   */
  virtual vec3_t projectNode(vtkIdType id_node, vec3_t x, vec3_t v, bool strict_direction = false, bool correct_curvature = false);

  virtual vec3_t correctCurvature(vec3_t x) { return x; }

  virtual double getRadius(vtkIdType id_node);

  //vtkIdType lastProjTriangle() { return -1; } /// delete this ???

  bool      failed()           { return m_Failed; }
  vec3_t    getLastNormal()    { return m_LastNormal; }
  double    getLastRadius()    { return m_LastRadius; }
  double    getLastFacetWidth() { return m_LastFacetWidth; }

};

#endif // CADINTERFACE_H
