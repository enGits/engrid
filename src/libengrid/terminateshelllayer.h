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
#ifndef TERMINATESHELLLAYER_H
#define TERMINATESHELLLAYER_H

#include "operation.h"

#include <QSet>
#include <QString>

/**
 * @brief Ends the divided shell layer on the patches which carry no layer.
 *
 * Where a wall triangle of the layer shares an edge with a triangle of a patch without a layer (the rim), the
 * columns of the two rim nodes lie in the plane of that patch (ShellLayer holds them there), and the strip between
 * the rim edge and the tops of the two columns lies in the plane as well. This operation closes the surface
 * there (2026-11-03):
 *
 *   1. side faces: per rim edge and per layer the strip between the two columns, as triangles with the patch's
 *      boundary code and the tag cell_layer_rim = 1 (boundary faces of the prisms; VolumeMesher keeps them with
 *      the layer, TetGen never sees them);
 *   2. the footprint: every triangle of the patch which touches a rim node or overlaps a side face in the plane
 *      is removed;
 *   3. the hole is triangulated again in the plane (CGAL's constrained Delaunay triangulation of the removed
 *      triangles' outer boundary and the side faces' edges; the faces inside the removed region and outside the
 *      side faces are kept, with the code of the triangle they replace). No node moves and no node is created.
 *
 * The planes are local: the faces of the patch next to the rim define them, grouped within the feature angle, so a
 * boundary code which covers several planes (the four walls of a duct) is fine as long as each rim lies in one of
 * them; a rim node on two planes (the corner where two symmetry planes meet) keeps its column on their line and
 * belongs to both groups. A curved patch at the rim is refused by ShellLayer before this operation runs.
 *
 * Nothing happens when no patch without a layer touches the layer.
 */
class TerminateShellLayer : public Operation
{

protected: // attributes

  QSet<int> m_WallCodes;      ///< the boundary codes which carry the layer
  int       m_TopCode;        ///< the code of the layer's top patch (its faces never border the rim; -1 = unknown)
  double    m_FeatureAngle;   ///< the angle within which the normals of the patch faces at a rim count as one plane (radians)
  QString   m_Report;
  int       m_NumRimNodes;
  int       m_NumSideFaces;
  int       m_NumDeleted;
  int       m_NumAdded;


protected: // methods

  virtual void operate();


public: // methods

  TerminateShellLayer();

  void setWallCodes(const QSet<int> &codes) { m_WallCodes = codes; }
  void setTopCode(int code)                 { m_TopCode = code; }
  void setFeatureAngle(double rad)          { m_FeatureAngle = rad; }

  QString getReport() const    { return m_Report; }
  int     numRimNodes() const  { return m_NumRimNodes; }
  int     numSideFaces() const { return m_NumSideFaces; }

};

#endif // TERMINATESHELLLAYER_H
