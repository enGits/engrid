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

#ifndef FILLHOLES_H
#define FILLHOLES_H

#include "surfaceoperation.h"

/**
 * Close the holes of an imported surface: every loop of edges with only one face is triangulated by ear
 * clipping in the loop's mean plane and the triangles take the boundary code of the faces around the rim.
 *
 * A hole is what a deleted or never exported face leaves behind (measured on a generic launcher: a 2 x 2 facet
 * patch, 8 rim edges, 0.04 m^2). The rim loop is followed along the direction the existing faces give their
 * boundary edges, so the new triangles continue the winding of the surface around them. A loop longer than the
 * limit is a missing part, not a hole -- it is left open and reported, the health report refuses it afterwards.
 *
 * Repair building block (2026-11-09); the geometric rule (planar ear clipping, no new nodes, the limit) is open
 * to review.
 */
class FillHoles : public SurfaceOperation
{

public: // methods

  FillHoles();

  void setMaxLoopEdges(int n) { m_MaxLoopEdges = n; }

  int numLoopsFilled()   const { return m_NumFilled; }
  int numLoopsLeft()     const { return m_NumLeft; }
  int numTrianglesAdded() const { return m_NumTriangles; }

protected: // methods

  virtual void operate();

  /// the open edges as directed chains (a -> b as the single face traverses it), one QVector per closed loop
  void collectLoops(QList<QVector<vtkIdType> > &loops, QList<int> &codes, QList<QVector<vtkIdType> > &open_chains);

  /// ear clipping of one loop in its mean plane; returns the triangles as node triples (reversed loop direction)
  bool triangulateLoop(const QVector<vtkIdType> &loop, QList<QVector<vtkIdType> > &triangles, double &area);

protected: // attributes

  int m_MaxLoopEdges;
  int m_NumFilled;
  int m_NumLeft;
  int m_NumTriangles;

};

#endif // FILLHOLES_H
