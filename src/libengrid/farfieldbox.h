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

#ifndef FARFIELDBOX_H
#define FARFIELDBOX_H

#include "surfaceoperation.h"

/**
 * Add a far-field box around an imported body.
 *
 * A body exported without its far field is one closed shell; the chain takes it for an internal domain, flips its
 * normals and meshes the body's inside (measured 2026-11-09: a complete, valid-looking mesh of the wrong domain,
 * exit 0). The box makes the case what it is meant to be: the box is the outer shell, wound outward, and every
 * shell inside it is wound with its normals into the solid afterwards (BatchDriver::orientSurface).
 *
 * The box by a factor: centred on the body's bounding box, half-size = factor x the largest extent of that box
 * on every side (factor 10: a launcher of 11 m sits in a 220 m cube). Or by explicit bounds. Each face is a grid
 * of N x N quads as triangles; the surface mesher refines them to the case's maximal edge length (the code is
 * ticked for it by the batch driver). The part is named "farfield" with the next free boundary code.
 *
 * Repair building block (2026-11-09); the rule (factor, centring, name) is open to review.
 */
class FarFieldBox : public SurfaceOperation
{

public: // methods

  FarFieldBox();

  /// the box as a factor of the body's largest bounding-box extent (half-size on every side)
  void setFactor(double f) { m_Factor = f; m_Explicit = false; }

  /// the box by its bounds
  void setBounds(vec3_t x_min, vec3_t x_max) { m_XMin = x_min; m_XMax = x_max; m_Explicit = true; }

  void setSubdivisions(int n) { m_Subdivisions = max(1, n); }
  void setName(QString name) { m_Name = name; }

  int    boundaryCode() const { return m_Code; }
  vec3_t boxMin()       const { return m_XMin; }
  vec3_t boxMax()       const { return m_XMax; }

protected: // methods

  virtual void operate();

protected: // attributes

  double  m_Factor;
  bool    m_Explicit;
  vec3_t  m_XMin, m_XMax;
  int     m_Subdivisions;
  QString m_Name;
  int     m_Code;

};

#endif // FARFIELDBOX_H
