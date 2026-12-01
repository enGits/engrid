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
#ifndef CREATEDUALMESH_H
#define CREATEDUALMESH_H

#include "operation.h"

/**
 * Replace the volume grid by its one-go dual (Dualiser), in place: every dual cell becomes a VTK_POLYHEDRON,
 * every boundary face a surface cell with its boundary code, so that the dual can be looked at, clipped and
 * saved like any other volume grid, and exported (.dnm, polyMesh) from there. The primal is gone afterwards;
 * reload the saved case to get it back.
 */
class CreateDualMesh : public Operation
{

protected: // attributes

  double m_FeatureAngle;   ///< feature angle of the dualiser (degrees)
  bool   m_SplitColumns;   ///< split the prism columns per side at feature edges (sharp edges, borders of boundary codes)
  int    m_TopSplit;       ///< the end rule of the column split (0 automatic, 1 faces, 2 tets)
  bool   m_Validate;       ///< run the dual validator and report
  bool   m_Valid;          ///< the validator's verdict of the last run

protected: // methods

  virtual void operate();

public: // methods

  CreateDualMesh();

  void setFeatureAngle(double a) { m_FeatureAngle = a; }
  void setSplitColumns(bool s)   { m_SplitColumns = s; }
  void setTopSplit(int t)        { m_TopSplit = t; }
  void setValidate(bool v)       { m_Validate = v; }
  bool valid() const             { return m_Valid; }

};

#endif // CREATEDUALMESH_H
