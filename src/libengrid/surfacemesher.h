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
#ifndef SURFACEMESHER_H
#define SURFACEMESHER_H

#include "surfacealgorithm.h"

class SurfaceMesher : public SurfaceAlgorithm
{

protected: // attributes


protected: // methods

  virtual void operate();


public:

  SurfaceMesher();

protected:

  bool   m_CorrectCurvature;
  double m_FluctuationLimit;      ///< stop criterion: the fluctuation ratio max(inserted, deleted)/nodes of an iteration, percent
  double m_ChangeLimit;           ///< stop criterion: the change ratio |inserted - deleted|/nodes of an iteration, percent
  double m_LastChangeRatio;       ///< change ratio of the last iteration, percent, signed
  double m_LastFluctuationRatio;  ///< fluctuation ratio of the last iteration, percent
  int    m_LastIterations;        ///< iterations run by the last operate()

public:

  static double defaultFluctuationLimit()  { return 2.0; }
  static double defaultChangeLimit()       { return 0.5; }

  void setCorrectCurvature(bool flag)      { m_CorrectCurvature = flag; }
  void setFluctuationLimit(double percent) { m_FluctuationLimit = percent; }
  void setChangeLimit(double percent)      { m_ChangeLimit = percent; }

  double lastChangeRatio()      const { return m_LastChangeRatio; }
  double lastFluctuationRatio() const { return m_LastFluctuationRatio; }
  int    lastIterations()       const { return m_LastIterations; }

  /// the stop criterion on the last iteration: fluctuation ratio and |change ratio| at or below their limits
  bool converged() const { return m_LastIterations > 0 && m_LastFluctuationRatio <= m_FluctuationLimit && fabs(m_LastChangeRatio) <= m_ChangeLimit; }

};

#endif
