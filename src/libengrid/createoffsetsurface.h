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
#ifndef CREATEOFFSETSURFACE_H
#define CREATEOFFSETSURFACE_H

#include "operation.h"
#include "vdboffsetsurface.h"

#include <QSet>
#include <QString>
#include <QStringList>

/**
 * @brief Offset surface of selected boundary patches, added to the grid as a new patch.
 *
 * The selected patches must form a closed surface. The offset is constant, or a factor of a point field of the
 * grid (e.g. node_meshdensity_desired, the desired edge length). The level-set work is done by VdbOffsetSurface;
 * this operation only extracts the patches, runs it and puts the result into the grid under a new boundary code
 * (setAddAsPatch(false) keeps it in getOutput() only). It also carries the command line `engrid --offset-surface`.
 */
class CreateOffsetSurface : public Operation
{

private: // attributes

  QSet<int>                     m_BoundaryCodes;
  QString                       m_HeightArray;
  QString                       m_PatchName;
  bool                          m_AddAsPatch;
  VdbOffsetSurface::Parameters  m_Params;
  vtkSmartPointer<vtkPolyData>  m_Output;
  QString                       m_Report;


protected: // methods

  virtual void operate();


public: // methods

  CreateOffsetSurface();

  void setBoundaryCodes(const QSet<int> &bcs)              { m_BoundaryCodes = bcs; }
  void setHeightArray(QString name)                        { m_HeightArray = name; }
  void setPatchName(QString name)                          { m_PatchName = name; }
  void setAddAsPatch(bool add)                             { m_AddAsPatch = add; }
  void setParameters(const VdbOffsetSurface::Parameters &p) { m_Params = p; }

  vtkPolyData* getOutput() { return m_Output; }
  QString      getReport() const { return m_Report; }

  /// `engrid --offset-surface CASE.egc [options]`: returns the exit code
  static int     runCommandLine(const QStringList &args);
  static QString usageText();

};

#endif // CREATEOFFSETSURFACE_H
