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
#ifndef foamwriter_H
#define foamwriter_H

class FoamWriter;

#include "iooperation.h"
#include "polymesh.h"
#include "facemesh.h"

/**
 * Writer for OpenFOAM poly-cell grids
 */
class FoamWriter : public IOOperation
{

protected: // attributes
  
  QString                    m_Path;
  QMap<int, QList<QString> > m_Bc2Vol;
  QString                    m_CurrentVolume;
  bool                       m_CreateCellZones;
  QList<int>                 m_CellZoneLimits;
  QList<QString>             m_CellZoneNames;
  QString                    m_FixedFileName;
  bool                       m_NoDialog;
  bool                       m_Dualise;        ///< write the PolyMesh dual (tets dualised, prisms kept) instead of the primal cells

protected: // methods
  
  void writePoints(const FaceMesh &poly);
  void writeFaces(const FaceMesh &poly);
  void writeOwner(const FaceMesh &poly);
  void writeNeighbour(const FaceMesh &poly);
  void writeBoundary(const FaceMesh &poly);
  void writeCellZones();

  bool    hasNeighbour(int bc);
  QString getNeighbourName(int bc);

  PolyMesh* createSinglePolyMesh();

  void writeSingleVolume();
  void writeMultipleVolumes();

  void setFixedFileName(QString file_name);

  virtual void operate();
  
public: // methods
  
  FoamWriter();

  void setDualise(bool dualise) { m_Dualise = dualise; }

  /// GUI: the one-go dual (Dualiser) of the current grid into a directory chosen by the user
  void writeDual();

  /// batch: write constant/polyMesh below an existing directory, no dialog
  void writeToDirectory(QString dir) { setFixedFileName(dir); operate(); }

  /// batch: write a given face-based mesh (e.g. the Dualiser's) as constant/polyMesh below an existing directory
  void writeFaceMeshToDirectory(const FaceMesh &mesh, QString dir);

  /// the file ParaView opens a case by: <dir>/<name of dir>.foam (empty)
  static QString foamFileName(QString dir);
  static void    touchFoamFile(QString dir);
  
};

#endif
