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
#ifndef GUIEDGELENGTHSOURCEGEOMETRY_H
#define GUIEDGELENGTHSOURCEGEOMETRY_H

#include "edgelengthsource.h"
#include "ui_guiedgelengthsourcegeometry.h"

#include <QSharedPointer>

/**
 * @brief An edge length inside a closed surface read from a file (STL, PLY, OBJ, VTP, VTK polydata).
 *
 * Inside and outside are decided by a level set of the surface (OpenVDB, meshToLevelSet with its sign flood fill)
 * at the voxel size given or, by default, half the edge length: one accessor lookup per query, whatever the number
 * of triangles -- TetGen asks per tetrahedron per refinement round and the surface mesher per node per iteration.
 * The level set is built once, at the first query; the surface alone is read for the display. The surface must be
 * closed (every edge in two triangles): on an open surface inside is undefined, and the source refuses it with the
 * count of its open edges. Inside the source gives its edge length, outside nothing, as the box source does.
 *
 * The line in engrid/sources: "geometry: NAME; FILE; LENGTH; VOXEL;" -- a relative FILE is taken from the case
 * directory (the current case file's directory, else the working directory).
 */
class GuiEdgeLengthSourceGeometry : public GuiEdgeLengthSource<Ui::GuiEdgeLengthSourceGeometry>
{

public: // data types

  struct Impl;   ///< the loaded surface and the level set (OpenVDB stays out of this header)


protected: // attributes

  QString m_FileName;   ///< as stored: relative to the case directory when the file lies below it
  double  m_Length;     ///< the edge length inside
  double  m_Voxel;      ///< voxel of the level set; 0 = half the edge length
  double  m_Offset;     ///< the region's boundary moved outward by this distance (negative: inward) without a change to the file
  QSharedPointer<Impl> m_Impl;


protected: // methods

  void browse();                        ///< the file dialog of the "..." button
  bool loadSurface(QString &message);   ///< read the file into m_Impl (triangles, merged points); false with a message on a problem
  bool buildLevelSet(QString &message); ///< the level set from the loaded surface; false with a message on a problem
  int  halfWidth(double voxel) const;   ///< the band of the level set in voxels: three, or what the offset needs


public: // methods

  GuiEdgeLengthSourceGeometry();

  virtual bool    read(QString txt);
  virtual QString write();
  virtual void    setDlgFields();
  virtual void    readDlgFields();
  virtual double  edgeLength(vec3_t x);
  virtual vtkSmartPointer<vtkPolyData> displaySurface();

  QString fileName() const { return m_FileName; }
  QString absoluteFileName() const;   ///< the file as it is opened
  double  length() const { return m_Length; }
  double  offset() const { return m_Offset; }

  /// the directory a relative file name is taken from: the current case file's directory, else the working directory
  static QString caseDirectory();

};

#endif // GUIEDGELENGTHSOURCEGEOMETRY_H
