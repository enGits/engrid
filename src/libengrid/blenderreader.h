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
#ifndef BLENDERREADER_H
#define BLENDERREADER_H

#include "iooperation.h"

/**
 * The reader of the Blender export (.begc): a named polygon soup. The import of the soup -- the merge of coincident
 * nodes, the faces with no area, the polygons, the grid and the boundary conditions -- is shared with every reader
 * of a named polygon soup (ObjReader) through readRaw / importFaces.
 */
class BlenderReader : public IOOperation
{

private: // attributes

  bool m_Append;


protected: // methods

  virtual void operate();

  /// the extension of the file name proposed in the dialog
  virtual QString defaultExtension() { return "begc"; }

  /**
   * @brief read the file as it is
   * @param nodes      the node coordinates
   * @param faces      one entry per face: the part index first, then the 0-based node indices of the corners
   * @param part_name  the name of every part (one boundary condition each)
   */
  virtual void readRaw(QVector<vec3_t> &nodes, QVector<QVector<int> > &faces, QVector<QString> &part_name);

  /**
   * @brief a hook between the merge of the nodes and the grid: a derived reader may split or rename parts here
   * @param o2n  the merged node index of every raw node (two raw nodes with the same o2n are one node of the grid)
   */
  virtual void refineParts(const QVector<vec3_t> &nodes, QVector<QVector<int> > &faces, const QVector<int> &o2n, QVector<QString> &part_name) {}

  /// a hook once the grid and the boundary conditions stand: what a derived reader adds to the case
  virtual void finishImport() {}

  /// the import shared by the readers of a named polygon soup
  void importFaces(QVector<vec3_t> &nodes, QVector<QVector<int> > &faces, QVector<QString> &part_name);


protected: // attributes

  double m_RelativeTolerance;


public: // methods

  BlenderReader();

  void setAppendOn() { m_Append = true; }
  void setAppendOff() { m_Append = false; }

};

#endif // BLENDERREADER_H
