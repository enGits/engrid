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
#ifndef OBJREADER_H
#define OBJREADER_H

#include "blenderreader.h"

#include <QMap>

/**
 * @brief the reader of a Wavefront OBJ file: every object ('o' line; the groups 'g' when the file has no objects) is
 *        one boundary condition named after it, with the merge, the checks and the polygons of the Blender import
 *
 * An object whose name ends in "_thin" (a fin, a plate, a vane) is a thin body which the evolving-mesh rules cannot
 * protect: four triangles of zero thickness have no interior node to shoot a ray from and the top and the bottom share
 * their nodes (Oliver 2026-11-12). Its connected components (the four fins of one object) are made one boundary
 * condition each, NAME-c1 ..., and every component gets a rule for the surface mesher: the edge length
 * thin_factor x the smallest extent of its tight bounding box, so a fin of 75 mm thickness is meshed by triangles of
 * 75 mm whatever its orientation. The box is the extent along the eigenvectors of the area-weighted covariance of the
 * facet normals (the thickness direction is the one most of the normal mass points along; for a fin at odd angles
 * the same 0.075 x 1.5 x 1.5 as aligned, measured 2026-11-12 on the fins of a launcher, where CGAL's optimal
 * oriented box gives 0.0749 x 1.498 x 1.5 in 0.06 s and the Cartesian box 0.59 x 1.6 x 1.7). One number per
 * component, no rays: a local thickness goes to zero at the sharp edges of a diamond profile and drove 15 600
 * triangles into one fin where this rule leaves 1 762.
 *
 * The rules are prefix rules ("NAME-c1* = 0.075;") so they survive a later split of the component into patches at its
 * feature edges. In the GUI they are appended to the surface mesh rules at the import; the batch appends them after
 * the settings file is loaded (thinRules), since the settings replace the case's XML. The record of the boxes goes
 * to the section engrid/repair/thin ("name thickness extent2 extent3" per line).
 */
class ObjReader : public BlenderReader
{

private: // attributes

  double                m_ThinFactor;      ///< the edge length of a thin component is this factor x the smallest extent of its box
  QMap<QString, vec3_t> m_ThinExtents;     ///< the extents of the tight box per thin component (sorted, smallest first)
  QStringList           m_ThinOrder;       ///< the thin components in the order of the file


protected: // methods

  virtual QString defaultExtension() { return "obj"; }
  virtual void    readRaw(QVector<vec3_t> &nodes, QVector<QVector<int> > &faces, QVector<QString> &part_name);
  virtual void    refineParts(const QVector<vec3_t> &nodes, QVector<QVector<int> > &faces, const QVector<int> &o2n, QVector<QString> &part_name);
  virtual void    finishImport();


public: // methods

  ObjReader();

  static QString thinSuffix() { return "_thin"; }

  void   setThinFactor(double f) { m_ThinFactor = f; }
  double thinFactor() const { return m_ThinFactor; }

  /// the rules for the surface mesher, one prefix rule per thin component ("NAME-c1* = 0.075;\n" ...), empty without thin objects
  QString thinRules() const;

  /// the record of the boxes for the case (section engrid/repair/thin): "name thickness extent2 extent3" per line
  QString thinRecord() const;

  /// write the rules into engrid/surface/rules (once) and the record into engrid/repair/thin of the current case
  void applyToCase() const;

  /**
   * @brief the extents of the tight bounding box of a closed thin surface
   * @param x      the node coordinates
   * @param faces  the faces as lists of indices into x
   * @return the extents along the box's axes, sorted smallest first (the thickness is [0])
   */
  static vec3_t tightBoxExtents(const QVector<vec3_t> &x, const QList<QVector<int> > &faces);

};

#endif // OBJREADER_H
