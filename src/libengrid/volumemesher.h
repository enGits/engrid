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
#ifndef VOLUMEMESHER_H
#define VOLUMEMESHER_H

#include "operation.h"
#include "shelllayer.h"
#include "divideshelllayer.h"

#include <QSet>

#include <vtkSmartPointer.h>
#include <vtkUnstructuredGrid.h>

/**
 * The volume mesh from a surface mesh: the prismatic boundary layer and the tetrahedral fill.
 *
 * The layer is created with the far field kept, and the prisms are kept aside while TetGen fills the
 * volume between the layer top and the far field; the prisms are then put back by matching the layer
 * top nodes (bit-identical coordinates, both grids come from the same surface) and the interface
 * between prisms and tets is opened. The same sequence serves the GUI action "Create volume mesh"
 * and the batch driver, which runs the two stages separately to save a case in between.
 *
 * The layer is the prism layer on a level-set shell, divided into layers along its columns, with the
 * parameters of the boundary layer tab of the mesh parameters (section engrid/shelllayer/settings); the
 * wall is the set of codes selected there. The classical marching layer is kept for the batch driver
 * (--layer classical, direction --march auto|A|B).
 */
class VolumeMesher : public Operation
{

public:

  enum Direction { DIRECTION_AUTO, DIRECTION_A, DIRECTION_B };
  enum Method    { METHOD_SHELL, METHOD_CLASSICAL };

private: // attributes

  bool      m_CreateLayer;
  bool      m_CreateTets;
  bool      m_TypesOnly = false;    ///< the shell layer stops after its node classification and margin file (batch --node-types)
  bool      m_DirectionSet;
  Direction m_Direction;
  bool      m_MethodSet;
  Method    m_Method;
  int       m_TetPasses;
  bool      m_TetRefineInPlace;
  double    m_TetRefineQuality;
  int       m_InterfaceCode;                            ///< layer top patch between prisms and tets (-1: none)
  vtkSmartPointer<vtkUnstructuredGrid> m_PrismaticGrid; ///< the prism layer kept aside until the fill is done

private: // methods

  void mergePrismLayer();   ///< append the prism layer, its top nodes mapped onto the tet grid's interface nodes; the interface faces are left out
  void createClassicalLayer(Direction direction);
  void createShellLayer();
  void splitLayerFromGrid(const QSet<int> &wall_codes, int top_code, int shell_code);   ///< the prisms and the wall go aside, the grid keeps the surface TetGen fills
  QSet<int> wallCodes();   ///< the boundary codes selected on the boundary layer tab (engrid/blayer/settings)

public:

  VolumeMesher();

  void setCreateLayer(bool on)        { m_CreateLayer = on; }
  void setCreateTets(bool on)         { m_CreateTets = on; }
  void setTypesOnly(bool on)          { m_TypesOnly = on; }
  void setDirection(Direction d)      { m_Direction = d; m_DirectionSet = true; }   ///< overrides the mesh parameters (batch --march)
  void setMethod(Method m)            { m_Method = m; m_MethodSet = true; }         ///< overrides the mesh parameters (batch --layer)
  void setTetPasses(int n)            { m_TetPasses = n; }
  void setTetRefineInPlace(bool on)   { m_TetRefineInPlace = on; }
  void setTetRefineQuality(double q)  { m_TetRefineQuality = q; }

  int                  interfaceCode() const { return m_InterfaceCode; }
  vtkUnstructuredGrid* prismaticGrid()       { return m_PrismaticGrid; }

  void createLayer();   ///< stage 1: the prismatic layer (kept aside if the fill follows)
  void createTets();    ///< stage 2: the tetrahedral fill of the one volume, then the merge of the layer

  virtual void operate();

  /**
   * The parameters of the shell layer and of its division as the boundary layer tab of the mesh parameters
   * stores them in the case (section engrid/shelllayer/settings), and the tab's "stop after prism layer".
   * Returns false if the case has none; the parameters are then the defaults (the measured values of the
   * layer; the shell's band [0.5, 2] and 5 mesh smoothing sweeps of the regression cases).
   */
  static bool      readShellSettings(ShellLayer::Parameters &layer, DivideShellLayer::Parameters &division, bool *stop_after_layer = NULL);
  /// the point fields layer_y0 (from the layer rules) and layer_height = H(y0, s, N) on the surface mesh
  void             layerFields(const QSet<int> &wall, const DivideShellLayer::Parameters &division, QString &report);
  static void      writeShellSettings(const ShellLayer::Parameters &layer, const DivideShellLayer::Parameters &division, bool stop_after_layer);
  static QString   directionName(Direction d);
  static Direction directionFromName(QString name);
  static QString   methodName(Method m);
  static Method    methodFromName(QString name);

};

#endif // VOLUMEMESHER_H
