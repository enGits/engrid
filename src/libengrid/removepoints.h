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
#ifndef REMOVEPOINTS_H
#define REMOVEPOINTS_H

#include "surfaceoperation.h"

#include <vtkUnstructuredGrid.h>
#include <vtkPolyData.h>
#include <vtkSignedCharArray.h>

#include <QVector>
#include <QString>
#include <QTextStream>
#include <QTime>

class RemovePoints : public SurfaceOperation
{

protected:

  int    m_NumRemoved;
  double m_Threshold;
  bool   m_ProtectFeatureEdges;
  bool   m_PerformGeometricChecks;
  double m_SurfaceTolerance; ///< an inscribed node may be this far (in longest edges) above its enclosing triangle and still be removed (<= 0: no hunt)
  int    m_NumInscribedRemoved;
  int    m_NumChordRemoved;
  bool   m_InscribedOnly;    ///< only hunt inscribed nodes, leave the edge lengths alone
  bool   m_UpdatePSP;

  QVector<bool> m_IsFeatureNode;
  QVector<bool> m_Fixed;

public:

  RemovePoints();

  virtual void operate();

  int  getNumRemoved() { return m_NumRemoved; }
  void setProtectFeatureEdgesOn()  { m_ProtectFeatureEdges = true; }
  void setProtectFeatureEdgesOff() { m_ProtectFeatureEdges = false; }
  void setPerformGeometricChecksOn()  { m_PerformGeometricChecks = true; }
  void setPerformGeometricChecksOff() { m_PerformGeometricChecks = false; }
  void setUpdatePSPOn()  { m_UpdatePSP = true; }
  void setUpdatePSPOff() { m_UpdatePSP = false; }
  void setThreshold(double v) { m_Threshold = v; }
  void setSurfaceTolerance(double t) { m_SurfaceTolerance = t; }
  void setInscribedOnly(bool b) { m_InscribedOnly = b; }
  int  getNumInscribedRemoved() { return m_NumInscribedRemoved; }
  int  getNumChordRemoved() { return m_NumChordRemoved; }
  void fixNodes(const QVector<bool> &fixnodes);

protected:

  virtual bool checkEdge(vtkIdType id_node1, vtkIdType id_node2);

  /**
   * A simple node with exactly three neighbours: three triangles inside a fourth one.
   * Such a node carries no resolution (its removal leaves the enclosing triangle) and no swap can
   * improve it, because every edge around it is locked. It is removed regardless of the edge lengths,
   * unless it stands further above its enclosing triangle than the surface tolerance allows.
   */
  bool isInscribedNode(vtkIdType id_node);

  /**
   * A boundary edge vertex whose two neighbours along its line are joined by an edge of their own (a chord):
   * the triangle (neighbour, node, neighbour) has all three nodes on the line and no area the smoothing
   * could give it; the swap never touches it (the chord's two faces look like a 180 degree fold) and the
   * edges along the line may be of a fine length. It is removed along the line regardless of the lengths.
   * (The import of ConcaveConvex carries such triangles; once an insertion splits the chord, a node of one
   * patch sits on the line between two line nodes and the wall is folded there, 2026-10-25.)
   */
  bool isChordVertex(vtkIdType id_node);

  void markFeatureEdges();

  /// deletes set of points DeadNodes
  bool deleteSetOfPoints(const QVector<vtkIdType>& deadnode_vector,
                         const QVector<vtkIdType>& snappoint_vector,
                         const QVector<vtkIdType>& all_deadcells,
                         const QVector<vtkIdType>& all_mutatedcells);
  
  /// returns a valid potential snappoint (checks for flipped cells, etc). If none is found, returns -1.
  bool isSnapPoint(vtkIdType id_node1, vtkIdType id_node2,
                   QVector<vtkIdType>& dead_cells, QVector<vtkIdType>& mutated_cells,
                   int& num_newpoints, int& num_newcells,
                   const QVector<bool>& marked_nodes);
  
  /// returns true if moving id_node to position P leads to flipped cells
  bool flippedCell(vtkIdType id_node, vec3_t x_new, vtkIdType id_cell);
  bool flippedCell2(vtkIdType id_node, vec3_t x_new);
  
  /// returns number of common neighbour nodes of id_node1 and id_node2. IsTetra becomes true if id_node1 and id_node2 belong to the edge of a tetrahedron.
  int numberOfCommonPoints( vtkIdType id_node1, vtkIdType id_node2, bool& IsTetra );

  /// returns number of common neighbour nodes of id_node1 and id_node2. IsTetra becomes true if id_node1 and id_node2 belong to the edge of a tetrahedron.
  bool checkForDestroyedVolumes( vtkIdType id_node1, vtkIdType id_node2, int& N_common_points );
  
};

#endif
