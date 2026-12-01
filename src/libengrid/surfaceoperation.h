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
#ifndef SURFACEOPERATION_H
#define SURFACEOPERATION_H

#include "operation.h"

//==============================================

/// Special structure for working on two (or more) linked cells
/// the cells of an edge and the nodes opposite to it; two cells on a manifold surface, more on a non-manifold edge
struct stencil_t
{
  EgSmallVector<vtkIdType, 4> id_cell;
  EgSmallVector<vtkIdType, 4> id_node;
  EgSmallVector<vtkIdType, 4> type_cell;
  vtkIdType p1, p2;
  bool sameBC;         ///< do all cells have the same BCs?
};

/// Prints out stencil information
ostream& operator<<( ostream &out, stencil_t S );

//==============================================

class SurfaceOperation : public Operation
{

private:

  /** Vector used to store the "Potential Snap Points" of each point,
   *  i.e. the neighbour points belonging to the same edge (boundary or feature) in case of edge points,
   *  all neighbour points in case of simple points and the points belonging to edges in case of fixed points */
  QVector < QVector <vtkIdType> > m_PotentialSnapPoints;


protected: // attributes

  double m_FeatureAngle;
  double m_FeatureSnapTolerance; ///< an entity reference is kept while the node is within this times the local mesh size
  double m_CornerAngleDeficit;   ///< 2*pi minus the incident angles, above which a node is a corner
  double m_EdgeAngle;
  double m_FaceOrientationThreshold;
  bool   m_UniformSnapPoints;
  bool   m_StrictFeatureSnap;


  QVector<vec3_t> m_NodeNormal; ///< node normal vectors
  QVector <VertexMeshDensity> m_VMDvector;

  double m_StretchingFactor;


protected: // methods

  void   computeNormals();
  char   geometricNodeType(vtkIdType id_node);
  double normalIrregularity(vtkIdType id_node);
  void   readVMD();   ///< the rows of the rules of the surface mesh dialog (engrid/surface/rules); the table the dialog derives from them is read only when there is no rules text
  int    findSmallestVMDIndex(vtkIdType id_node); ///< the row of the density table which applies to the node (smallest density among the matching rows)
  bool   edgeAlongFeatureLine(vtkIdType id_node1, vtkIdType id_node2);   ///< the mesh edge runs along a line of the feature tree (false without a tree)
  double typedFeatureAngle();                     ///< the feature angle (degrees) the node types of the grid were made with; 0 = never typed from the tree
  void   setTypedFeatureAngle(double degrees);    ///< .. stored with the grid (field data), so a change of the case's angle re-types the nodes
  void   updateNodeInfo();
  bool   checkSnapPointPairForBcMatch(vtkIdType id_node1, vtkIdType id_node2);
  void   updatePotentialSnapPoints();
  double edgeAngle(vtkIdType id_node1, vtkIdType id_node2);


public:

  SurfaceOperation();
  virtual void operate();

  QVector <vtkIdType> getPotentialSnapPoints( vtkIdType id_node ); ///< Returns a QVector containing neighbour points to which the point id_node can snap.

  int UpdateCurrentMeshDensity();


  void setFeatureAngle(double FA)   { m_FeatureAngle = FA; }

  /**
   * Complain about degenerate edges: an edge shorter than the given fraction of the longest edge of one of its
   * faces (coincident nodes, faces without area). Prints a warning with the first ten pairs of nodes.
   * @param cells the surface cells to look at
   * @param label where the check was made, for the message
   * @param fraction the threshold
   * @return the number of such edges
   */
  int reportDegenerateEdges(const QVector<vtkIdType> &cells, QString label, double fraction = 0.01);
  void setEdgeAngle(double EA)      { m_EdgeAngle = EA; }

  double currentVertexAvgDist(vtkIdType id_node);                 ///< Returns the average distance of id_node to its neighbours
  double CurrentMeshDensity( vtkIdType id_node );                 ///< Returns 1/CurrentVertexAvgDist(id_node)
  char getNodeType(vtkIdType a_node, bool fix_unselected = true); ///< Returns the node type

  /**
   * Get the type of a given edge based on the topology.
   * @param id_node1 first node of the edge
   * @param id_node2 second node of the edge
   * @param fix_unselected fix all edges which belong to unselected boundary codes
   * @return the type of the edge
   */
  char getEdgeType(vtkIdType id_node1, vtkIdType od_node2, bool fix_unselected = false);

  /// passes a vector containing the cells surrounding edge [id_node1,id_node2] by reference and returns its size
  int getEdgeCells( vtkIdType id_node1, vtkIdType id_node2, QVector <vtkIdType> &EdgeCells );

  /// passes a set containing the cells surrounding edge [id_node1,id_node2] by reference and returns its size
  int getEdgeCells( vtkIdType id_node1, vtkIdType id_node2, QSet <vtkIdType> &EdgeCells );

  /// Get VertexMeshDensity object
  VertexMeshDensity getVMD(vtkIdType id_node);

  /// returns the stencil containing id_cell1 and the neighbour cell on side j1 of id_cell1
  stencil_t getStencil(vtkIdType id_cell1, int j1);
  stencil_t getStencil(vtkIdType id_cell1, vtkIdType p1, vtkIdType p2); ///< the stencil of the edge (p1,p2) of id_cell1

  /// desired edge length for id_node
  double desiredEdgeLength(vtkIdType id_node);

  /// mean desired edge length for id_cell
  double meanDesiredEdgeLength(vtkIdType id_cell);

  bool isCell(vtkIdType id_node1, vtkIdType id_node2, vtkIdType id_node3);

  void setStretchingFactor(double sf) { m_StretchingFactor = sf; }

  double getSurfaceDeviation(vtkIdType id_node);

  bool isFeatureNode(vtkIdType id_node);

};

#endif
