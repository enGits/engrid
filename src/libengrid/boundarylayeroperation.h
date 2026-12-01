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
#ifndef BOUNDARYLAYEROPERATION_H
#define BOUNDARYLAYEROPERATION_H

#include "surfaceoperation.h"
#include "edgelengthsourcemanager.h"
#include "cadinterface.h"

class BoundaryLayerOperation;


class BoundaryLayerOperation : public SurfaceOperation
{

protected: // data types

  enum nodetype_t { NormalNode, EdgeNode, CornerNode };


protected: // attributes

  QVector<vec3_t>           m_BoundaryLayerVectors;
  QVector<vec3_t>           m_InitialLayerVectors;   ///< the vectors before the smoothing (per node: the combined group normals, knife rule applied); unit length
  QVector<bool>             m_KnifeNode;             ///< the node lies on a knife edge (two sides more than 135 degrees apart) or is a corner where knife edges meet
  QVector<vec3_t>           m_LimitPlaneNormals;
  QVector<int>              m_BoundaryLayerCodes;
  QVector<bool>             m_BoundaryLayerNode;
  QVector<nodetype_t>       m_NodeTypes;
  QVector<QSet<vtkIdType> > m_SnapPoints;
  QVector<double>           m_Height;
  QSet<int>                 m_LayerAdjacentBoundaryCodes;
  double                    m_FeatureAngle;
  double                    m_StretchingRatio;
  double                    m_FarfieldRatio;
  double                    m_FirstLayerHeight;
  int                       m_NumDesiredLayers;
  double                    m_MaxHeightInGaps;
  double                    m_FaceSizeLowerLimit;
  double                    m_FaceSizeUpperLimit;
  double                    m_FaceAngleLimit;
  bool                      m_UseGrouping;
  double                    m_GroupingAngle;
  bool                      m_PolyhedralBoundaryLayer;
  bool                      m_VectorsOnly;   ///< computeBoundaryLayerVectors stops at the unit vectors: no classical heights (the shell layer has its own)
  bool                      m_TriangulateFarfield;
  bool                      m_MergeTopLayer;
  bool                      m_ForcePrimalLayer;  ///< batch: ignore polyhedral/merge-top-layer settings
  double                    m_MaxShellAngle;
  double                    m_SmoothShellLowerFraction;
  double                    m_SmoothShellUpperFactor;
  int                       m_SmoothShellIterations;
  int                       m_LaplaceShellSweeps;
  double                    m_LaplaceShellOmega;
  int                       m_NumBoundaryLayerVectorRelaxations;
  int                       m_NumBoundaryLayerHeightRelaxations;
  int                       m_NumLayers;
  int                       m_NumBufferLayers;
  vtkUnstructuredGrid*      m_ShellGrid;
  std::vector<double>       m_RelativeHeights;
  double                    m_DesiredTotalHeight; ///< the requested total height (the last entry of the desired profile)

  /**
   * How a column's height is bounded where it would run into another layer wall:
   * 0 = the ray cast along the vector against the displaced walls (limitHeights),
   * 1 = the exact distance to the medial surface along the column (limitHeightsByMedialDistance),
   * 2 = both.
   */
  int                       m_GapMode;
  /// a wall met by the column caps it only if its inward direction is within this angle of antiparallel to the column
  double                    m_GapMeetingAngle;
  /// a capped column keeps the first layer height and re-fits its stretching ratio instead of scaling the profile
  bool                      m_KeepFirstLayer;

  int m_DrnumBuffer = 4;


protected: // methods

  void readSettings();
  void correctBoundaryLayerVectors();
  void computeBoundaryLayerVectors();
  void computeLimitPlaneNormals();
  void addToSnapPoints(vtkIdType id_node, vtkIdType id_snap);
  virtual void computeNodeTypes();
  /// called with the vectors the smoothing starts from (group normals combined, knife rule applied); a derived
  /// class may replace them (the shell layer starts from the max-min column where the margin is small)
  virtual void prepareBoundaryLayerVectors() {}
  /// called after every relaxation pass; a derived class may hold the vectors to a constraint (the shell layer
  /// keeps every node above the margin it started with)
  virtual void constrainBoundaryLayerVectors() {}
  /// the weight of a neighbour's vector in the relaxation of a node, a factor on the isotropic/directional weight
  /// (the shell layer lets a knife-edge column, which lies in the faces around it, count by its margin there)
  virtual double neighbourWeight(vtkIdType /*id_node*/, vtkIdType /*id_snap*/) { return 1.0; }
  void storeNodeTypeFields(const QVector<int> &num_feature_edges);   ///< node_layer_type / node_feature_edges into the grid
  void smoothBoundaryLayerVectors(int n_iter, double w_iso = 1.0, double w_dir = 0.0, QVector<bool> *node_fixed = NULL);
  void writeBoundaryLayerVectors(QString file_name, int counter = -1);
  void computeDesiredHeights();
  bool faceFine(vtkIdType id_face, double scale);
  void computeHeights();

  void   fixBoundaryLayerVectors(const QList<vtkIdType> &bad_cells, int num_smooth_iter);
  double largestAngle(vtkIdType id_node1, vtkIdType id_node2);
  void   writeWallGrid(QString file_name, int counter = -1);

  void   laplacianIntersectSmoother(const QVector<bool>& on_boundary);
  void   weightedSmoother(const QVector<bool>& on_boundary);
  void   angleSmoother(const QVector<bool>& on_boundary, const QVector<bool>& is_convex, QVector<vec3_t>& grid_pnts);
  void   intersectSmoother(const QVector<bool>& on_boundary, const QVector<bool>& is_convex, QVector<vec3_t>& grid_pnts);
  void   laplacianSmoother();
  void   pushOut(const QVector<bool>& on_boundary, const QVector<bool>& is_convex);
  void   limitHeights(double safety_factor);
  void   limitHeightsByMedialDistance();
  bool   checkVectorForNode(vec3_t v, vtkIdType id_node);
  vec3_t snapToShell(CadInterface *cad, vtkIdType id_node);
  void   snapAllVectorsToShell(vtkUnstructuredGrid* shell_grid);
  void   limitSizeAndAngleErrors();
  void   smoothShellHeights();
  double maxAllowedHeightForNode(vtkIdType id_node, double h_lo, double h_hi);
  bool   swapRequired(const stencil_t &stencil, CadInterface *cad, double threshold_angle);
  void   swapEdgesToMatchShell(vtkUnstructuredGrid *shell_grid, double threshold_angle);


public: // methods

  BoundaryLayerOperation();
  ~BoundaryLayerOperation();

  QSet<int> getLayerAdjacentBoundaryCodes();
  bool usePolyhedralBoundaryLayer() const { return m_PolyhedralBoundaryLayer; }
  bool triangulateFarfield() const { return m_TriangulateFarfield; }
  bool mergeTopLayer() const { return m_MergeTopLayer; }
  void setForcePrimalLayer(bool on) { m_ForcePrimalLayer = on; }



};

#endif // BOUNDARYLAYEROPERATION_H
