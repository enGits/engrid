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
#ifndef SHELLLAYER_H
#define SHELLLAYER_H

#include "boundarylayeroperation.h"
#include "vdboffsetsurface.h"

#include <QSet>
#include <QString>
#include <QStringList>

/**
 * @brief One thick prism layer between the wall and a level-set offset shell.
 *
 * The outer boundary of the layer is the offset shell of the wall patches (VdbOffsetSurface, with exactly the
 * parameters of the offset surface dialog). The extrusion directions are the layer vectors of
 * BoundaryLayerOperation (faces grouped by direction, knife-edge bisectors, vector relaxation). Every wall node
 * shoots a ray along its direction; the first hit on the shell is the top of its column. The outer surface has
 * the connectivity of the wall, so a shell edge cannot cut the geometry without a prism being inverted or twisted.
 *
 * A ray without a usable hit (none within rayLimit x the height, or the wall first) takes the nearest point of the
 * shell. The outer surface is then smoothed on the shell, around the columns and prisms which fail the check and
 * topRings rings of neighbours: Laplacian sweeps on the columns (top - wall) with the stencil of the wall (a node on
 * a feature edge moves along the edge only, a corner stays put), every node put back onto the shell after its move,
 * every move judged by the prisms it makes (a face pyramid below topPyramidMin calls a search on the shell instead).
 * Columns through the wall, inverted or twisted prisms and a top crossing itself (validity) stop the operation with an error unless
 * keepFailed is set; area ratio, face angle and top triangle angle out of bounds (quality) are reported. The nodes of both are written
 * to a file with their columns and causes.
 *
 * The layer is one prism high; it is divided later.
 */
class ShellLayer : public BoundaryLayerOperation
{

public: // data types

  struct Parameters
  {
    VdbOffsetSurface::Parameters shell;                        ///< the offset shell, as in the offset surface dialog
    QString heightArray  = "node_meshdensity_desired";        ///< point field of a variable offset
    //
    // the two settings of the smoothing (Oliver 2026-10-21, after the comparison of eight smoother states on two cases:
    // "the Laplace wins with two parameters: number of rings and number of sweeps")
    //
    int     topSmooth    = 50;                                 ///< Laplacian sweeps per pass on the columns of the outer surface, every node put back onto the shell by the nearest point
    int     topRings     = 3;                                  ///< rings of neighbours around a failing node which are smoothed with it: the reach of the smoothing, and the only thing which contains the drift of a Laplacian (sweeps on all nodes lean the whole lid of ConcaveConvexKnife 40 degrees away from the pipe, 2026-10-20)
    //
    // expert settings: the measured values are the defaults, the dialogs show them behind "expert settings"
    //
    int     topPasses    = 10;                                 ///< passes of check and smoothing around failing prisms (a failure which stays widens its region by a ring per pass)
    double  topPyramidMin = 0.05;                              ///< the sweeps judge every move by the prisms it makes: a node whose Laplacian position leaves a prism with a face pyramid below this fraction of its volume (1/6 = a right prism; checkMesh's measure) is placed instead by a search on the shell -- validity up to this cap first, then a top triangle up to topMinAngle, then the least distance from the Laplacian position; 0 = the plain Laplacian
    double  topMinAngle  = 20.0;                               ///< smallest acceptable angle of a top triangle (degrees): below it the prism's shape is reported and its node smoothed
    double  topKnifeAngle = 5.0;                               ///< the plateau of the knife weight in the smoothing (degrees): a knife neighbour's column counts in full from this angle above the node's faces and with the sine of its margin below it (15 flips the lip of ConcaveConvex, 2026-10-19)
    int     vectorRelax  = 10;                                 ///< relaxations of all layer vectors
    double  vectorMargin = 30.0;                               ///< a node whose vector keeps less than this angle to its faces starts the relaxation from its max-min column (degrees); the relaxation itself is held only at zero, no vector may dip into a face
    double  vectorFloor  = 0.0;                                ///< the angle (degrees) a vector keeps to its faces through the relaxation and the optimiser, where its start vector had it: 0 = today's floor (not into a face). FinTest 2026-11-03: the face nodes at the knife apex were relaxed to 7 deg from their own face, parallel to the apex column 0.0001 away, and the apex column's dual cells were 4e-5 thick for a layer step of 0.002
    double  vectorKnifeAngle = 15.0;                           ///< the plateau of the knife weight in the vector relaxation (degrees): the 22 degree bisectors at the lip of ConcaveConvex must count in full, 0.74 or 0.97 cost the division 2 face tets (2026-10-16)
    double  splitMargin  = 30.0;                               ///< a node where no single column keeps this angle to all its faces is marked for splitting (degrees; reported in the margin file -- the saddle nodes the collapsed column will need)
    double  rayLimit     = 5.0;                                ///< a ray farther than this factor of the local height from the shell takes the nearest point of the shell
    double  gapFraction  = 0.5;                                ///< > 0: in a gap the height is at most this fraction of the way to the medial surface (the shell is rebuilt with the capped heights); 0 = off. Without it the layer folds in the 11 degree wedge of ConcaveConvex
    double  gapMeetingAngle = 60.0;                            ///< the cap applies where the wall met is within this angle of facing the column (degrees)
    double  maxAreaRatio = 3.0;                                ///< top/bottom area of a prism within [1/r, r]: reported, and out of bounds the prism's nodes are smoothed
    double  maxAngle     = 45.0;                               ///< largest angle between top and bottom face (degrees): reported only -- it is out of bounds along every convex edge, as a trigger it spread the smoothing over most of the wall
    double  minHeightRatio = 0.05;                             ///< a prism whose top lies closer to the plane of its base than this fraction of its longest base edge is thin (a sliver): reported with the quality
    bool    keepFailed   = false;                              ///< build the layer even if columns or prisms are invalid
    bool    typesOnly    = false;                              ///< stop after the node classification and the margin file: the layer is not built (batch --node-types)
    QString marginFile   = "shell_layer_margins.vtp";          ///< the wall with the margin of every column and the marks for splitting
    QString failedFile   = "shell_layer_failed.vtp";           ///< failing nodes (points, direction, cause)
    QString topName      = "layer_top";                        ///< patch of the outer surface of the layer
    QString shellName    = "";                                 ///< if set, the shell is added as a patch of this name
  };


private: // attributes

  QSet<int>  m_LayerCodes;
  Parameters m_Params;
  QString    m_Report;
  int        m_NumFailedColumns;
  int        m_NumFailedPrisms;
  int        m_NumTopCrossings;   ///< edges of the top through its own faces after the smoothing
  int        m_NumSplitNodes;     ///< wall nodes where no single column keeps the split margin to all faces
  QSet<QPair<vtkIdType,vtkIdType> > m_FeatureEdges;   ///< the mesh edges which run along a feature line of the tree (node ids sorted)
  std::vector<std::vector<vec3_t> > m_FaceNormals;    ///< per grid node: the unit normals of its layer faces, fluid side (set by prepareBoundaryLayerVectors)
  QVector<vec3_t> m_BestColumn;                        ///< per grid node: the max-min column (zero where the node has no layer face)
  QVector<double> m_MarginFloor;                       ///< per grid node: the smallest v.n the relaxation may leave (sine of the floor angle; 2 = unconstrained)
  QVector<bool>   m_FloorBlended;                      ///< per grid node: blended toward the max-min column at least once
  double          m_FluidSide;                         ///< +1 when the wall's face normals point into the fluid, -1 when they point out of it (set by prepareBoundaryLayerVectors)
  int    m_NumStartFromBest;                           ///< nodes which started the relaxation from the max-min column
  long   m_NumFloorBlends;                             ///< blends toward the max-min column over all relaxation passes
  int    m_NumFloorNodes;                              ///< nodes blended at least once
  double m_MaxFloorBlend;                              ///< the largest blend fraction
  //
  // The termination against a patch without a layer (2026-11-03): a layer node which also belongs to faces of
  // such a patch keeps its column in the plane of those faces (one plane) or on their line (two), so that the
  // layer ends on the patch and TerminateShellLayer can close it there.
  //
  std::vector<std::vector<vec3_t> > m_ConstraintNormals;   ///< per grid node: the unit normals of the planes of the unlayered faces at the node (empty: free)
  int    m_NumPlaneNodes;                                   ///< layer nodes held in one plane
  int    m_NumLineNodes;                                    ///< layer nodes held on the line of two planes
  double m_MaxConstraintTurn;                               ///< the largest angle (degrees) by which a start vector was turned into its plane


protected: // methods

  virtual void operate();

  /**
   * The node types from the feature tree (Oliver 2026-10-16: one feature angle, one place): a node on a vertex of
   * the tree is a corner, a node on a line is an edge node, every other node is normal; the entity reference of
   * a node is validated against the tree before it is trusted. A mesh edge is a feature edge when both its nodes
   * lie on the same line, or one is a vertex where the other's line ends, or both are vertices joined by a line of
   * one edge. The classical count of steep dihedral angles on the working mesh is not used: it typed the fin
   * tips of ConcaveConvexKnife (feature line turning 97.6 degrees) as edge nodes, made two corners out of one
   * badly shaped triangle on the pipe, and missed four junctions at the pipe-lid intersection (S1 mesh).
   */
  virtual void computeNodeTypes();

  /**
   * The vectors the relaxation starts from, and its one constraint (Oliver 2026-10-16: maximise the minimal scalar
   * product of the vector with the face normals, zero allowed, never negative). The classical start vectors are
   * within 2 degrees of the max-min column at 99 percent of the nodes of ConcaveConvexKnife; a node which keeps
   * less than vectorMargin starts from the max-min column instead when that is lexicographically better (the
   * knife-corner rule dipped 0.41 degrees into a face at a fin tip with 0.68 reachable; the saddle takes its
   * bisector). After every relaxation pass a node whose vector dips into a face is blended toward its max-min
   * column by the smallest fraction which lifts it to zero. A positive floor was measured and rejected the same
   * day (see prepareBoundaryLayerVectors): the relaxation's job is the compatibility of neighbouring columns,
   * and holding a node at 30 degrees beside a column which keeps 21 or 0 inverted the prisms between them.
   */
  virtual void prepareBoundaryLayerVectors();
  virtual void constrainBoundaryLayerVectors();
  virtual double neighbourWeight(vtkIdType id_node, vtkIdType id_snap);
  /// the weight of a knife neighbour's column in an average at id_node: its margin to the node's faces over sin(full_angle), clamped to [0, 1]; 1 for any other pair
  double knifeWeight(vtkIdType id_node, vtkIdType id_snap, double full_angle);
  vec3_t constrainVector(vtkIdType id_node, vec3_t v) const;                           ///< v projected into the node's plane or onto its line, unit length (zero when nothing is left)
  vec3_t constrainPoint(vtkIdType id_node, const vec3_t &x0, const vec3_t &x) const;   ///< x projected onto the node's plane(s) through x0


public: // methods

  ShellLayer();

  void setBoundaryCodes(const QSet<int> &bcs)   { m_LayerCodes = bcs; }
  void setParameters(const Parameters &params)  { m_Params = params; }

  QString getReport() const           { return m_Report; }
  int     getNumFailedColumns() const { return m_NumFailedColumns; }
  int     getNumFailedPrisms() const  { return m_NumFailedPrisms; }
  int     getNumTopCrossings() const  { return m_NumTopCrossings; }
  int     getNumSplitNodes() const    { return m_NumSplitNodes; }

  /// `engrid --shell-layer CASE.egc [options]`: returns the exit code
  static int     runCommandLine(const QStringList &args);
  static QString usageText();

};

#endif // SHELLLAYER_H
