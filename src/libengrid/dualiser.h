// ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// +                                                                      +
// + This file is part of enGrid.                                         +
// +                                                                      +
// + Copyright 2008-2026 enGits GmbH                                      +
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
#ifndef dualiser_H
#define dualiser_H

class Dualiser;

#include "egvtkobject.h"
#include "facemesh.h"
#include "meshpartition.h"

#include <QHash>
#include <QVector>
#include <vector>
#include <iostream>

/**
 * One-go dualiser of a prism/tet (or any polyhedral) primal mesh into a face-based polyhedral mesh.
 *
 * Every primal node becomes one dual cell (or several at split nodes, see below). The dual is the
 * "centroid dual" of the DrNUM mesh converter: the dual face of a primal edge {a, b} is the ring of the
 * centroids of the cells around the edge; for a boundary edge the ring is an open chain closed by the
 * centroids of the two boundary faces at its ends. A boundary node gets a cap polygon from the centroids
 * of its boundary faces. Feature edges (dihedral angle above the feature angle, or a change of the
 * boundary code) split the cap the way the converter does: at two feature breaks two arcs joined by the
 * feature-edge midpoints, at three or more one polygon per sector with the node itself as hub. Where the
 * feature line bends at the node (a circular rim, a polygon corner below the feature angle) two breaks get
 * the hub as well, and the split surface above the node is hinged at every level: the chord between the two
 * midpoints would leave the triangle (midpoint, node, midpoint) out of the caps of both patches.
 *
 * Split of the prism columns at feature edges: the quads extruded from a wall feature edge (by the angle
 * or by a change of the boundary code, the same edges that split the cap) through the prism layer form an
 * internal "split surface". Around every node the cells are partitioned into sectors
 * by the split faces; each sector becomes its own dual cell, and the split faces act like a two-sided
 * boundary: their centroids close the dual faces of the edges they cut, and the sector's cap on the split
 * surface is built like a boundary cap (with the same feature rules). A split face between two cells of
 * the same sector (the layer top, where the tets join both sides) only inserts its centroid into the dual
 * faces it crosses, so the split closes seamlessly through the layer top.
 *
 * The result never enters the VTK grid; it is a FaceMesh (points, faces, owner, neighbour, boundary code)
 * that the FoamWriter writes as an OpenFOAM polyMesh. validate() checks the invariants a downstream solver
 * relies on and prints a report.
 */
class Dualiser : public EgVtkObject, public FaceMesh
{

private: // types

  struct pface_t {           // 24 bytes; centroid and normal are computed on demand (faceCentre, faceNormal)
    int           cell1, cell2;  ///< volume cell indices (cell2 = -1 for a boundary face)
    int           bc;            ///< boundary code (0 = interior)
    int           first_node;    ///< index into m_PFaceNodes
    unsigned char num_nodes;
    unsigned char split_kind;    ///< 0 = not part of the split surface, 1 = quad of a prism column, 2 = layer-top face at a column top, 3 = face between cells of different sides above a column top
    int           point;         ///< dual point of this face (boundary and split faces only, -1 otherwise)
    bool split() const { return split_kind != 0; }
  };

  struct dface_t {
    QVector<int> nodes;
    int owner, neighbour, bc;
    int edge;              ///< primal edge index (-1 for a cap)
  };

  struct ring_t {
    QVector<int> cells;      ///< volume cell indices around the edge, in order
    QVector<int> faces;      ///< closed: faces[i] between cells[i] and cells[i+1 mod k]; open: faces[i] before cells[i], faces.last() after cells.last()
    bool closed;
  };

private: // attributes

  vtkUnstructuredGrid *m_Grid;
  double               m_FeatureAngle;    ///< degrees
  bool                 m_SplitColumns;
  bool                 m_SplitConcave;    ///< split concave dual polygons into convex pieces (experimental, off by default)
  long                 m_NumResidualFaces = 0;
  vtkIdType            m_DebugNode = -1;  ///< ENGRID_DUAL_DEBUG_NODE: the primal node whose dual cells are dumped
  QSet<vtkIdType>      m_TopNodes;        ///< the nodes where the split columns end (findSplitSurface); with the nodes of the column quads and fans the only nodes with more than one sector
  int                  m_TopSplit;        ///< how the column split ends at the layer top: 0 = automatic (2 when the layer has steps, cell_layer_step, else 1), 1 = layer-top faces join S (the top node gets a cell in the tets), 2 = the split continues into the tets (faces between tets on different sides of the column's split planes)
  bool                 m_Verbose;
  std::ostream        *m_Detail;         ///< where the listings go (the cells and faces concerned, the debug dumps); the summary lines go to cout

  // primal cells and faces
  std::vector<vtkIdType>   m_Cells;           ///< volume cell index -> VTK cell id
  std::vector<int>         m_CellIndex;       ///< VTK cell id -> volume cell index (-1 for surface cells)
  std::vector<vec3_t>      m_NodeX;           ///< primal node coordinates
  std::vector<int>         m_N2COffset;       ///< node -> volume cell indices (CSR)
  std::vector<int>         m_N2C;
  std::vector<vec3_t>      m_CellCentre;      ///< moved into m_Points (block A) once the split surface is known
  std::vector<pface_t>     m_PFaces;
  std::vector<vtkIdType>   m_PFaceNodes;
  std::vector<int>         m_CellFaceOffset;  ///< volume cell index -> first entry in m_CellFace
  std::vector<int>         m_CellFace;        ///< (cell, i_face) -> primal face index

  // primal edges (a < b), CSR by a with the b sorted
  std::vector<int>         m_EdgeOffset;
  std::vector<vtkIdType>   m_EdgeNode2;

  // sectors: dual cell = m_DualCellOffset[node] + sector
  std::vector<int>                          m_DualCellOffset;
  QHash<vtkIdType, QHash<int, int> >    m_Sector;   ///< only for split nodes: node -> (volume cell index -> sector)

  // dual mesh
  std::vector<vec3_t>      m_Points;
  // dual faces during construction: flat node list with offsets, owner / neighbour / code / primal edge per face
  std::vector<int>         m_DNodes;
  std::vector<int>         m_DOffset;
  std::vector<int>         m_DOwner, m_DNeighbour, m_DBc, m_DEdge;
  std::vector<int>         m_FaceOffset;      ///< after finalise(): CSR faces
  std::vector<int>         m_FaceNodes;
  std::vector<int>         m_Owner;
  std::vector<int>         m_Neighbour;
  std::vector<int>         m_Bc;
  std::vector<int>         m_FaceEdge;        ///< primal edge of each dual face (-1: cap)
  QVector<int>         m_BCs;
  QHash<int, int>      m_EdgeMidPoint;    ///< edge index -> dual point (feature/crease edges)
  QHash<vtkIdType,int> m_NodePoint;       ///< primal node -> dual point (hub of a corner cap)
  int                  m_NumDualCells;
  std::vector<vtkIdType> m_CellNode;     ///< dual cell -> its primal node (after a merge: the group's lowest cell's)
  std::vector<int>       m_CellSector;   ///< dual cell -> its sector of that node

  // the prism columns of the layer (buildColumns) and the merge of thin layer cells along them (2026-11-04)
  std::vector<int>       m_NodeLevel;    ///< primal node -> level above the wall (0 = a wall node of the layer, -1 = not a layer node)
  std::vector<vtkIdType> m_NodeBase;     ///< primal node -> the wall node of its column (-1 = not a layer node)
  int                    m_NumColumns = 0;
  int                    m_MaxLevel = -1;
  double                 m_MergeThin = 0;        ///< setMergeThin: a layer cell thinner than this fraction of its thickest lateral neighbour at the same level is merged with the cells above it in its column until the group is not (0 = off)
  bool                   m_MergeByVolume = false; ///< the measure of "thin": the thickness, volume / largest face (false, default) or the volume (true; FinTest: regular cells scatter to 0.15 of their largest lateral neighbour's volume -- valence, rim columns -- while their thickness never falls below 0.63)
  double                 m_MergeTop = 0;         ///< setMergeTop: the last pure layer cell of a column whose largest neighbour above it holds more than this ratio of its volume is merged with the cells below it until the ratio holds (0 = off)
  bool                   m_UnsplitOpen = true;   ///< setUnsplitOpenSectors: a split node one of whose sector cells comes out open or without positive volume gets its sectors joined into one cell (the unsplit fallback; TP1078 2026-11-04: two column tops at a step, sector volumes -2e-12)
  int                    m_NumUnsplitNodes = 0;
  int                    m_NumMergedCells = 0;
  int                    m_NumMergeGroups = 0;

  struct layer_info_t {    // analyseLayerCells, on the construction arrays
    std::vector<double> volume, max_face_area, face_area;
    std::vector<int>    level;           ///< per dual cell: the level of its node (-1: not a layer node)
    std::vector<char>   is_layer;        ///< the dual cell holds a part of a prism or a pyramid (not a tet cell above the layer)
    std::vector<char>   is_pure;         ///< a layer cell without a tet part (an unsplit column top holds the last half prism and the tets above it: neither a candidate nor a reference)
    std::vector<double> thickness;       ///< volume / largest face
    std::vector<double> ref_thickness;   ///< the largest thickness among the pure lateral neighbours at the same level (0: none)
    std::vector<double> ref_volume;      ///< the largest volume among them (0: none)
    std::vector<int>    num_lateral;
    std::vector<int>    up;              ///< the layer cell above it in its column, across the largest vertical face (-1: none)
    std::vector<int>    down;            ///< the inverse of up (-1: none)
    std::vector<double> above_volume;    ///< the largest volume among the cells across its faces which are not pure layer cells (the tets or the mixed top cell above a column's last pure cell; 0: none)
    std::vector<int>    c2f_offset, c2f; ///< dual cell -> construction faces
  };

  // statistics
  int m_NumSplitFaces, m_NumSplitNodes, m_NumFeatureEdges, m_NumCapsSingleBreak, m_NumOpenFans, m_NumConcaveSplit;
  /// A rim bends at a node when the sine of the angle between its two wall edges there exceeds this. Used for the hub of a
  /// two-break cap (buildCaps) and for the hinge of the column above the node (crease): the two must agree. It is as small
  /// as it is because validate() compares the caps of a planar patch with the patch to 1e-9.
  double                  m_BentRimSine = 1e-6;
  mutable QSet<vtkIdType> m_HingedColumns;   ///< wall nodes of the columns crease() has hinged over a bent rim (for the report)

private: // methods

  std::ostream& detail() { return *m_Detail; }

  void buildCellsAndFaces();
  void buildEdges();
  int  edgeIndex(vtkIdType a, vtkIdType b) const;
  void findSplitSurface();
  void buildSectors();
  int  sector(vtkIdType id_node, int i_cell) const;
  int  dualCell(vtkIdType id_node, int i_cell) const { return m_DualCellOffset[id_node] + sector(id_node, i_cell); }

  void facesOfEdgeInCell(int i_cell, vtkIdType a, vtkIdType b, int &f1, int &f2) const;
  int  otherCell(int i_face, int i_cell) const;
  void edgeRing(vtkIdType a, vtkIdType b, ring_t &ring);
  bool faceContainsNode(int i_face, vtkIdType id_node) const;
  bool cellHasEdge(int i_cell, vtkIdType a, vtkIdType b) const;
  vec3_t faceCentre(int i_face) const;
  vec3_t faceNormal(int i_face) const;   ///< area vector, outward of cell1
  void buildNodeToCell();
  bool crease(int f1, int f2, vtkIdType a, vtkIdType b) const;
  int  edgeMidPoint(vtkIdType a, vtkIdType b);
  int  nodePoint(vtkIdType id_node);

  void buildEdgeFaces();
  void buildCaps();
  void addFace(QVector<int> nodes, int owner, int neighbour, int bc, vec3_t ref, int edge = -1, bool oriented = false);
  double tetQuality(int i_cell) const;
  vec3_t polygonNormal(const QVector<int> &nodes) const;
  vec3_t polygonCentre(const QVector<int> &nodes) const;
  int  numDFaces() const { return int(m_DOwner.size()); }
  void splitConcavePolygons();
  bool isConvexPolygon(const QVector<int> &nodes, int &reflex) const;
  void buildColumns();
  void cellGeometry(std::vector<double> &volume, std::vector<double> &max_face_area, std::vector<double> &face_area, std::vector<vec3_t> *area_sum = NULL, std::vector<double> *area_abs = NULL) const;
  void applyMerge(const std::vector<int> &rep, int &num_dropped, int &num_turned);   ///< cells with rep[c] != c are joined into rep[c] (construction arrays relabelled, faces between members removed, owner < neighbour kept, cells renumbered)
  void mergeDegenerateSectors();
  void analyseLayerCells(layer_info_t &info) const;
  void writeCellTable(const QString &path, const layer_info_t &info) const;
  void mergeThinLayerCells();
  void finalise();

public: // methods

  Dualiser(vtkUnstructuredGrid *grid, double feature_angle = 30.0, bool split_columns = true);

  void setVerbose(bool v) { m_Verbose = v; }
  /// the listings (open cells, cells with a non-positive volume, faces with a non-positive sub-tet, the debug dumps) go to this
  /// stream instead of cout; the summary lines stay on cout
  void setDetailStream(std::ostream &s) { m_Detail = &s; }
  void setSplitConcave(bool s) { m_SplitConcave = s; }
  void setTopSplit(int t) { m_TopSplit = t; }
  /// merge of thin layer cells along their columns: a layer cell thinner (volume / largest face) than f times the thickest
  /// of its lateral neighbours at the same level is merged with the cells above it in its column until the group is not;
  /// 0 = off (FinTest knife edge 2026-11-04: the sector cells of a knife column are 3-5 x thinner than their lateral
  /// neighbours at every level, strips between two spokes of the fan, pinched on the split quad)
  void setMergeThin(double f) { m_MergeThin = f; }
  void setMergeByVolume(bool v) { m_MergeByVolume = v; }
  /// the last pure layer cell of a column is merged downward while its largest neighbour above (a tet cell, or the mixed cell of an
  /// unsplit column top) holds more than r times its volume; 0 = off (FinTest: the knife column tops meet the tets at 2.7 x median,
  /// p90 5.5, up to 90; regular tops 2.3 x median, p90 4.5, up to 11; the DrNUM seed of floor30b was a 17 x pair)
  void setMergeTop(double r) { m_MergeTop = r; }
  /// the unsplit fallback (default on): a split node one of whose sector cells is open or has no positive volume keeps one cell for all its sectors
  void setUnsplitOpenSectors(bool u) { m_UnsplitOpen = u; }
  int  numUnsplitNodes() const { return m_NumUnsplitNodes; }
  int  numMergedCells() const { return m_NumMergedCells; }

  /// build the dual; throws on a primal defect (open volume mesh)
  void operate();

  /// check the invariants (closure, volumes, patches); the report goes to cout, the listings to the detail stream; returns true if none is violated
  bool validate(double volume_tolerance = 1e-3);
  /// after validate(): the faces whose sub-tet from the cell centroid is non-positive -- the crease residual, a quality number, not a failure
  long numResidualFaces() const { return m_NumResidualFaces; }

  // FaceMesh
  virtual int    totalNumNodes() const       { return int(m_Points.size()); }
  virtual vec3_t nodeVector(int i) const     { return m_Points[i]; }
  virtual int    numFaces() const            { return int(m_Owner.size()); }
  virtual int    numNodes(int i) const       { return m_FaceOffset[i+1] - m_FaceOffset[i]; }
  virtual int    nodeIndex(int i, int j) const { return m_FaceNodes[m_FaceOffset[i] + j]; }
  virtual int    owner(int i) const          { return m_Owner[i]; }
  virtual int    neighbour(int i) const      { return m_Neighbour[i]; }
  virtual int    boundaryCode(int i) const   { return m_Bc[i]; }
  virtual int    numBCs() const              { return m_BCs.size(); }
  virtual int    numCells() const            { return m_NumDualCells; }

  int numSplitFaces() const   { return m_NumSplitFaces; }
  int numSplitNodes() const   { return m_NumSplitNodes; }
  int numFeatureEdges() const { return m_NumFeatureEdges; }

};

#endif
