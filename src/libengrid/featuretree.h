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

#ifndef FEATURETREE_H
#define FEATURETREE_H

#include "egvtkobject.h"
#include "meshpartition.h"

#include <QVector>
#include <QHash>
#include <QSet>
#include <QPair>
#include <QSharedPointer>

class FeatureTreeGeometry;   // holds the CGAL trees; defined in featuretree.cpp

/**
 * The named geometric entities of the BACKGROUND surface.
 *
 * The mesher knows the geometry as triangles plus one boundary code per triangle and has
 * no notion of "which line am I on". This class supplies exactly that: the background
 * surface is decomposed once into
 *
 *   - corner VERTICES: nodes of the feature edge graph with a valence other than two,
 *     nodes where the graph turns by more than the corner angle, and cone points found
 *     by the angle deficit (a nose apex has no feature edge at all);
 *   - feature LINES: the connected chains of feature edges between two corner vertices;
 *   - (stage 2) FACES: the connected regions of triangles bounded by feature lines.
 *
 * Every entity has an id which is stable for the lifetime of the tree; 0 means "no
 * entity". Ids are handed out vertices first, then lines, then faces, so that adding
 * faces in stage 2 does not renumber anything that exists today.
 *
 * The tree is built ONCE, on the background grid, at GuiMainWindow::storeCadInterfaces().
 * It is never rebuilt from the working mesh. A node of the working mesh carries a
 * reference into the tree in the point array "node_feature_entity"; that reference is a
 * HINT which every consumer re-validates geometrically before trusting it (see
 */
class FeatureTree : public EgVtkObject
{

public: // data types

  typedef QPair<vtkIdType,vtkIdType> feature_edge_t;   ///< a feature edge, node ids sorted

  enum EntityType { NoEntity = 0, VertexEntity = 1, LineEntity = 2, FaceEntity = 3 };


private: // data types

  struct Vertex
  {
    vec3_t             x;             ///< position on the background geometry
    vtkIdType          bg_node;       ///< background node it was found on
    QVector<vtkIdType> merged_nodes;  ///< background nodes merged into it by the resolution collapse
    QVector<int>       lines;         ///< entity ids of the lines which end here
    QSet<int>          bcs;           ///< boundary codes meeting here
    double             h;             ///< local target edge length
    bool               from_deficit;  ///< found by the angle deficit, not by the graph
  };

  struct Line
  {
    QVector<vtkIdType> bg_nodes;      ///< the background node chain, in order
    int                vertex1;       ///< entity id of the first end vertex (0: closed loop)
    int                vertex2;       ///< entity id of the last end vertex  (0: closed loop)
    QPair<int,int>     bcs;           ///< the boundary codes this line separates;
                                      ///< (bc,bc) if found by the dihedral angle inside one patch,
                                      ///< (bc,-1) if it is the rim of an open surface
    double             length;        ///< arc length
    double             h;             ///< smallest target edge length along the line
    bool               dropped;       ///< removed by the resolution collapse
  };


private: // attributes

  vtkUnstructuredGrid              *m_BGrid;        ///< own copy of the background grid
  MeshPartition                     m_BPart;        ///< partition of the background grid
  QSharedPointer<FeatureTreeGeometry> m_Geom;       ///< the CGAL trees

  QVector<Vertex>                   m_Vertices;
  QVector<Line>                     m_Lines;
  QVector<int>                      m_BgNode2Entity; ///< background node -> entity id (0: none)

  QVector<QVector<vtkIdType> >      m_Adj;           ///< feature edge graph of the background grid
  QHash<feature_edge_t, QPair<int,int> > m_EdgeBcs;  ///< boundary codes of each feature edge
  QVector<feature_edge_t>           m_Edges;      ///< all feature edges (id1 < id2)
  QVector<bool>                     m_IsCorner;      ///< background node is a corner vertex
  QVector<double>                   m_H;             ///< target edge length at a background node

  double m_FeatureAngle;        ///< dihedral angle above which an edge is a feature edge
  double m_CornerAngle;         ///< deviation from straight above which a line is split
  double m_CornerAngleDeficit;  ///< 2*pi minus the incident angles, above which a node is a cone point
  double m_CollapseFraction;    ///< entities closer than this times the local mesh size are merged
  int    m_Generation;          ///< incremented on every build; invalidates every stored reference


private: // methods

  void build();   ///< the whole construction on m_BGrid; run again by rebuild()
  void detectFeatureEdges();
  void findCornerNodes();
  void buildLines();
  void checkAmbiguousVertexPairs();
  void computeLocalMeshSize();
  void buildGeometry();
  void buildBackgroundMap();

  int  addVertex(vtkIdType id_bg_node, bool from_deficit);
  double angleDeficit(vtkIdType id_node);
  double localMeshSize(vtkIdType id_node) { return m_H[id_node]; }


public: // methods

  FeatureTree(vtkUnstructuredGrid *bgrid);
  virtual ~FeatureTree();

  /// name of the point array which carries the entity reference of a node
  static const char* entityArrayName() { return "node_feature_entity"; }

  int        generation()  const { return m_Generation; }
  double     featureAngle() const { return m_FeatureAngle; }   ///< the dihedral angle above which an edge is a feature edge (radians): the case's, GuiMainWindow::featureAngle()
  void       rebuild();                                        ///< build again from the same background grid (the case's feature angle changed); every stored reference is invalid afterwards
  vtkUnstructuredGrid* backgroundGrid() { return m_BGrid; }    ///< the geometry the tree was built on
  int        numVertices() const { return m_Vertices.size(); }
  int        numLines()    const { return m_Lines.size(); }
  int        numEntities() const { return m_Vertices.size() + m_Lines.size(); }
  int        vertexId(int i) const { return 1 + i; }
  int        lineId(int i)   const { return 1 + m_Vertices.size() + i; }
  EntityType entityType(int id_entity) const;

  QPair<int,int> lineBcs(int id_entity) const;
  double         lineLength(int id_entity) const;
  double         entityMeshSize(int id_entity) const;
  bool           isEndVertexOf(int id_vertex, int id_line) const;

  /// the line a mesh edge joining these two corner vertices runs along, identified by
  /// topology alone; 0 if there is none or if the pair is joined by more than one line
  int            directLineBetweenVertices(int id_vertex1, int id_vertex2) const;
  vec3_t         vertexPosition(int id_entity) const;
  QSet<int>      entityBcs(int id_entity) const;

  /// closest point of the entity -- for a vertex this is the vertex itself
  vec3_t snapToEntity(int id_entity, vec3_t x) const;

  /// distance of x from the entity
  double distanceToEntity(int id_entity, vec3_t x) const;

  /// the entity closest to x; returns 0 and dist = EG_LARGE_REAL if there is none
  int    nearestEntity(vec3_t x, double &dist) const;

  /**
   * A mesh edge runs along a feature line when its two nodes are on the same line, or one is a vertex where the
   * other's line ends, or both are vertices joined by a line of a single edge (the stored references, not validated).
   * The one definition of a feature edge for the mesher and the layer.
   */
  bool edgeAlongLine(vtkUnstructuredGrid *grid, vtkIdType id_node1, vtkIdType id_node2) const;

  /**
   * The same, but a chord does not count: a mesh edge whose two nodes are on the line while a third node of the
   * mesh, adjacent to one of them, lies between them along the line (the Blender export of ConcaveConvex has 16
   * sliver triangles with all three nodes on the pipe-foot circle; their chords pinned 20 junction nodes, 2026-10-22).
   * @param part the partition of grid (its node neighbours)
   */
  bool edgeAlongLine(vtkUnstructuredGrid *grid, vtkIdType id_node1, vtkIdType id_node2, MeshPartition &part) const;   // part is not const: its neighbour tables are built on demand

  /// arc length along the line at the point of the line closest to x (0 at its first vertex)
  double lineParameter(int id_entity, vec3_t x) const;
  bool   lineClosed(int id_entity) const;   ///< the line is a closed loop (no end vertices)

  /**
   * Nodes without an entity adopt the nearest one within tol_fraction of their local mesh size -- for the lines a
   * smaller feature angle adds after the mesh exists; imprintGeometric() adopts at feature-typed nodes only, and
   * those types were made with the old angle. Tight on purpose: a node smoothed across a crease is not recovered.
   */
  void adoptEntitiesNearLines(vtkUnstructuredGrid *grid, double tol_fraction);

  /// read the entity reference of a node without validating it
  static int  nodeEntity(vtkUnstructuredGrid *grid, vtkIdType id_node);
  static void setNodeEntity(vtkUnstructuredGrid *grid, vtkIdType id_node, int id_entity);

  /**
   * The entity of a node, validated and if necessary repaired.
   *
   * The stored reference is accepted if the node is within tol of the entity. Otherwise
   * the nearest entity within tol is adopted and written back. If there is none the
   * reference is cleared and 0 is returned -- the caller must then leave the node alone
   * rather than snap it to something far away.
   *
   * @param tol always a fraction of the LOCAL mesh size, never an absolute distance
   */
  int  validateNodeEntity(vtkUnstructuredGrid *grid, vtkIdType id_node, vec3_t x, double tol);
  int  validateNodeEntity(vtkUnstructuredGrid *grid, vtkIdType id_node, double tol);
  int  adoptNodeEntity(vtkUnstructuredGrid *grid, vtkIdType id_node, vec3_t x, double tol);

  /// assign the entity of every node; grid must be the background grid itself
  void imprintExact(vtkUnstructuredGrid *grid);

  /// assign the entity of every node by geometric lookup (after loading a case)
  void imprintGeometric(vtkUnstructuredGrid *grid, double tol_fraction = 0.5);

  /// set node_type from the entities; never downgrades a fixed vertex

  void writeEntities(QString file_name);   ///< debug output: one VTK polydata per entity type

};

#endif // FEATURETREE_H
