// ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// +  (GPL header as in every other file -- omitted here for brevity)     +
// ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

#include "featuretree.h"
#include "guimainwindow.h"
#include "edgelengthsourcemanager.h"
#include "pointfinder.h"
#include "geometrytools.h"

#include <CGAL/Simple_cartesian.h>
#include <CGAL/AABB_tree.h>
#include <CGAL/AABB_traits_3.h>
#include <CGAL/AABB_segment_primitive_3.h>
#include <CGAL/exceptions.h>

#include <vector>
#include <algorithm>

/**
 * The CGAL side of the feature tree. It is hidden here so that featuretree.h can be
 * included by the smoother, the surface operations and the boundary layer without
 * pulling the AABB headers into all of them.
 */
class FeatureTreeGeometry
{
public:

  typedef CGAL::Simple_cartesian<double>                   K;
  typedef K::Point_3                                       Point;
  typedef K::Segment_3                                     Segment;
  typedef std::vector<Segment>::iterator                   SegmentIterator;
  typedef CGAL::AABB_segment_primitive_3<K, SegmentIterator> SegmentPrimitive;
  typedef CGAL::AABB_traits_3<K, SegmentPrimitive>           SegmentTraits;
  typedef CGAL::AABB_tree<SegmentTraits>                   SegmentTree;

  /**
   * One line's own segments and its own tree.
   *
   * The AABB primitives are ITERATORS into "segments", so that vector must not be
   * reallocated, copied or moved once the tree has been built. That is why this lives
   * behind a shared pointer and not directly inside a QVector.
   */
  struct LineGeometry
  {
    std::vector<Segment>        segments;
    QSharedPointer<SegmentTree> tree;
  };

  std::vector<Segment>                   all_segments;    ///< every feature segment
  QVector<int>                           segment2entity;  ///< parallel: the owning line's entity id
  QSharedPointer<SegmentTree>            all_tree;        ///< "which line is nearest"
  QVector<QSharedPointer<LineGeometry> > lines;           ///< one entry per line, by line index

  QVector<vec3_t>                        vertex_positions;
  PointFinder                            vertex_finder;
  bool                                   use_vertex_finder;

  FeatureTreeGeometry() { use_vertex_finder = false; }

  static Point   toPoint(vec3_t x) { return Point(x[0], x[1], x[2]); }
  static vec3_t  toVec(const Point &p) { return vec3_t(p[0], p[1], p[2]); }
};


FeatureTree::FeatureTree(vtkUnstructuredGrid *bgrid)
{
  m_Generation = 0;
  m_BGrid = vtkUnstructuredGrid::New();
  makeCopy(bgrid, m_BGrid);
  m_BPart.setGrid(m_BGrid, true);
  m_Geom = QSharedPointer<FeatureTreeGeometry>(new FeatureTreeGeometry());
  build();
}

void FeatureTree::rebuild()
{
  build();
}

void FeatureTree::build()
{
  double corner_angle  = 0.0;
  // 0 = off: the angle deficit below already separates the two lines at a fin rear corner
  getSet("surface meshing", "feature corner angle",        0.0,  corner_angle);
  getSet("surface meshing", "corner angle deficit",        0.3,  m_CornerAngleDeficit);
  // stage 2; disabled until the merge/retire path is correct
  getSet("surface meshing", "feature resolution collapse", 0.0,  m_CollapseFraction);
  m_FeatureAngle = GeometryTools::deg2rad(GuiMainWindow::pointer()->featureAngle());   // the case's angle: one for the mesher and the layer
  m_CornerAngle  = GeometryTools::deg2rad(corner_angle);

  detectFeatureEdges();
  findCornerNodes();
  computeLocalMeshSize();
  buildLines();
  checkAmbiguousVertexPairs();
  buildGeometry();
  buildBackgroundMap();
  ++m_Generation;

  cout << "feature tree: " << m_Vertices.size() << " vertices, "
       << m_Lines.size()   << " lines, "
       << m_Edges.size()   << " feature edges" << endl;
}

FeatureTree::~FeatureTree()
{
  if (m_BGrid) {
    m_BGrid->Delete();
    m_BGrid = NULL;
  }
}

// ---------------------------------------------------------------------------------
// construction
// ---------------------------------------------------------------------------------

void FeatureTree::detectFeatureEdges()
{
  m_Edges.clear();
  m_EdgeBcs.clear();
  m_Adj.clear();
  m_Adj.resize(m_BGrid->GetNumberOfPoints());
  EG_VTKDCC(vtkIntArray, cell_code, m_BGrid, "cell_code");
  EG_FORALL_NODES(id_node1, m_BGrid) {
    QVector<vtkIdType> neigh(m_BPart.n2nGSize(id_node1));
    for (int i = 0; i < m_BPart.n2nGSize(id_node1); ++i) {
      neigh[i] = m_BPart.n2nGG(id_node1, i);
    }
    // the entity numbering has to be reproducible, or a reference saved in the .vtu
    // points at a different line after the case is loaded again
    std::sort(neigh.begin(), neigh.end());
    foreach (vtkIdType id_node2, neigh) {
      if (id_node1 >= id_node2) {
        continue;
      }
      QVector<vtkIdType> id_face;
      m_BPart.getEdgeFaces(id_node1, id_node2, id_face);
      bool is_feature = false;
      int  bc1 = -1;
      int  bc2 = -1;
      if (id_face.size() == 1) {
        // the rim of an open surface -- the strongest feature there is
        is_feature = true;
        bc1 = cell_code->GetValue(id_face[0]);
        bc2 = -1;
      } else if (id_face.size() == 2) {
        bc1 = cell_code->GetValue(id_face[0]);
        bc2 = cell_code->GetValue(id_face[1]);
        if (bc1 != bc2) {
          is_feature = true;
        } else {
          vec3_t n1 = GeometryTools::cellNormal(m_BGrid, id_face[0]);
          vec3_t n2 = GeometryTools::cellNormal(m_BGrid, id_face[1]);
          if (GeometryTools::angle(n1, n2) >= m_FeatureAngle) {
            is_feature = true;
          }
        }
      } else if (id_face.size() > 2) {
        is_feature = true;                       // non manifold
        bc1 = cell_code->GetValue(id_face[0]);
        bc2 = cell_code->GetValue(id_face[1]);
      }
      if (is_feature) {
        feature_edge_t edge = qMakePair(id_node1, id_node2);
        m_Edges.append(edge);
        m_EdgeBcs[edge] = qMakePair(min(bc1, bc2), max(bc1, bc2));
        m_Adj[id_node1].append(id_node2);
        m_Adj[id_node2].append(id_node1);
      }
    }
  }
}

double FeatureTree::angleDeficit(vtkIdType id_node)
{
  int num_cells = m_BPart.n2cGSize(id_node);
  if (num_cells < 3) {
    return 0;
  }
  double angle_sum = 0;
  for (int i = 0; i < num_cells; ++i) {
    vtkIdType id_cell = m_BPart.n2cGG(id_node, i);
    if (m_BGrid->GetCellType(id_cell) != VTK_TRIANGLE) {
      return 0;
    }
    EG_GET_CELL(id_cell, m_BGrid);
    for (int j = 0; j < num_pts; ++j) {
      if (pts[j] == id_node) {
        vec3_t xc, x1, x2;
        m_BGrid->GetPoint(pts[j], xc.data());
        m_BGrid->GetPoint(pts[(j + num_pts - 1) % num_pts], x1.data());
        m_BGrid->GetPoint(pts[(j + 1) % num_pts], x2.data());
        vec3_t u = x1 - xc;
        vec3_t v = x2 - xc;
        if (u.abs() > 1e-30 && v.abs() > 1e-30) {
          angle_sum += GeometryTools::angle(u, v);
        }
        break;
      }
    }
  }
  return 2*M_PI - angle_sum;
}

void FeatureTree::findCornerNodes()
{
  m_IsCorner.fill(false, m_BGrid->GetNumberOfPoints());
  EG_FORALL_NODES(id_node, m_BGrid) {
    std::sort(m_Adj[id_node].begin(), m_Adj[id_node].end());
    int deg = m_Adj[id_node].size();
    if (deg > 0 && deg != 2) {
      m_IsCorner[id_node] = true;                 // an end or a junction of feature lines
    }
    if (deg == 2 && !m_IsCorner[id_node] && m_CornerAngle > 0) {
      vec3_t x, x1, x2;
      m_BGrid->GetPoint(id_node, x.data());
      m_BGrid->GetPoint(m_Adj[id_node][0], x1.data());
      m_BGrid->GetPoint(m_Adj[id_node][1], x2.data());
      vec3_t u = x1 - x;
      vec3_t v = x2 - x;
      if (u.abs() > 1e-30 && v.abs() > 1e-30) {
        // 180 deg means the line runs straight through. Two lines which meet here end to
        // end are invisible to the valence test -- this is exactly the case at the fin
        // rear corners, where the trailing edge and the outboard edge meet at 57 deg and
        // both separate the same pair of boundary codes.
        if (GeometryTools::angle(u, v) < M_PI - m_CornerAngle) {
          m_IsCorner[id_node] = true;
        }
      }
    }
    if (!m_IsCorner[id_node]) {
      // a cone point (a nose apex) carries no feature edge at all: the surface is smooth
      // in every direction through it and only the angle deficit sees it
      if (angleDeficit(id_node) >= m_CornerAngleDeficit) {
        m_IsCorner[id_node] = true;
      }
    }
  }
}

void FeatureTree::computeLocalMeshSize()
{
  m_H.fill(EG_LARGE_REAL, m_BGrid->GetNumberOfPoints());

  // the length the mesher is going to aim for, evaluated directly from the edge length
  // sources and the surface rules -- node_meshdensity_desired is still zero at this point;
  // a <FEATURE> rule applies to the nodes on the feature edges and corners found above
  // (the entities do not exist yet, the lines are built from these lengths)
  QVector<bool> on_feature(m_BGrid->GetNumberOfPoints(), false);
  EG_FORALL_NODES(id_node, m_BGrid) {
    on_feature[id_node] = m_IsCorner[id_node] || m_Adj[id_node].size() > 0;
  }
  EdgeLengthSourceManager els;
  bool have_sources = false;
  try {
    els.read();
    els.readRules(m_BGrid, &on_feature);
    have_sources = true;
  } catch (Error err) {
    cout << "warning: feature tree: the edge length sources and rules could not be read, the lines are sized by the background resolution (" << qPrintable(err.getText()) << ")" << endl;
    have_sources = false;
  }
  EG_FORALL_NODES(id_node, m_BGrid) {
    vec3_t x;
    m_BGrid->GetPoint(id_node, x.data());
    double h = EG_LARGE_REAL;
    if (have_sources) {
      h = els.minEdgeLength(x);
    }
    if (h > 0.5*EG_LARGE_REAL) {
      // no rule covers this node: fall back on the background resolution
      double l = 0;
      int    n = m_BPart.n2nGSize(id_node);
      for (int i = 0; i < n; ++i) {
        vec3_t x2;
        m_BGrid->GetPoint(m_BPart.n2nGG(id_node, i), x2.data());
        l += (x2 - x).abs();
      }
      h = (n > 0) ? l/n : EG_LARGE_REAL;
    }
    m_H[id_node] = h;
  }
}

int FeatureTree::addVertex(vtkIdType id_bg_node, bool from_deficit)
{
  Vertex V;
  m_BGrid->GetPoint(id_bg_node, V.x.data());
  V.bg_node      = id_bg_node;
  V.from_deficit = from_deficit;
  V.h            = m_H[id_bg_node];
  for (int i = 0; i < m_BPart.n2bcGSize(id_bg_node); ++i) {
    V.bcs.insert(m_BPart.n2bcG(id_bg_node, i));
  }
  m_Vertices.append(V);
  return vertexId(m_Vertices.size() - 1);
}

void FeatureTree::buildLines()
{
  m_Vertices.clear();
  m_Lines.clear();
  QVector<int> node2vertex(m_BGrid->GetNumberOfPoints(), 0);
  EG_FORALL_NODES(id_node, m_BGrid) {
    if (m_IsCorner[id_node]) {
      node2vertex[id_node] = addVertex(id_node, m_Adj[id_node].size() == 0);
    }
  }

  QSet<feature_edge_t> used;
  QVector<QVector<vtkIdType> > chains;

  // chains which start at a corner
  for (int i_vertex = 0; i_vertex < m_Vertices.size(); ++i_vertex) {
    vtkIdType id_start = m_Vertices[i_vertex].bg_node;
    foreach (vtkIdType id_next, m_Adj[id_start]) {
      feature_edge_t edge = qMakePair(min(id_start, id_next), max(id_start, id_next));
      if (used.contains(edge)) {
        continue;
      }
      used.insert(edge);
      QVector<vtkIdType> chain;
      chain.append(id_start);
      vtkIdType id_prev = id_start;
      vtkIdType id_curr = id_next;
      while (true) {
        chain.append(id_curr);
        if (m_IsCorner[id_curr]) {
          break;
        }
        vtkIdType id_new = -1;
        foreach (vtkIdType id_cand, m_Adj[id_curr]) {
          if (id_cand != id_prev) {
            id_new = id_cand;
            break;
          }
        }
        if (id_new < 0) {
          break;
        }
        feature_edge_t edge2 = qMakePair(min(id_curr, id_new), max(id_curr, id_new));
        if (used.contains(edge2)) {
          break;
        }
        used.insert(edge2);
        id_prev = id_curr;
        id_curr = id_new;
      }
      chains.append(chain);
    }
  }

  // closed loops without any corner (a circular rim between two patches)
  foreach (feature_edge_t edge, m_Edges) {
    if (used.contains(edge)) {
      continue;
    }
    used.insert(edge);
    QVector<vtkIdType> chain;
    chain.append(edge.first);
    chain.append(edge.second);
    vtkIdType id_prev = edge.first;
    vtkIdType id_curr = edge.second;
    while (true) {
      vtkIdType id_new = -1;
      foreach (vtkIdType id_cand, m_Adj[id_curr]) {
        if (id_cand != id_prev) {
          id_new = id_cand;
          break;
        }
      }
      if (id_new < 0) {
        break;
      }
      feature_edge_t edge2 = qMakePair(min(id_curr, id_new), max(id_curr, id_new));
      if (used.contains(edge2)) {
        break;
      }
      used.insert(edge2);
      id_prev = id_curr;
      id_curr = id_new;
      chain.append(id_curr);
    }
    chains.append(chain);
  }

  foreach (QVector<vtkIdType> chain, chains) {
    if (chain.size() < 2) {
      continue;
    }
    Line L;
    L.bg_nodes = chain;
    L.dropped  = false;
    L.vertex1  = node2vertex[chain.first()];
    L.vertex2  = node2vertex[chain.last()];
    feature_edge_t edge = qMakePair(min(chain[0], chain[1]), max(chain[0], chain[1]));
    L.bcs      = m_EdgeBcs.value(edge);
    L.length   = 0;
    L.h        = EG_LARGE_REAL;
    for (int i = 0; i < chain.size() - 1; ++i) {
      vec3_t x1, x2;
      m_BGrid->GetPoint(chain[i],     x1.data());
      m_BGrid->GetPoint(chain[i + 1], x2.data());
      L.length += (x2 - x1).abs();
      L.h = min(L.h, m_H[chain[i]]);
    }
    L.h = min(L.h, m_H[chain.last()]);
    m_Lines.append(L);
    int id_line = lineId(m_Lines.size() - 1);
    if (L.vertex1 > 0) {
      m_Vertices[L.vertex1 - 1].lines.append(id_line);
    }
    if (L.vertex2 > 0 && L.vertex2 != L.vertex1) {
      m_Vertices[L.vertex2 - 1].lines.append(id_line);
    }
  }
}

/**
 * Report pairs of corner vertices which a mesh edge could join ambiguously.
 *
 * directLineBetweenVertices() identifies a mesh edge running from one corner to another
 * with a line of the tree, and that identification is unique only if a single line joins
 * the pair. Where more than one does, the lookup refuses, the node inserted there gets no
 * entity and falls back on the boundary code pair -- which is exactly the ambiguity the
 * tree exists to remove.
 *
 * Only a pair which has at least one line WITHOUT interior nodes is worth reporting. The
 * background mesh resolves every other line, so no single edge joins the pair to begin with
 * and the refusal never bites. A pair which does have a direct line and another line beside
 * it is the case to look at: two straight segments between the same two points are the same
 * segment twice, and a direct line next to a curved one becomes ambiguous as soon as
 * coarsening removes the curved one's interior.
 */
void FeatureTree::checkAmbiguousVertexPairs()
{
  for (int i_vertex = 0; i_vertex < m_Vertices.size(); ++i_vertex) {
    int             id_vertex = vertexId(i_vertex);
    QHash<int,int>  num_lines;
    QHash<int,bool> has_direct;
    foreach (int id_line, m_Vertices[i_vertex].lines) {
      const Line &L = m_Lines[id_line - 1 - m_Vertices.size()];
      if (L.dropped) {
        continue;
      }
      int id_other = (L.vertex1 == id_vertex) ? L.vertex2 : L.vertex1;
      if (id_other <= id_vertex) {
        continue;   // a closed loop, or the same pair seen again from its other end
      }
      num_lines[id_other] = num_lines.value(id_other, 0) + 1;
      if (L.bg_nodes.size() == 2) {
        has_direct[id_other] = true;
      }
    }
    foreach (int id_other, num_lines.keys()) {
      if (num_lines[id_other] < 2 || !has_direct.value(id_other, false)) {
        continue;
      }
      vec3_t x1 = m_Vertices[i_vertex].x;
      vec3_t x2 = m_Vertices[id_other - 1].x;
      cout << "feature tree: WARNING -- corner vertices " << id_vertex
           << " (" << x1[0] << "," << x1[1] << "," << x1[2] << ") and " << id_other
           << " (" << x2[0] << "," << x2[1] << "," << x2[2] << ")" << endl;
      cout << "              are joined by " << num_lines[id_other] << " lines, one of them"
           << " a single edge; a node inserted between them cannot be assigned to either"
           << endl;
    }
  }
}

void FeatureTree::buildGeometry()
{
  typedef FeatureTreeGeometry::Segment      Segment;
  typedef FeatureTreeGeometry::SegmentTree  SegmentTree;
  typedef FeatureTreeGeometry::LineGeometry LineGeometry;

  m_Geom->all_segments.clear();
  m_Geom->segment2entity.clear();
  m_Geom->lines.clear();
  m_Geom->lines.resize(m_Lines.size());

  for (int i = 0; i < m_Lines.size(); ++i) {
    QSharedPointer<LineGeometry> LG(new LineGeometry());
    if (!m_Lines[i].dropped) {
      const QVector<vtkIdType> &chain = m_Lines[i].bg_nodes;
      for (int j = 0; j < chain.size() - 1; ++j) {
        vec3_t x1, x2;
        m_BGrid->GetPoint(chain[j],     x1.data());
        m_BGrid->GetPoint(chain[j + 1], x2.data());
        Segment seg(FeatureTreeGeometry::toPoint(x1), FeatureTreeGeometry::toPoint(x2));
        LG->segments.push_back(seg);
        m_Geom->all_segments.push_back(seg);
        m_Geom->segment2entity.append(lineId(i));
      }
      if (!LG->segments.empty()) {
        LG->tree = QSharedPointer<SegmentTree>(new SegmentTree(LG->segments.begin(), LG->segments.end()));
        LG->tree->accelerate_distance_queries();
      }
    }
    m_Geom->lines[i] = LG;
  }
  if (!m_Geom->all_segments.empty()) {
    m_Geom->all_tree = QSharedPointer<SegmentTree>(new SegmentTree(m_Geom->all_segments.begin(),
                                                                   m_Geom->all_segments.end()));
    m_Geom->all_tree->accelerate_distance_queries();
  }

  m_Geom->vertex_positions.resize(m_Vertices.size());
  for (int i = 0; i < m_Vertices.size(); ++i) {
    m_Geom->vertex_positions[i] = m_Vertices[i].x;
  }
  m_Geom->use_vertex_finder = false;   // stage 1: linear scan (few dozen vertices)
  if (m_Geom->use_vertex_finder) {
    m_Geom->vertex_finder.setPoints(m_Geom->vertex_positions);
  }
}

void FeatureTree::buildBackgroundMap()
{
  m_BgNode2Entity.fill(0, m_BGrid->GetNumberOfPoints());
  for (int i = 0; i < m_Lines.size(); ++i) {
    if (m_Lines[i].dropped) {
      continue;
    }
    foreach (vtkIdType id_node, m_Lines[i].bg_nodes) {
      m_BgNode2Entity[id_node] = lineId(i);
    }
  }
  // a vertex wins over a line: it is the end of all the lines which meet there
  for (int i = 0; i < m_Vertices.size(); ++i) {
    m_BgNode2Entity[m_Vertices[i].bg_node] = vertexId(i);
    foreach (vtkIdType id_node, m_Vertices[i].merged_nodes) {
      m_BgNode2Entity[id_node] = vertexId(i);
    }
  }
}

// ---------------------------------------------------------------------------------
// queries
// ---------------------------------------------------------------------------------

FeatureTree::EntityType FeatureTree::entityType(int id_entity) const
{
  if (id_entity <= 0) {
    return NoEntity;
  }
  if (id_entity <= m_Vertices.size()) {
    return VertexEntity;
  }
  if (id_entity <= m_Vertices.size() + m_Lines.size()) {
    return LineEntity;
  }
  return NoEntity;
}

QPair<int,int> FeatureTree::lineBcs(int id_entity) const
{
  if (entityType(id_entity) != LineEntity) {
    return qMakePair(-1, -1);
  }
  return m_Lines[id_entity - 1 - m_Vertices.size()].bcs;
}

double FeatureTree::lineLength(int id_entity) const
{
  if (entityType(id_entity) != LineEntity) {
    return 0;
  }
  return m_Lines[id_entity - 1 - m_Vertices.size()].length;
}

double FeatureTree::entityMeshSize(int id_entity) const
{
  if (entityType(id_entity) == LineEntity) {
    return m_Lines[id_entity - 1 - m_Vertices.size()].h;
  }
  if (entityType(id_entity) == VertexEntity) {
    return m_Vertices[id_entity - 1].h;
  }
  return EG_LARGE_REAL;
}

QSet<int> FeatureTree::entityBcs(int id_entity) const
{
  QSet<int> bcs;
  if (entityType(id_entity) == VertexEntity) {
    bcs = m_Vertices[id_entity - 1].bcs;
  } else if (entityType(id_entity) == LineEntity) {
    QPair<int,int> p = m_Lines[id_entity - 1 - m_Vertices.size()].bcs;
    if (p.first  >= 0) bcs.insert(p.first);
    if (p.second >= 0) bcs.insert(p.second);
  }
  return bcs;
}

bool FeatureTree::isEndVertexOf(int id_vertex, int id_line) const
{
  if (entityType(id_vertex) != VertexEntity || entityType(id_line) != LineEntity) {
    return false;
  }
  const Line &L = m_Lines[id_line - 1 - m_Vertices.size()];
  return (L.vertex1 == id_vertex || L.vertex2 == id_vertex);
}

/**
 * The line which a mesh edge running from one corner vertex to another runs along.
 *
 * In the background geometry a line with interior nodes is resolved by the mesh, so the
 * edges along it end on those interior nodes and it does not appear as a single edge
 * between its two end vertices. The only line a corner to corner edge can be carrying is
 * therefore one whose chain is that single edge. The test is pure topology: no tolerance,
 * no nearest entity, and no pair of boundary codes, which is not an identity anyway --
 * sixteen lines of the missile carry the pair (7,8) and two of them meet at every fin rear
 * corner, so no distance can tell them apart there.
 *
 * That the background mesh resolves a line is a property of the background geometry, not an
 * invariant of the working mesh: coarsening has no entity awareness and could in principle
 * remove a line's interior. So the pair is counted over ALL the lines joining it, whatever
 * their chain length, and any pair joined by more than one is refused rather than guessed
 * at. checkAmbiguousVertexPairs() has already reported such a pair when the tree was built.
 */
int FeatureTree::directLineBetweenVertices(int id_vertex1, int id_vertex2) const
{
  if (entityType(id_vertex1) != VertexEntity || entityType(id_vertex2) != VertexEntity) {
    return 0;
  }
  if (id_vertex1 == id_vertex2) {
    return 0;   // a loop which begins and ends at one corner is not identified by its ends
  }
  int id_found   = 0;
  int num_joining = 0;
  foreach (int id_line, m_Vertices[id_vertex1 - 1].lines) {
    const Line &L = m_Lines[id_line - 1 - m_Vertices.size()];
    if (L.dropped) {
      continue;
    }
    if (!((L.vertex1 == id_vertex1 && L.vertex2 == id_vertex2) ||
          (L.vertex2 == id_vertex1 && L.vertex1 == id_vertex2))) {
      continue;
    }
    ++num_joining;
    if (L.bg_nodes.size() == 2) {
      id_found = id_line;
    }
  }
  if (num_joining > 1) {
    return 0;   // ambiguous: reported at build time
  }
  return id_found;
}

vec3_t FeatureTree::vertexPosition(int id_entity) const
{
  if (entityType(id_entity) != VertexEntity) {
    return vec3_t(0, 0, 0);
  }
  return m_Vertices[id_entity - 1].x;
}

vec3_t FeatureTree::snapToEntity(int id_entity, vec3_t x) const
{
  if (entityType(id_entity) == VertexEntity) {
    return m_Vertices[id_entity - 1].x;
  }
  if (entityType(id_entity) == LineEntity) {
    int i_line = id_entity - 1 - m_Vertices.size();
    if (!m_Geom->lines[i_line]->tree.isNull()) {
      try {
        FeatureTreeGeometry::Point cp = m_Geom->lines[i_line]->tree->closest_point(FeatureTreeGeometry::toPoint(x));
        return FeatureTreeGeometry::toVec(cp);
      } catch (CGAL::Failure_exception) {
        return x;
      }
    }
  }
  return x;
}

double FeatureTree::distanceToEntity(int id_entity, vec3_t x) const
{
  if (entityType(id_entity) == NoEntity) {
    return EG_LARGE_REAL;
  }
  return (snapToEntity(id_entity, x) - x).abs();
}

int FeatureTree::nearestEntity(vec3_t x, double &dist) const
{
  int id_best = 0;
  dist = EG_LARGE_REAL;
  if (!m_Geom->all_tree.isNull()) {
    try {
      FeatureTreeGeometry::SegmentTree::Point_and_primitive_id result
        = m_Geom->all_tree->closest_point_and_primitive(FeatureTreeGeometry::toPoint(x));
      int i_seg = int(result.second - m_Geom->all_segments.begin());
      id_best   = m_Geom->segment2entity[i_seg];
      dist      = (FeatureTreeGeometry::toVec(result.first) - x).abs();
    } catch (CGAL::Failure_exception) {
      id_best = 0;
      dist    = EG_LARGE_REAL;
    }
  }
  // a corner wins over the line it belongs to, and a cone point carries no line at all
  if (m_Geom->use_vertex_finder) {
    QVector<int> close;
    m_Geom->vertex_finder.getClosePoints(x, close);
    foreach (int i, close) {
      double d = (m_Vertices[i].x - x).abs();
      // "<=" and not "<": for a node sitting exactly on a corner the segment tree returns
      // distance 0 for the incident line, so with a strict test no node could ever hold a
      // vertex entity
      if (d <= dist) {
        dist    = d;
        id_best = vertexId(i);
      }
    }
  } else {
    for (int i = 0; i < m_Vertices.size(); ++i) {
      double d = (m_Vertices[i].x - x).abs();
      // "<=" and not "<": for a node sitting exactly on a corner the segment tree returns
      // distance 0 for the incident line, so with a strict test no node could ever hold a
      // vertex entity
      if (d <= dist) {
        dist    = d;
        id_best = vertexId(i);
      }
    }
  }
  return id_best;
}

// ---------------------------------------------------------------------------------
// the node reference
// ---------------------------------------------------------------------------------

int FeatureTree::nodeEntity(vtkUnstructuredGrid *grid, vtkIdType id_node)
{
  vtkIntArray *a = vtkIntArray::SafeDownCast(grid->GetPointData()->GetArray(entityArrayName()));
  if (!a) {
    return 0;
  }
  return a->GetValue(id_node);
}

void FeatureTree::setNodeEntity(vtkUnstructuredGrid *grid, vtkIdType id_node, int id_entity)
{
  vtkIntArray *a = vtkIntArray::SafeDownCast(grid->GetPointData()->GetArray(entityArrayName()));
  if (!a) {
    return;
  }
  a->SetValue(id_node, id_entity);
}

int FeatureTree::validateNodeEntity(vtkUnstructuredGrid *grid, vtkIdType id_node, double tol)
{
  vec3_t x;
  grid->GetPoint(id_node, x.data());
  return validateNodeEntity(grid, id_node, x, tol);
}

/**
 * Keep the stored reference while the node is still within tol of the entity it names, and
 * clear it otherwise. This deliberately never re-assigns: a distance test is not an identity
 * test, and adopting the nearest entity on proximity alone is how a node ends up on the
 * opposite rim of a thin strip.
 */
int FeatureTree::validateNodeEntity(vtkUnstructuredGrid *grid, vtkIdType id_node, vec3_t x, double tol)
{
  int id_entity = nodeEntity(grid, id_node);
  if (entityType(id_entity) == NoEntity) {
    return 0;
  }
  if (distanceToEntity(id_entity, x) <= tol) {
    return id_entity;
  }
  setNodeEntity(grid, id_node, 0);
  return 0;
}

/**
 * Adopt the nearest entity within tol. Only for a node the caller has already established to
 * be a feature node.
 */
int FeatureTree::adoptNodeEntity(vtkUnstructuredGrid *grid, vtkIdType id_node, vec3_t x, double tol)
{
  double dist    = EG_LARGE_REAL;
  int    id_near = nearestEntity(x, dist);
  if (id_near > 0 && dist <= tol) {
    setNodeEntity(grid, id_node, id_near);
    return id_near;
  }
  setNodeEntity(grid, id_node, 0);
  return 0;
}

void FeatureTree::imprintExact(vtkUnstructuredGrid *grid)
{
  if (grid->GetNumberOfPoints() != m_BGrid->GetNumberOfPoints()) {
    EG_BUG;
  }
  EG_FORALL_NODES(id_node, grid) {
    vec3_t x1, x2;
    grid->GetPoint(id_node, x1.data());
    m_BGrid->GetPoint(id_node, x2.data());
    if ((x1 - x2).abs() > 1e-10) {
      EG_BUG;    // this is not the grid the tree was built on
    }
    setNodeEntity(grid, id_node, m_BgNode2Entity[id_node]);
  }
}

void FeatureTree::imprintGeometric(vtkUnstructuredGrid *grid, double tol_fraction)
{
  MeshPartition part(grid, true);
  EG_VTKDCC(vtkIntArray, cell_code, grid, "cell_code");
  EG_VTKDCN(vtkCharArray_t, node_type, grid, "node_type");
  int num_set = 0;
  EG_FORALL_NODES(id_node, grid) {
    //
    // Only a node which is itself on a feature may adopt an entity. Without this guard an
    // ordinary surface node that happens to lie within the tolerance of a line becomes a
    // line node, and is then snapped onto that line for the rest of the run.
    //
    bool is_feature = (node_type->GetValue(id_node) != EG_SIMPLE_VERTEX);
    for (int i = 0; i < part.n2nGSize(id_node) && !is_feature; ++i) {
      QVector<vtkIdType> faces;
      part.getEdgeFaces(id_node, part.n2nGG(id_node, i), faces);
      if (faces.size() != 2) {
        is_feature = true;
      } else if (cell_code->GetValue(faces[0]) != cell_code->GetValue(faces[1])) {
        is_feature = true;
      }
    }
    vec3_t x;
    grid->GetPoint(id_node, x.data());
    double tol = tol_fraction*part.getMinSurfaceStencilEdgeLength(id_node);
    if (!is_feature) {
      //
      // Such a node adopts nothing, but it keeps a reference it brings along if it still lies on that
      // entity: a node of a feature line inside a patch can be typed simple in the file (the mesher types
      // by the dihedral of the mesh edges), and without its reference it is an ordinary surface node which
      // the smoother takes off the line (ConcaveConvex, 2026-09-29: the mesh followed 0.70 of the sharp
      // edges inside the pipe patch when it was saved and 0.03 after one iteration on the loaded case).
      //
      if (validateNodeEntity(grid, id_node, x, tol) > 0) {
        ++num_set;
      }
      continue;
    }
    // the stored reference is only a warm start: validate first, adopt only if that fails
    if (validateNodeEntity(grid, id_node, x, tol) == 0) {
      adoptNodeEntity(grid, id_node, x, tol);
    }
    if (nodeEntity(grid, id_node) > 0) {
      ++num_set;
    }
  }
  cout << "feature tree: imprinted " << num_set << " of " << grid->GetNumberOfPoints() << " nodes" << endl;
}


bool FeatureTree::edgeAlongLine(vtkUnstructuredGrid *grid, vtkIdType id_node1, vtkIdType id_node2) const
{
  int e1 = nodeEntity(grid, id_node1), e2 = nodeEntity(grid, id_node2);
  if (e1 == 0 || e2 == 0) {
    return false;
  }
  EntityType t1 = entityType(e1), t2 = entityType(e2);
  if (t1 == LineEntity   && t2 == LineEntity)   return e1 == e2;
  if (t1 == VertexEntity && t2 == LineEntity)   return isEndVertexOf(e1, e2);
  if (t1 == LineEntity   && t2 == VertexEntity) return isEndVertexOf(e2, e1);
  if (t1 == VertexEntity && t2 == VertexEntity) return directLineBetweenVertices(e1, e2) != 0;
  return false;
}

double FeatureTree::lineParameter(int id_entity, vec3_t x) const
{
  if (entityType(id_entity) != LineEntity) {
    return 0;
  }
  const Line &L = m_Lines[id_entity - 1 - m_Vertices.size()];
  double s = 0, best_s = 0, best_d = EG_LARGE_REAL;
  for (int i = 0; i + 1 < L.bg_nodes.size(); ++i) {
    vec3_t a, b;
    m_BGrid->GetPoint(L.bg_nodes[i],     a.data());
    m_BGrid->GetPoint(L.bg_nodes[i + 1], b.data());
    vec3_t ab  = b - a;
    double len = ab.abs();
    if (len < 1e-30) {
      continue;
    }
    double t = ((x - a)*ab)/(len*len);
    t = std::max(0.0, std::min(1.0, t));
    double d = (x - (a + t*ab)).abs();
    if (d < best_d) {
      best_d = d;
      best_s = s + t*len;
    }
    s += len;
  }
  return best_s;
}

bool FeatureTree::lineClosed(int id_entity) const
{
  if (entityType(id_entity) != LineEntity) {
    return false;
  }
  return m_Lines[id_entity - 1 - m_Vertices.size()].vertex1 == 0;
}

bool FeatureTree::edgeAlongLine(vtkUnstructuredGrid *grid, vtkIdType id_node1, vtkIdType id_node2, MeshPartition &part) const
{
  if (!edgeAlongLine(grid, id_node1, id_node2)) {
    return false;
  }
  int e1 = nodeEntity(grid, id_node1), e2 = nodeEntity(grid, id_node2);
  int line = 0;
  if (entityType(e1) == LineEntity) {
    line = e1;
  } else if (entityType(e2) == LineEntity) {
    line = e2;
  } else {
    line = directLineBetweenVertices(e1, e2);   // a line of one edge between two vertices: nothing can lie between
    return line != 0;
  }
  vec3_t x1, x2;
  grid->GetPoint(id_node1, x1.data());
  grid->GetPoint(id_node2, x2.data());
  double s1 = lineParameter(line, x1), s2 = lineParameter(line, x2);
  double length = lineLength(line);
  bool closed = lineClosed(line);
  //
  // a node c on the same line (or at its end), adjacent to either node, strictly between them along the line:
  // then the edge skips c and is a chord; on a closed loop "between" means on the shorter arc
  //
  auto between = [&](double s) -> bool {
    double lo = std::min(s1, s2), hi = std::max(s1, s2);
    if (!closed || hi - lo <= 0.5*length) {
      return s > lo + 1e-12*length && s < hi - 1e-12*length;
    }
    return s > hi + 1e-12*length || s < lo - 1e-12*length;   // the shorter arc runs across the seam
  };
  vtkIdType ends[2] = { id_node1, id_node2 };
  for (int k = 0; k < 2; ++k) {
    for (int i = 0; i < part.n2nGSize(ends[k]); ++i) {
      vtkIdType c = part.n2nGG(ends[k], i);
      if (c == id_node1 || c == id_node2) {
        continue;
      }
      int ec = nodeEntity(grid, c);
      bool on_line = (ec == line) || (entityType(ec) == VertexEntity && isEndVertexOf(ec, line));
      if (!on_line) {
        continue;
      }
      vec3_t xc;
      grid->GetPoint(c, xc.data());
      if (between(lineParameter(line, xc))) {
        return false;
      }
    }
  }
  return true;
}

void FeatureTree::adoptEntitiesNearLines(vtkUnstructuredGrid *grid, double tol_fraction)
{
  MeshPartition part(grid, true);
  int num_adopted = 0;
  EG_FORALL_NODES(id_node, grid) {
    if (nodeEntity(grid, id_node) != 0 || part.n2cGSize(id_node) == 0) {
      continue;
    }
    vec3_t x;
    grid->GetPoint(id_node, x.data());
    double tol = tol_fraction*part.getMinSurfaceStencilEdgeLength(id_node);
    if (adoptNodeEntity(grid, id_node, x, tol) > 0) {
      ++num_adopted;
    }
  }
  cout << "feature tree: " << num_adopted << " node(s) without an entity adopted one within " << tol_fraction << " of their mesh size" << endl;
}

void FeatureTree::writeEntities(QString file_name)
{
  EG_VTKSP(vtkUnstructuredGrid, grid);
  int num_cells = 0;
  for (int i = 0; i < m_Lines.size(); ++i) {
    if (!m_Lines[i].dropped) {
      num_cells += m_Lines[i].bg_nodes.size() - 1;
    }
  }
  num_cells += m_Vertices.size();
  allocateGrid(grid, num_cells, m_BGrid->GetNumberOfPoints());
  EG_FORALL_NODES(id_node, m_BGrid) {
    vec3_t x;
    m_BGrid->GetPoint(id_node, x.data());
    grid->GetPoints()->SetPoint(id_node, x.data());
  }
  EG_VTKSP(vtkIntArray, entity);
  entity->SetName("feature_entity");
  entity->SetNumberOfValues(num_cells);
  int i_cell = 0;
  for (int i = 0; i < m_Lines.size(); ++i) {
    if (m_Lines[i].dropped) {
      continue;
    }
    for (int j = 0; j < m_Lines[i].bg_nodes.size() - 1; ++j) {
      vtkIdType pts[2] = { m_Lines[i].bg_nodes[j], m_Lines[i].bg_nodes[j + 1] };
      EG_VTKSP(vtkIdList, ids);
      ids->InsertNextId(pts[0]);
      ids->InsertNextId(pts[1]);
      grid->InsertNextCell(VTK_LINE, ids);
      entity->SetValue(i_cell++, lineId(i));
    }
  }
  for (int i = 0; i < m_Vertices.size(); ++i) {
    EG_VTKSP(vtkIdList, ids);
    ids->InsertNextId(m_Vertices[i].bg_node);
    grid->InsertNextCell(VTK_VERTEX, ids);
    entity->SetValue(i_cell++, vertexId(i));
  }
  grid->GetCellData()->AddArray(entity);
  writeGrid(grid, file_name);
}
