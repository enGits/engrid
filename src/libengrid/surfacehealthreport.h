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

#ifndef SURFACEHEALTHREPORT_H
#define SURFACEHEALTHREPORT_H

#include "egvtkobject.h"

#include <QMap>
#include <QSet>
#include <QStringList>
#include <QVector>

/**
 * The health of an imported surface geometry, measured before anything is built on it.
 *
 * A customer's file is not always watertight: faces are missing, two bodies overlap, a face has no area,
 * a sheet joins three faces along an edge, a part is wound the wrong way round, the far field was never
 * exported, the unit is millimetres. Every one of these made the chain die somewhere downstream with a
 * message about that stage (a segmentation fault in the CAD interface, "This seems to be a bug in enGrid"
 * in the surface mesher or the layer, inverted prisms at the defect) -- measured on a generic launcher,
 * 2026-11-09. This report names the defect where it is:
 * right after the import, by its class, with the numbers and the part names.
 *
 * The checks are topological and need no tolerance beyond the one the reader merged nodes with:
 *   - stray nodes (used by no face): the CAD interface indexes them with a local id of -1 and crashes
 *   - edge-face histogram: edges with one face are an open rim, edges with three or more are non-manifold
 *   - faces without area: collapsed (two corners on one node) or flat (height below the tolerance); a flat
 *     face whose apex lies on its own longest edge is a T-junction (the mating part was not split there)
 *   - duplicate faces: the same node set twice (same winding = a doubled face, opposite = a zero-thickness sheet)
 *   - shells: the faces connected over shared edges; per shell the parts, the signed volume (the winding of a
 *     consistently oriented shell), closed or not, the bounding box; with more than one closed shell the largest
 *     is the far field and must be positive (normals out of the fluid, i.e. outward), every shell it encloses
 *     negative; one closed shell alone is an internal domain or a body without its far field (a note, not a defect:
 *     the file cannot tell them apart)
 *   - overlaps: a closed shell with nodes inside another closed shell (ray parity along +x), the pairs named
 *   - winding: two-face edges traversed the same way by both faces (parts wound against each other); where there
 *     are any, the signed volumes are not an orientation verdict, so the inward/outward notes are withheld
 *
 * Nothing here changes the grid; the batch driver runs it after CorrectSurfaceOrientation, the GUI right after the import.
 */
class SurfaceHealthReport : public EgVtkObject
{

public: // types

  struct Shell
  {
    QVector<vtkIdType> faces;
    QSet<int>          codes;
    double             volume;      ///< signed, by the divergence theorem; meaningful when closed
    int                open_edges;
    vec3_t             x_min, x_max;
    bool               closed() const { return open_edges == 0; }
  };

public: // methods

  SurfaceHealthReport();

  /// measure the surface cells of the grid; names: boundary code -> part name (for the messages)
  void run(vtkUnstructuredGrid *grid, const QMap<int, QString> &names);

  /// print the report (every line prefixed "[health] ")
  void print() const;

  /// the defects the chain cannot be expected to survive, one line each, with the fix; empty = sound
  QStringList fatal() const { return m_Fatal; }

  /// what was found and is handled or harmless, one line each
  QStringList warnings() const { return m_Warnings; }

  int numStrayNodes()       const { return m_NumStrayNodes; }
  int numOpenEdges()        const { return m_NumOpenEdges; }
  int numNonManifoldEdges() const { return m_NumNonManifoldEdges; }
  int numInconsistentEdges() const { return m_NumInconsistentEdges; }   ///< two-face edges traversed the same way by both faces
  int numCollapsedFaces()   const { return m_Collapsed.size(); }
  int numFlatFaces()        const { return m_Flat.size(); }
  int numTJunctions()       const { return m_TJunctions.size(); }
  int numDuplicateFaces()   const { return m_DuplicateSame.size() + m_DuplicateOpposite.size(); }
  int numShells()           const { return m_Shells.size(); }
  int numClosedShells()     const;
  int numInnerShellsOutward() const { return m_InnerOutward.size(); }
  int numOverlappingPairs() const { return m_Overlaps.size(); }
  const QVector<Shell>& shells() const { return m_Shells; }
  vec3_t boundingBoxMin() const { return m_XMin; }
  vec3_t boundingBoxMax() const { return m_XMax; }
  double boundingBoxDiagonal() const { return (m_XMax - m_XMin).abs(); }
  double smallestEdgeLength() const { return m_SmallestEdge; }
  double totalArea()           const { return m_TotalArea; }
  int    numNonManifoldEdgesOffDuplicates() const { return m_NumNonManifoldOffDup; }   ///< non-manifold edges not touching a duplicate face

  /// the far field: the largest closed shell when there are at least two closed shells (-1 if none)
  int outerShell() const { return m_OuterShell; }

  /// relative tolerance of the flatness test (fraction of the smallest edge length; default the reader's 0.1 %)
  void setRelativeTolerance(double rel) { m_RelativeTolerance = rel; }

protected: // methods

  QString partName(int code) const;
  QString partList(const QSet<int> &codes) const;
  QString boxText(vec3_t x1, vec3_t x2) const;
  bool    insideShell(vec3_t x, const Shell &shell, vtkUnstructuredGrid *grid) const;

protected: // attributes

  QMap<int, QString>   m_Names;
  double               m_RelativeTolerance;
  double               m_SmallestEdge;
  double               m_TotalArea;
  int                  m_NumNonManifoldOffDup;
  vec3_t               m_XMin, m_XMax;
  int                  m_NumNodes, m_NumFaces;
  int                  m_NumStrayNodes;
  int                  m_NumOpenEdges;
  int                  m_NumNonManifoldEdges;
  int                  m_NumInconsistentEdges;
  QMap<int, int>       m_EdgeHistogram;          ///< number of faces on an edge -> number of such edges
  QMap<int, int>       m_OpenEdgesPerCode;
  QMap<int, int>       m_NonManifoldEdgesPerCode;
  QVector<vtkIdType>   m_Collapsed;
  QVector<vtkIdType>   m_Flat;
  QVector<vtkIdType>   m_TJunctions;
  QVector<vtkIdType>   m_DuplicateSame;
  QVector<vtkIdType>   m_DuplicateOpposite;
  QVector<Shell>       m_Shells;
  QVector<int>         m_InnerOutward;           ///< closed inner shells with a positive volume
  QVector<QPair<int,int> > m_Overlaps;           ///< pairs of closed shells with nodes of one inside the other
  int                  m_OuterShell;
  QStringList          m_Fatal;
  QStringList          m_Warnings;

};

#endif // SURFACEHEALTHREPORT_H
