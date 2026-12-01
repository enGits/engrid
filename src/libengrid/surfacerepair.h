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
#ifndef SURFACEREPAIR_H
#define SURFACEREPAIR_H

#include "egvtkobject.h"

#include <QList>
#include <QMap>
#include <QSet>
#include <QStringList>
#include <QVector>

#include <functional>

/**
 * @brief the repair of an imported surface made of several shapes which touch or overlap, into one watertight shell
 *
 * A launcher exported shape by shape (stages, interstages, nozzles, fins, each a closed body of its own) is not one
 * manifold surface: the stages touch each other cap on cap, the nozzles and the fins are buried in the first stage.
 * The chain proposed on 2026-11-10 and run as a script prototype on three such files is written here into enGrid,
 * general in its grouping: the groups come from a classification of the shells, not from names.
 *
 * Phase 1, classify():
 *   1. shells: the faces connected across their edges; across an edge with more than two faces only faces of the
 *      same boundary code connect (two coincident caps share their rim nodes after the reader's merge and must not
 *      become one shell). Every shell's winding is made consistent and, if closed, outward (positive volume).
 *   2. classification: one OpenVDB level set per closed shell (voxel h, band 3 h); for every pair the closest
 *      approach d = min over the band of max(phi_A, phi_B): d < -h/2 overlap, d <= 1.5 h touching, else apart.
 *   3. union: the shells of every overlap group are united exactly (CGAL corefinement, sequentially); every face
 *      of the union takes the code of the input face it lies on (the nearest, through an AABB tree).
 *   4. buried faces: the joined field is the CSG union of the per-shell level sets; a face whose centroid moved
 *      one voxel along its outward normal reads negative is buried in another shell and gets the code
 *      NAME__buried; faces within 0.2 h of zero are decided by their neighbours.
 *   5. feature split: every code is split into patches at its feature edges (dihedral angle above the feature
 *      angle), NAME-p1, NAME-p2, ... largest first, so every crease is a code boundary which the surface mesher
 *      keeps exactly (measured 2026-11-10: a 90 degree crease inside one code was cut by 1 % of its triangles).
 *   The new boundary conditions are registered with the main window; the caller ticks them for the surface mesher
 *   and expands its rules (splitNames) before phase 2.
 *
 * Phase 2, assemble():
 *   6. every shell with buried faces is remeshed on its own with the case's surface settings (the callback runs the
 *      surface mesher on the main grid), so that the crease between buried and exposed is a code boundary and the
 *      rims of a touching pair get the same node spacing; the other shells pass as they are.
 *   7. the buried faces are deleted; the open rims this leaves are paired across shells (the largest distance of
 *      one rim's nodes to the other rim's polyline below 3 h) and every pair is merged into one shared polyline:
 *      the richer rim is the target, a node of the other rim closer than 0.3 of the local edge length to a target
 *      node is fused with it, every other node is inserted into the opposite rim's edge by fanning the triangle
 *      on it. No strip, no new nodes, one code boundary line per joint.
 *   8. flat triangles the remesh left at code boundaries (apex on its longest edge) are dropped and the collinear
 *      holes zipped the same way.
 *   The result replaces the grid; the batch driver's orient stage and health report certify it.
 *
 * Measured with the prototype (voxel 1 cm): the third of these files (a hole, duplicated corners, a stage
 * rotated by 7 degrees, one touching pair deleted, two touching pairs left, nozzles and fins buried) came out as
 * one closed shell of 116 020 triangles, 0 triangles in the four interface planes, 71 s.
 *
 * Not covered (as in the prototype): a face partly buried (a cap larger than the one it touches: the coarse probe
 * decides per face; such a face needs a split at the footprint first), three shapes meeting in one point, pinched
 * rims, open shells (they get no level set and are not probed: they pass through untouched with their neighbours
 * unresolved, and the health report refuses them afterwards -- close the holes first, --fill-holes or the dialog's
 * option).
 */
class SurfaceRepair : public EgVtkObject
{

public: // types

  struct Triangle
  {
    vtkIdType node[3];
    int       code;
  };

  struct Shell
  {
    QVector<int> tris;        ///< indices into the triangle list
    QSet<int>    codes;
    bool         closed;
    bool         alive;       ///< false once replaced by a union
    bool         remesh;      ///< has buried faces: remeshed on its own before the assembly
    double       volume;      ///< signed by the winding (positive = outward after the orientation)
    vec3_t       x_min, x_max;
    int          group;       ///< overlap group (-1: none)
    Shell() : closed(false), alive(true), remesh(false), volume(0), group(-1) {}
  };

  enum PairClass { Apart, Touching, Overlap };

  struct Pair
  {
    int       a, b;
    PairClass cls;
    double    distance;   ///< the closest approach in length units (negative = overlap depth, clamped at the band)
    vec3_t    where;
  };

public: // methods

  SurfaceRepair();

  void setGrid(vtkUnstructuredGrid *grid) { m_Grid = grid; }
  void setVoxelSize(double h)            { m_Voxel = h; }            ///< 0 = automatic: the bounding box diagonal / 3000
  void setFeatureAngle(double deg)       { m_FeatureAngle = deg; }
  void setExcludedCodes(const QSet<int> &codes) { m_Excluded = codes; } ///< no level set, no classification (the far field)
  void setRemeshCallback(std::function<void(const QString&)> f) { m_Remesh = f; }

  /// phase 1 (see the class description); the new boundary conditions are registered with the main window
  void classify();

  /// tick boundary codes for the surface mesher in the case's engrid/surface/settings (a code not listed there is not meshed)
  static void tickSurfaceCodes(const QList<int> &codes, bool also_listed = false);

  /// every rule of engrid/surface/rules naming a split code is written once per patch (a prefix rule "NAME*" needs nothing)
  static void expandRules(const QMap<QString, QStringList> &split);

  /// every patch of a split code takes its base code's boundary layer state (engrid/blayer/settings)
  static void inheritLayerStates(const QMap<QString, QStringList> &split);

  /// codes whose faces are gone: out of the surface and layer code lists
  static void dropCodes(const QSet<int> &codes);

  /// phase 2: per-shell remesh, buried faces removed, rims stitched; the result replaces the grid (on a refusal
  /// the classified state comes back into the grid and the error goes on)
  void assemble();

  QSet<int>                  buriedCodes() const { return m_BuriedCodes; }
  QSet<int>                  newCodes()    const { return m_NewCodes; }       ///< buried and split codes together
  QMap<QString, QStringList> splitNames()  const { return m_SplitNames; }     ///< base name -> its patches
  QString                    record()      const { return m_Record; }         ///< what was done, for the case (engrid/repair/stage)
  double                     voxelSize()   const { return m_Voxel; }
  int                        numShells()   const;
  QVector<Pair>              pairs()       const { return m_Pairs; }
  bool                       anythingToDo() const { return m_AnythingToDo; }

protected: // methods

  void loadTriangles();
  void buildShells();
  void orientShell(Shell &shell);
  void classifyPairs();
  void uniteGroups();
  void probeBuried();
  void splitFeatures();
  void assembleShells();
  int  newCode(QString name);
  void recordLine(QString line);

  void   edgeMap(const QVector<Triangle> &tris, QHash<QPair<vtkIdType,vtkIdType>, QVector<int> > &e2t) const;
  void   buildGrid(const QVector<vec3_t> &x, const QVector<Triangle> &tris, vtkUnstructuredGrid *grid);
  void   readGrid(vtkUnstructuredGrid *grid, QVector<vec3_t> &x, QVector<Triangle> &tris);
  double signedVolume(const QVector<vec3_t> &x, const QVector<Triangle> &tris, const QVector<int> &subset) const;

  /// the assembly: every live shell as its own node set (remeshed or as it is)
  void collectShells(QVector<vec3_t> &x, QVector<Triangle> &tris, QVector<int> &shell_of_tri, bool remesh);

  /// the open rims of the triangle set as directed loops (a -> b as the single triangle runs the edge)
  void boundaryLoops(const QVector<Triangle> &tris, QList<QVector<vtkIdType> > &loops) const;

  /// the stitch of all paired rims; the triangle list grows by the fans, nodes move onto the target polylines
  void stitchRims(QVector<vec3_t> &x, QVector<Triangle> &tris, const QVector<int> &component_of_node);

  /// flat triangles dropped and the collinear holes zipped; returns the number of triangles dropped
  int repairFlatTriangles(QVector<vec3_t> &x, QVector<Triangle> &tris);

  /// nodes used by no triangle are dropped, the ids compacted
  void compact(QVector<vec3_t> &x, QVector<Triangle> &tris) const;

protected: // attributes

  vtkUnstructuredGrid *m_Grid;
  void                *m_Impl;         ///< the level sets (OpenVDB types stay out of the header)
  double               m_Voxel;
  double               m_FeatureAngle;
  QSet<int>            m_Excluded;
  std::function<void(const QString&)> m_Remesh;

  QVector<vec3_t>      m_X;
  QVector<Triangle>    m_Tris;
  QVector<Shell>       m_Shells;
  QVector<int>         m_ShellOfTri;
  QVector<Pair>        m_Pairs;
  QMap<int, QString>   m_Names;         ///< every boundary code -> name (the imported ones and the new ones)
  QMap<int, int>       m_BuriedCodeOf;  ///< original code -> its __buried code
  QSet<int>            m_BuriedCodes;
  QSet<int>            m_NewCodes;
  QMap<QString, QStringList> m_SplitNames;
  QString              m_Record;
  bool                 m_AnythingToDo;
  int                  m_NumBuried;
  int                  m_NumAmbiguous;

};

#endif // SURFACEREPAIR_H
