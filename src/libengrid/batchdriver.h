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
#ifndef batchdriver_H
#define batchdriver_H

#include "volumemesher.h"
#include "surfacehealthreport.h"

class BatchDriver;

#include "egvtkobject.h"

#include <QString>
#include <QStringList>
#include <QMap>
#include <vtkSmartPointer.h>

/**
 * Headless driver: geometry import -> surface mesh -> prismatic boundary layer
 * -> TetGen volume fill -> OpenFOAM polyMesh, run from the shell without a display.
 * Requires GuiMainWindow::setBatchMode(true) and Error::setBatchMode(true) before the
 * main window is constructed (see main.cpp, option --batch).
 */
class BatchDriver : public EgVtkObject
{

public: // types

  struct Options
  {
    QString geometry_file;
    QString settings_file;
    bool    surface_from_case; ///< --surface: run the surface mesher on the loaded case as well
    QString case_file;         ///< --from-case: start from a saved case (surface mesh + settings), skip import and surface meshing
    QString output_dir;
    QString case_name;
    int     surface_iterations;   ///< --surface-iterations N: the guard; the stop criterion (fluctuation_limit, change_limit) ends earlier
    double  fluctuation_limit;    ///< --fluctuation-limit PCT: the stop criterion's limit of max(inserted, deleted)/nodes per iteration
    double  change_limit;         ///< --change-limit PCT: the stop criterion's limit of |inserted - deleted|/nodes per iteration
    int     smooth_steps;
    int     delaunay_sweeps;
    bool    create_layer;
    bool    create_tets;
    bool    node_types;           ///< --node-types: stop after the layer's node classification and save the case with it
    bool    export_only;          ///< --export-only: --from-case with a saved volume case -- keep its volume cells and run the export stage alone (another dual rule or merge setting without the 15 minutes of layer and TetGen)
    bool    save_intermediate;
    bool    save_each_iteration;  ///< --save-iterations: write a case after every surface mesher iteration
    QString layer;              ///< --layer shell|classical: how the prism layer is made (empty: the case's setting, shell if there is none)
    QString march;             ///< auto | normal | reverse
    QString dual;              ///< none | polymesh | full: dualise the prism/tet mesh before the export (polymesh = the existing PolyMesh dual, full = the one-go Dualiser)
    double  dual_feature_angle; ///< --dual-feature-angle: degrees, cap splitting and prism column split at sharper edges (a border of boundary codes splits both at any angle)
    bool    dual_split;         ///< --dual-no-split turns the prism column split off (A/B)
    bool    dual_split_concave; ///< --dual-split-concave: split concave dual polygons into convex pieces (experimental)
    int     dual_top_split;     ///< --dual-top-split faces|tets: how the column split ends at the layer top (1 = faces, 2 = tets)
    bool    dual_validate;      ///< --dual-no-validate skips the dual's validation pass (production runs; the pass needs memory and time)
    double  dual_merge_thin;    ///< --dual-merge-thin F: a layer cell of the dual smaller than F x its largest lateral neighbour at the same level is merged along its column (0 = off)
    QString dual_merge_measure; ///< --dual-merge-measure thickness|volume: what "smaller" compares (default thickness)
    double  dual_merge_top;     ///< --dual-merge-top R: a column's last layer cell with more than R x its volume above it is merged downward (0 = off)
    bool    dual_unsplit_open;  ///< --dual-keep-open-sectors turns the unsplit fallback off (a split node with an open or inverted sector cell keeps one cell for all its sectors by default)
    QString dnm_file;           ///< --dnm FILE: write DrNUM's native mesh file (.dnm) beside the polyMesh -- the one-go dual with --dual full or --dual-in-place, else the grid as it is; refused with --dual polymesh
    bool    dual_in_place;      ///< --dual-in-place: replace the volume grid by its one-go dual (polyhedra) before the volume case is saved and exported (the GUI's "Create dual mesh (in place)")
    int     tet_passes;         ///< --tet-passes N: TetGen passes (default 2; the second refines against the first as background mesh)
    QString tet_mode;           ///< --tet-mode background|refine: how passes after the first work
    double  tet_refine_quality;   ///< radius-edge bound of the TetGen passes after the first (default 1.6; 0 = none)
    QString flow_text;          ///< --flow TEXT: flow conditions lines ("altitude = 10000; mach = 2; ..." or the content of @FILE), computed and stored in engrid/flow
    bool    flow_only;          ///< --flow without GEOMETRY/CASE: compute and print the flow conditions, nothing else
    int     fill_holes;         ///< --fill-holes [N]: close rim loops of up to N edges by ear clipping after the import (0 = off)
    QString farfield_box;       ///< --farfield-box F|xmin,xmax,ymin,ymax,zmin,zmax: add a far-field box around the imported body (empty = off)
    double  thin_factor;        ///< --thin-factor F: edge length of a *_thin OBJ object = F x the smallest extent of its tight box (default 1.0)
    bool    repair;             ///< --repair [H]: the repair stage after the import (shells classified, overlaps united, touching caps removed, rims stitched)
    double  repair_voxel;       ///< the voxel size of the repair's level sets (0 = the bounding box diagonal / 3000)
    Options();
  };

private: // attributes

  Options            m_Opt;
  QMap<int, QString> m_ImportedNames;   ///< boundary code -> name as assigned by the geometry reader
  VolumeMesher        m_Volume;  ///< the layer and the fill (keeps the prism layer aside between the two stages)
  QString             m_ThinRules;    ///< the rules of the OBJ reader's thin objects, appended once the settings are loaded (they replace the XML)
  QString             m_ThinRecord;   ///< the boxes of the thin objects for the section engrid/repair/thin
  SurfaceHealthReport m_Health;   ///< the geometry's health, measured in the orient stage; the settings stage reads its numbers
  int                 m_FarFieldCode;   ///< the boundary code of the far-field box added at the import (0 = none)

private: // methods

  void importGeometry();
  void addFarFieldBox();     ///< --farfield-box: on the imported surface, or after the repair when there is one
  void repairSurface();      ///< --repair: SurfaceRepair in two phases, the new codes ticked and the rules expanded in between
  void runSurfaceMesher(QString what);   ///< the surface mesher loop (iterations, stop criterion) on the main grid
  void tickSurfaceCodes(const QList<int> &codes);   ///< tick boundary codes for the surface mesher in engrid/surface/settings
  void loadCase();
  void orientSurface();
  void loadSettings();
  void createSurfaceMesh();
  void createBoundaryLayer();
  void createVolumeMesh();
  void dualInPlace();     ///< --dual-in-place: the volume grid becomes its one-go dual (CreateDualMesh)
  void exportPolyMesh();
  void saveCase(QString suffix);
  void applyFlow();   ///< --flow: the case's engrid/flow section overlaid with the given lines, solved, printed and stored (FlowConditions)
  void printGridSummary(QString stage);
  QString caseFile(QString suffix);

public: // methods

  BatchDriver(const Options &opt);

  /// parse the arguments following "--batch"; returns false and an error text on failure
  static bool parseArguments(const QStringList &args, Options &opt, QString &error);
  static QString usageText();

  /// run the chain; returns the process exit code (0 = success, 2 = a stage failed)
  int run();

};

#endif
