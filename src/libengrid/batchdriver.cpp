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
#ifdef _WIN32
#include <windows.h>
#include <psapi.h>
// The Windows COM macro conflicts with GuiMainWindow::THIS.
#undef THIS
#else
#include <sys/resource.h>
#endif
#include "batchdriver.h"
#include "flowconditions.h"
#include <QFile>
#include "guimainwindow.h"
#include "blenderreader.h"
#include "stlreader.h"
#include "objreader.h"
#include "surfacemesher.h"
#include "simplefoamwriter.h"
#include "foamwriter.h"
#include "dualiser.h"
#include "dnmwriter.h"
#include "createdualmesh.h"
#include "facemeshgrid.h"
#include "volumemesher.h"
#include "correctsurfaceorientation.h"
#include "surfacehealthreport.h"
#include "fillholes.h"
#include "surfacerepair.h"
#include "farfieldbox.h"
#include <cmath>
#include "deletecells.h"
#include "meshpartition.h"
#include "volumedefinition.h"
#include "error.h"

#include <QDir>
#include <QFileInfo>
#include <QElapsedTimer>
#include <cstring>
#include <unordered_map>
#include <iostream>

BatchDriver::Options::Options()
{
  output_dir         = ".";
  surface_iterations = SurfaceAlgorithm::defaultMaxIterations();
  fluctuation_limit  = SurfaceMesher::defaultFluctuationLimit();
  change_limit       = SurfaceMesher::defaultChangeLimit();
  smooth_steps       = 2;
  delaunay_sweeps    = 1;
  create_layer       = true;
  create_tets        = true;
  node_types         = false;
  save_intermediate  = true;
  save_each_iteration = false;
  layer              = "";       // empty: the method stored in the case (engrid/volume/settings), shell if there is none
  march              = "";       // empty: the direction stored in the case (engrid/volume/settings), auto if there is none
  surface_from_case  = false;
  export_only        = false;
  dual               = "none";
  dual_feature_angle = 30.0;
  dual_split         = true;
  dual_split_concave = false;
  dual_top_split     = 0;
  dual_validate      = true;
  dual_merge_thin    = 0.0;
  dual_merge_measure = "thickness";
  dual_merge_top     = 0.0;
  dual_unsplit_open  = true;
  dnm_file           = "";
  dual_in_place      = false;
  tet_passes         = 2;
  tet_mode           = "refine";
  tet_refine_quality = 1.6;
  flow_text          = "";
  flow_only          = false;
  fill_holes         = 0;
  farfield_box       = "";
  thin_factor        = 1.0;
  repair             = false;
  repair_voxel       = 0;
}

BatchDriver::BatchDriver(const Options &opt)
{
  m_FarFieldCode = 0;
  m_Opt = opt;
}

QString BatchDriver::usageText()
{
  QString txt;
  txt += "usage: engrid --batch GEOMETRY SETTINGS [options]\n";
  txt += "       engrid --batch --from-case CASE.egc [options]\n";
  txt += "  GEOMETRY   surface geometry to import: .begc (Blender export), .obj (Wavefront; an object named *_thin gets a rule per component) or .stl\n";
  txt += "  SETTINGS   enGrid case XML (.egc or .xml) holding the surface and boundary layer settings\n";
  txt += "  CASE.egc   a case saved from the GUI (or an intermediate case of a batch run): its surface mesh is used as is,\n";
  txt += "             import and surface meshing are skipped, the chain starts with the boundary layer\n";
  txt += "options:\n";
  txt += "  --out DIR                 output directory (default: .); the mesh goes to DIR/constant/polyMesh\n";
  txt += "  --name NAME               base name of the intermediate .egc files (default: geometry base name)\n";
  txt += "  --surface-iterations N    at most N surface mesher iterations (default 30); the stop criterion ends the mesher earlier: the first\n";
  txt += "                            iteration whose fluctuation ratio max(inserted, deleted)/nodes and |change ratio| |inserted - deleted|/nodes\n";
  txt += "                            are at or below the two limits\n";
  txt += "  --fluctuation-limit PCT   limit of the fluctuation ratio, percent (default 2)\n";
  txt += "  --change-limit PCT        limit of |change ratio|, percent (default 0.5; 0 = stop only when nothing is inserted or deleted)\n";
  txt += "  --smooth-steps N          smoothing steps per iteration (default 2)\n";
  txt += "  --delaunay-sweeps N       Delaunay sweeps (default 1)\n";
  txt += "  --surface                 --from-case only: run the surface mesher on the loaded mesh before the layer\n";
  txt += "  --no-layer                skip the prismatic boundary layer\n";
  txt += "  --node-types              stop after the layer's node classification: NAME_types.egc carries node_layer_type (1 normal, 2 edge, 3 corner) and node_feature_edges, shell_layer_margins.vtp the details\n";
  txt += "  --export-only             --from-case with a saved NAME_volume.egc: keep its volume cells and run the export stage alone (another --dual rule or merge setting);\n";
  txt += "                            with a saved NAME_dual.egc and no --dual: the dual is written as it is (the dual options have no effect)\n";
  txt += "  --no-tets                 skip the TetGen volume fill\n";
  txt += "  --no-save                 do not write the intermediate .egc cases\n";
  txt += "  --fill-holes [N]          close every rim of open edges with at most N edges (default 100) by ear clipping in its mean plane\n";
  txt += "                            right after the import; the triangles take the rim's boundary code; longer rims stay open and are refused\n";
  txt += "  --thin-factor F           edge length of an OBJ object named *_thin = F x the smallest extent of its tight bounding box, per\n";
  txt += "                            connected component (default 1.0); the rules are appended to the surface mesh rules\n";
  txt += "  --repair [H]              the repair stage after the import: shells classified by level sets of voxel H (default the bounding\n";
  txt += "                            box diagonal / 3000), overlapping shells united exactly, faces buried in another shell removed and the\n";
  txt += "                            rims stitched into one shared polyline, every code split at its feature edges; shells with buried\n";
  txt += "                            faces are remeshed with the case's settings first; the health report certifies the result\n";
  txt += "  --farfield-box SPEC       add a far-field box 'farfield' around the imported body: SPEC = F (half-size F x the body's largest extent\n";
  txt += "                            on every side, centred on its bounding box) or xmin,xmax,ymin,ymax,zmin,zmax; the box is ticked for the\n";
  txt += "                            surface mesher, every shell inside it is wound with its normals into the solid\n";
  txt += "  --save-iterations         write a case after every surface mesher iteration (diagnosis)\n";
  txt += "  --layer shell|classical   the prism layer: on a level-set shell, divided into layers (the parameters of the boundary\n";
  txt += "                            layer tab, stored in the case), or the classical marching layer; default: the setting of the case, shell if none\n";
  txt += "  --march auto|A|B          side of the wall faces the classical layer grows into: auto = into the volume enclosed by the closed\n";
  txt += "                            surface, A = green side, B = yellow side (normal/reverse accepted: reverse = A); default: the\n";
  txt += "                            setting of the case (mesh parameters, tab volume), auto if there is none\n";
  txt += "  --dual none|polymesh|full dualise the volume mesh before the export: polymesh = the existing PolyMesh dual\n";
  txt += "                            (tets dualised, prisms kept; the baseline), full = the one-go Dualiser (every node a\n";
  txt += "                            polyhedron, prism columns split per side at feature edges -- sharp edges and borders of boundary codes --, validated)\n";
  txt += "  --dual-feature-angle DEG  feature angle of the dualiser: cap splitting and prism column split (default 30)\n";
  txt += "  --dual-no-split           --dual full without the prism column split (A/B)\n";
  txt += "  --dual-split-concave      --dual full: split concave dual polygons into convex pieces (experimental)\n";
  txt += "  --dnm FILE                write DrNUM's native mesh file (.dnm, HDF5) beside the polyMesh: the one-go dual with --dual full\n";
  txt += "                            (its concave faces whole), else the volume grid as it is -- the solver reads it directly;\n";
  txt += "                            not with --dual polymesh (usage error), unless --dual-in-place has made the grid the one-go dual; the cells are\n";
  txt += "                            renumbered for the solver (cells sharing a face close in index), /mesh/cells/mesh_cell holds their numbers in the polyMesh beside it\n";
  txt += "  --dual-in-place           replace the volume grid by its one-go dual (polyhedra) before the export\n";
  txt += "                            (the GUI's \"Create dual mesh (in place)\"; the dual is saved as NAME_dual.egc)\n";
  txt += "  --tet-passes N            TetGen passes (default 2: the second pass refines against the first as background mesh)\n";
  txt += "  --tet-refine-quality Q    radius-edge bound of the passes after the first (default 1.6; 0 = none, the volume bounds alone);\n";
  txt += "                            the first pass keeps 1.2; at 1.2 the rounds cascade in channels narrower than the tets\n";
  txt += "  --tet-mode refine|background  passes after the first: refine the existing tets in place with per-tetrahedron volume\n";
  txt += "                            bounds from the sources (default) or remesh against the previous mesh as background (the old scheme)\n";
  txt += "  --dual-no-validate        --dual full without the validation pass (closure, volumes, sub-tets)\n";
  txt += "  --dual-merge-thin F       --dual full: a layer cell thinner (volume / largest face) than F x the thickest of its lateral neighbours\n";
  txt += "                            at the same level is merged with the cells above it in its column until the group is not (default 0 = off;\n";
  txt += "                            FinTest 2026-11-04: the sector cells of a knife column are 0.4 .. 0.7 x, regular cells never below 0.63 x)\n";
  txt += "  --dual-merge-measure thickness|volume  what --dual-merge-thin compares (default thickness; by volume regular cells scatter to 0.15 x)\n";
  txt += "  --dual-keep-open-sectors  --dual full without the unsplit fallback: by default a split node one of whose sector cells is open or has no\n";
  txt += "                            positive volume keeps one cell for all its sectors (TP1078: the four open cells at two column tops of a step)\n";
  txt += "  --dual-merge-top R        --dual full: a column's last layer cell whose largest neighbour above it (tets) holds more than R x its volume\n";
  txt += "                            is merged with the cells below it until the ratio holds (default 0 = off; FinTest: knife tops 2.7 x median, up to 90)\n";
  txt += "  --dual-top-split auto|faces|tets  how the prism column split ends at the layer top: faces = the top node gets a cell in the tets,\n";
  txt += "                            tets = the split continues into the tets by the side of the column; auto (default) = faces on a layer\n";
  txt += "                            without steps, tets where columns of different layer counts meet\n";
  txt += "  --flow TEXT               flow conditions (docs/reference/flow-conditions.md): lines \"key = value\" separated by ';', or @FILE; e.g.\n";
  txt += "                            \"altitude = 10000; mach = 2; yplus = 1; reference.body.length = 1.2; reference.body.patches = wall\";\n";
  txt += "                            overlaid on the case's engrid/flow section (a quantity named here is an input, 'derived' unticks one),\n";
  txt += "                            solved, printed and stored in the written cases; alone, without GEOMETRY/CASE, printed only\n";
  txt += "exit codes: 0 success, 1 usage error, 2 a stage failed\n";
  return txt;
}

bool BatchDriver::parseArguments(const QStringList &args, Options &opt, QString &error)
{
  QStringList positional;
  for (int i = 0; i < args.size(); ++i) {
    QString a = args[i];
    auto need_value = [&](QString &value) -> bool {
      if (i + 1 >= args.size()) {
        error = "option " + a + " needs a value";
        return false;
      }
      value = args[++i];
      return true;
    };
    QString v;
    if (a == "--from-case") {
      if (!need_value(v)) return false;
      opt.case_file = v;
    } else if (a == "--out") {
      if (!need_value(v)) return false;
      opt.output_dir = v;
    } else if (a == "--name") {
      if (!need_value(v)) return false;
      opt.case_name = v;
    } else if (a == "--surface-iterations") {
      if (!need_value(v)) return false;
      opt.surface_iterations = v.toInt();
    } else if (a == "--fluctuation-limit") {
      if (!need_value(v)) return false;
      bool ok;
      opt.fluctuation_limit = v.toDouble(&ok);
      if (!ok || opt.fluctuation_limit < 0) {
        error = "--fluctuation-limit expects a percentage >= 0";
        return false;
      }
    } else if (a == "--change-limit") {
      if (!need_value(v)) return false;
      bool ok;
      opt.change_limit = v.toDouble(&ok);
      if (!ok || opt.change_limit < 0) {
        error = "--change-limit expects a percentage >= 0";
        return false;
      }
    } else if (a == "--smooth-steps") {
      if (!need_value(v)) return false;
      opt.smooth_steps = v.toInt();
    } else if (a == "--delaunay-sweeps") {
      if (!need_value(v)) return false;
      opt.delaunay_sweeps = v.toInt();
    } else if (a == "--layer") {
      if (!need_value(v)) return false;
      if (v != "shell" && v != "classical") {
        error = "--layer expects shell or classical";
        return false;
      }
      opt.layer = v;
    } else if (a == "--march") {
      if (!need_value(v)) return false;
      if (v != "auto" && v != "A" && v != "B" && v != "normal" && v != "reverse") {
        error = "--march expects auto, A or B (normal/reverse)";
        return false;
      }
      opt.march = v;
    } else if (a == "--dual") {
      if (!need_value(v)) return false;
      if (v != "none" && v != "polymesh" && v != "full") {
        error = "--dual expects none, polymesh or full";
        return false;
      }
      opt.dual = v;
    } else if (a == "--dual-feature-angle") {
      if (!need_value(v)) return false;
      opt.dual_feature_angle = v.toDouble();
    } else if (a == "--dual-no-split") {
      opt.dual_split = false;
    } else if (a == "--dual-split-concave") {
      opt.dual_split_concave = true;
    } else if (a == "--tet-mode") {
      if (!need_value(v)) return false;
      if (v != "background" && v != "refine") {
        error = "--tet-mode expects background or refine";
        return false;
      }
      opt.tet_mode = v;
    } else if (a == "--tet-refine-quality") {
      if (!need_value(v)) return false;
      bool ok = false;
      opt.tet_refine_quality = v.toDouble(&ok);
      if (!ok || opt.tet_refine_quality < 0) {
        error = "--tet-refine-quality expects a number >= 0";
        return false;
      }
    } else if (a == "--tet-passes") {
      if (!need_value(v)) return false;
      opt.tet_passes = v.toInt();
      if (opt.tet_passes < 1) {
        error = "--tet-passes must be >= 1";
        return false;
      }
    } else if (a == "--dual-no-validate") {
      opt.dual_validate = false;
    } else if (a == "--dual-merge-thin") {
      if (!need_value(v)) return false;
      bool ok = false;
      opt.dual_merge_thin = v.toDouble(&ok);
      if (!ok || opt.dual_merge_thin < 0 || opt.dual_merge_thin >= 1) {
        error = "--dual-merge-thin expects a fraction in [0, 1)";
        return false;
      }
    } else if (a == "--dual-merge-measure") {
      if (!need_value(v)) return false;
      if (v != "volume" && v != "thickness") {
        error = "--dual-merge-measure expects thickness or volume";
        return false;
      }
      opt.dual_merge_measure = v;
    } else if (a == "--dual-keep-open-sectors") {
      opt.dual_unsplit_open = false;
    } else if (a == "--dual-merge-top") {
      if (!need_value(v)) return false;
      bool ok = false;
      opt.dual_merge_top = v.toDouble(&ok);
      if (!ok || opt.dual_merge_top < 0) {
        error = "--dual-merge-top expects a ratio >= 0";
        return false;
      }
    } else if (a == "--dual-top-split") {
      if (!need_value(v)) return false;
      if (v != "faces" && v != "tets") {
        error = "--dual-top-split expects auto, faces or tets";
        return false;
      }
      opt.dual_top_split = (v == "faces") ? 1 : ((v == "tets") ? 2 : 0);
    } else if (a == "--surface") {
      opt.surface_from_case = true;
    } else if (a == "--no-layer") {
      opt.create_layer = false;
    } else if (a == "--no-tets") {
      opt.create_tets = false;
    } else if (a == "--export-only") {
      opt.export_only = true;
    } else if (a == "--dnm") {
      if (!need_value(v)) return false;
      if (v.isEmpty()) {
        error = "--dnm expects a file name";
        return false;
      }
      opt.dnm_file = v;
    } else if (a == "--dual-in-place") {
      opt.dual_in_place = true;
    } else if (a == "--node-types") {
      opt.node_types = true;
    } else if (a == "--save-iterations") {
      opt.save_each_iteration = true;
    } else if (a == "--no-save") {
      opt.save_intermediate = false;
    } else if (a == "--fill-holes") {
      opt.fill_holes = 100;
      if (i + 1 < args.size() && !args[i + 1].startsWith("-")) {
        bool ok = false;
        int n = args[i + 1].toInt(&ok);
        if (ok && n > 0) {
          opt.fill_holes = n;
          ++i;
        }
      }
    } else if (a == "--farfield-box") {
      if (!need_value(v)) return false;
      opt.farfield_box = v;
    } else if (a == "--repair") {
      opt.repair = true;
      opt.repair_voxel = 0;
      if (i + 1 < args.size() && !args[i + 1].startsWith("-")) {
        bool ok = false;
        double h = args[i + 1].toDouble(&ok);
        if (ok && h > 0) {
          opt.repair_voxel = h;
          ++i;
        }
      }
    } else if (a == "--thin-factor") {
      if (!need_value(v)) return false;
      bool ok = false;
      opt.thin_factor = v.toDouble(&ok);
      if (!ok || opt.thin_factor <= 0) {
        error = "--thin-factor: expected a positive number, got " + v;
        return false;
      }
    } else if (a == "--flow") {
      if (!need_value(v)) return false;
      if (v.startsWith("@")) {
        QFile file(v.mid(1));
        if (!file.open(QIODevice::ReadOnly | QIODevice::Text)) {
          error = "--flow: cannot read " + v.mid(1);
          return false;
        }
        v = QString::fromUtf8(file.readAll());
      }
      opt.flow_text += v + "\n";
    } else if (a.startsWith("-")) {
      error = "unknown option " + a;
      return false;
    } else {
      positional << a;
    }
  }
  if (!opt.case_file.isEmpty()) {
    if (!positional.isEmpty()) {
      error = "--from-case takes no GEOMETRY/SETTINGS arguments (the case carries the surface mesh and the settings)";
      return false;
    }
    if (opt.case_name.isEmpty()) {
      opt.case_name = QFileInfo(opt.case_file).completeBaseName();
    }
  } else if (positional.isEmpty() && !opt.flow_text.isEmpty()) {
    opt.flow_only = true;
  } else {
    if (positional.size() != 2) {
      error = "expected GEOMETRY and SETTINGS (or --from-case CASE.egc)";
      return false;
    }
    opt.geometry_file = positional[0];
    opt.settings_file = positional[1];
    if (opt.case_name.isEmpty()) {
      opt.case_name = QFileInfo(opt.geometry_file).completeBaseName();
    }
  }
  if (opt.surface_iterations < 1) {
    error = "--surface-iterations must be >= 1";
    return false;
  }
  if (!opt.dnm_file.isEmpty() && opt.dual == "polymesh" && !opt.dual_in_place) {
    // the export branch of the PolyMesh dual writes the polyMesh only (the writer keeps its PolyMesh to itself); it
    // took --dnm, wrote no file and said nothing. Refused here until that branch writes one; exportPolyMesh guards too.
    error = "--dnm is not written with --dual polymesh (use --dual full, --dual-in-place or no --dual)";
    return false;
  }
  return true;
}

QString BatchDriver::caseFile(QString suffix)
{
  return QDir(m_Opt.output_dir).absoluteFilePath(m_Opt.case_name + "_" + suffix + ".egc");
}

void BatchDriver::printGridSummary(QString stage)
{
  vtkUnstructuredGrid *grid = GuiMainWindow::pointer()->getGrid();
  int n_tet = 0, n_pri = 0, n_hex = 0, n_pyr = 0, n_pol = 0, n_tri = 0, n_qua = 0, n_pgn = 0, n_oth = 0;
  for (vtkIdType id_cell = 0; id_cell < grid->GetNumberOfCells(); ++id_cell) {
    switch (grid->GetCellType(id_cell)) {
      case VTK_TETRA:      ++n_tet; break;
      case VTK_WEDGE:      ++n_pri; break;
      case VTK_HEXAHEDRON: ++n_hex; break;
      case VTK_PYRAMID:    ++n_pyr; break;
      case VTK_POLYHEDRON: ++n_pol; break;
      case VTK_TRIANGLE:   ++n_tri; break;
      case VTK_QUAD:       ++n_qua; break;
      case VTK_POLYGON:    ++n_pgn; break;
      default:             ++n_oth; break;
    }
  }
  cout << "[batch] " << qPrintable(stage) << ": "
       << grid->GetNumberOfPoints() << " nodes, "
       << n_tet << " tetras, " << n_pri << " prisms, " << n_hex << " hexas, " << n_pyr << " pyramids, " << n_pol << " polyhedra, "
       << n_tri << " triangles, " << n_qua << " quads, " << n_pgn << " polygons";
  if (n_oth > 0) {
    cout << ", " << n_oth << " other cells";
  }
  cout << endl;
}

void BatchDriver::saveCase(QString suffix)
{
  if (!m_Opt.save_intermediate) {
    return;
  }
  QString file_name = caseFile(suffix);
  GuiMainWindow::pointer()->saveAs(file_name, false);
  cout << "[batch] saved " << qPrintable(file_name) << endl;
}

void BatchDriver::importGeometry()
{
  GuiMainWindow *mw = GuiMainWindow::pointer();
  QFileInfo file_info(m_Opt.geometry_file);
  if (!file_info.exists()) {
    EG_ERR_RETURN("geometry file not found: " + m_Opt.geometry_file);
  }
  QString ext = file_info.suffix().toLower();
  if (ext == "begc") {
    BlenderReader reader;
    reader.setFileName(file_info.absoluteFilePath());
    reader();
  } else if (ext == "obj") {
    ObjReader reader;
    reader.setFileName(file_info.absoluteFilePath());
    reader.setThinFactor(m_Opt.thin_factor);
    reader();
    m_ThinRules  = reader.thinRules();
    m_ThinRecord = reader.thinRecord();
  } else if (ext == "stl") {
    StlReader reader;
    reader.setFileName(file_info.absoluteFilePath());
    reader.setTolerance(1e-10);
    reader();
  } else {
    EG_ERR_RETURN("unsupported geometry format '" + ext + "' (expected .begc, .obj or .stl)");
  }
  if (mw->getGrid()->GetNumberOfCells() == 0) {
    EG_ERR_RETURN("no cells imported from " + m_Opt.geometry_file);
  }
  mw->updateBoundaryCodes(true);
  //
  // the repair building blocks asked for on the command line, on the imported surface before anything reads it
  //
  if (m_Opt.fill_holes > 0) {
    FillHoles fill;
    fill.setGrid(mw->getGrid());
    fill.setMaxLoopEdges(m_Opt.fill_holes);
    fill();
  }
  if (!m_Opt.farfield_box.isEmpty() && !m_Opt.repair) {
    addFarFieldBox();   // with a repair the box comes after it (its level set would be the largest by far and tells nothing)
  }
  m_ImportedNames.clear();
  foreach (int bc, mw->getAllBoundaryCodes()) {
    m_ImportedNames[bc] = mw->getBC(bc).getName();
  }
  cout << "[batch] imported boundary codes:" << endl;
  foreach (int bc, m_ImportedNames.keys()) {
    cout << "        " << bc << " " << qPrintable(m_ImportedNames[bc]) << endl;
  }
  if (m_Opt.repair) {
    // measured, not gated: the repair stage is what the defects below are for; the gate comes after it (orient stage)
    QMap<int, QString> names;
    foreach (int bc, mw->getAllBoundaryCodes()) {
      names[bc] = mw->getBC(bc).getName();
    }
    cout << "[batch] the health of the imported surface before the repair:" << endl;
    m_Health.run(mw->getGrid(), names);
    m_Health.print();
  }
  printGridSummary("import");
}

void BatchDriver::addFarFieldBox()
{
  GuiMainWindow *mw = GuiMainWindow::pointer();
  FarFieldBox box;
  box.setGrid(mw->getGrid());
  QStringList parts = m_Opt.farfield_box.split(",");
  if (parts.size() == 6) {
    vec3_t x_min, x_max;
    bool ok = true, ok1;
    for (int d = 0; d < 3; ++d) {
      x_min[d] = parts[2*d].toDouble(&ok1);     ok = ok && ok1;
      x_max[d] = parts[2*d + 1].toDouble(&ok1); ok = ok && ok1;
    }
    if (!ok) {
      EG_ERR_RETURN("--farfield-box: expected F or xmin,xmax,ymin,ymax,zmin,zmax, got " + m_Opt.farfield_box);
    }
    box.setBounds(x_min, x_max);
  } else {
    bool ok = false;
    double f = m_Opt.farfield_box.toDouble(&ok);
    if (!ok || f <= 0.5) {
      EG_ERR_RETURN("--farfield-box: expected a factor above 0.5 or xmin,xmax,ymin,ymax,zmin,zmax, got " + m_Opt.farfield_box);
    }
    box.setFactor(f);
  }
  box();
  m_FarFieldCode = box.boundaryCode();
  mw->updateBoundaryCodes(true);
  if (!m_ImportedNames.isEmpty()) {
    m_ImportedNames[m_FarFieldCode] = mw->getBC(m_FarFieldCode).getName();
  }
}

void BatchDriver::loadCase()
{
  // the GUI workflow: set up the case, mesh the surface, inspect, save -- then batch from here
  GuiMainWindow *mw = GuiMainWindow::pointer();
  QFileInfo file_info(m_Opt.case_file);
  if (!file_info.exists()) {
    EG_ERR_RETURN("case file not found: " + m_Opt.case_file);
  }
  if (file_info.suffix().toLower() != "egc") {
    EG_ERR_RETURN("--from-case expects an enGrid case file (.egc): " + m_Opt.case_file);
  }
  if (!QFileInfo(file_info.absoluteFilePath() + ".vtu").exists()) {
    EG_ERR_RETURN("the case has no grid file: " + file_info.absoluteFilePath() + ".vtu");
  }
  mw->open(file_info.absoluteFilePath(), false);   // grid, settings XML, boundary conditions, .geo.vtu projection surface
  vtkUnstructuredGrid *grid = mw->getGrid();
  if (grid->GetNumberOfCells() == 0) {
    EG_ERR_RETURN("the case holds no cells: " + m_Opt.case_file);
  }
  int num_surface = 0, num_volume = 0;
  for (vtkIdType id_cell = 0; id_cell < grid->GetNumberOfCells(); ++id_cell) {
    if (isSurface(id_cell, grid)) ++num_surface; else ++num_volume;
  }
  if (num_surface == 0) {
    EG_ERR_RETURN("the case holds no surface cells: " + m_Opt.case_file);
  }
  if (num_volume > 0) {
    cout << "[batch] note: the case holds " << num_volume << " volume cells; " << (m_Opt.export_only ? "they are exported as they are (--export-only)" : "they are discarded before the layer is built") << endl;
  } else if (m_Opt.export_only) {
    EG_ERR_RETURN("--export-only needs a case with volume cells (a saved NAME_volume.egc): " + m_Opt.case_file);
  }
  if (mw->getXmlSection("engrid/blayer/settings").trimmed().isEmpty()) {
    EG_ERR_RETURN("the case has no boundary layer settings (engrid/blayer/settings)");
  }
  mw->updateBoundaryCodes(true);
  cout << "[batch] case loaded from " << qPrintable(file_info.absoluteFilePath())
       << (mw->checkCadInterfaces() ? " (with its projection surface)" : " (no .geo.vtu -- the surface mesh itself is the projection surface)") << endl;
  cout << "[batch] boundary codes:" << endl;
  foreach (int bc, mw->getAllBoundaryCodes()) {
    cout << "        " << bc << " " << qPrintable(mw->getBC(bc).getName()) << endl;
  }
  printGridSummary("case");
}

void BatchDriver::orientSurface()
{
  // Imported surfaces are not necessarily oriented consistently (the Blender export of the test
  // shape has its outlet reversed and its body parts opposite to the nose). Everything downstream --
  // the layer's marching direction, the TetGen exterior test, the volume orientation of the export --
  // assumes one consistent orientation with the normals pointing out of the fluid.
  GuiMainWindow *mw = GuiMainWindow::pointer();
  vtkUnstructuredGrid *grid = mw->getGrid();
  {
    CorrectSurfaceOrientation corr;
    corr.setGrid(grid);
    corr();
  }
  //
  // The health of the geometry, measured here, before anything is built on it (a stray node crashes the CAD
  // interface below, a hole surfaces at the export, a T-junction in the layer -- measured 2026-11-09).
  // A defect the chain cannot survive ends the run with the defect's name and the fix; what is handled is noted.
  //
  {
    QMap<int, QString> names;
    foreach (int bc, mw->getAllBoundaryCodes()) {
      names[bc] = mw->getBC(bc).getName();
    }
    m_Health.run(grid, names);
    m_Health.print();
    if (!m_Health.fatal().isEmpty()) {
      EG_ERR_RETURN("the geometry has " + QString::number(m_Health.fatal().size()) + " defect(s) the chain cannot survive (see the [health] lines above):\n  "
                    + m_Health.fatal().join("\n  "));
    }
  }
  //
  // Orientation per shell: with two or more closed shells the largest is the far field and points outward, every
  // shell inside it points into its solid (out of the fluid). The old rule flipped everything by the sign of the
  // total volume, which is blind to an inner shell wound the wrong way (the body-outward launcher: total 40507.4
  // instead of 40492.6, "normals point out of the fluid" said the log, the classical layer marched into the body).
  //
  if (m_Health.numClosedShells() >= 2 && m_Health.numInconsistentEdges() == 0) {
    int outer = m_Health.outerShell();
    QVector<SurfaceHealthReport::Shell> shells = m_Health.shells();
    int num_reversed_shells = 0;
    vtkIdType num_reversed_faces = 0;
    for (int s = 0; s < shells.size(); ++s) {
      if (!shells[s].closed()) {
        continue;
      }
      bool wrong = (s == outer) ? (shells[s].volume < 0) : (shells[s].volume > 0);
      if (wrong) {
        foreach (vtkIdType id_cell, shells[s].faces) {
          grid->GetCells()->ReverseCellAtId(id_cell);
        }
        ++num_reversed_shells;
        num_reversed_faces += shells[s].faces.size();
        QStringList names;
        foreach (int bc, shells[s].codes) {
          names << mw->getBC(bc).getName();
        }
        cout << "[batch] shell {" << qPrintable(names.join(", ")) << "} wound " << (s == outer ? "inward" : "outward (normals into the fluid)")
             << ": its " << shells[s].faces.size() << " faces are reversed" << endl;
      }
    }
    if (num_reversed_shells > 0) {
      grid->Modified();
    }
    double volume, openness;
    surfaceVolumeAndOpenness(grid, volume, openness);
    cout << "[batch] surface orientation made consistent per shell (" << m_Health.numClosedShells() << " closed shells, " << num_reversed_shells
         << " reversed); enclosed volume " << volume << " (normals point out of the fluid)" << endl;
    if (!mw->checkCadInterfaces()) {
      mw->storeCadInterfaces(true);
    }
    return;
  }
  double volume, openness;
  surfaceVolumeAndOpenness(grid, volume, openness);
  if (openness > 1e-3) {
    cout << "[batch] WARNING: the surface is not closed (openness " << openness << "); orientation made consistent, global direction left as imported" << endl;
  } else {
    if (volume < 0) {
      for (vtkIdType id_cell = 0; id_cell < grid->GetNumberOfCells(); ++id_cell) {
        if (isSurface(id_cell, grid)) {
          grid->GetCells()->ReverseCellAtId(id_cell);
        }
      }
      grid->Modified();
      surfaceVolumeAndOpenness(grid, volume, openness);
    }
    cout << "[batch] surface orientation made consistent; enclosed volume " << volume << " (normals point out of the fluid)" << endl;
  }
  if (!mw->checkCadInterfaces()) {
    mw->storeCadInterfaces(true);
  }
}

void BatchDriver::loadSettings()
{
  GuiMainWindow *mw = GuiMainWindow::pointer();
  QFileInfo file_info(m_Opt.settings_file);
  if (!file_info.exists()) {
    EG_ERR_RETURN("settings file not found: " + m_Opt.settings_file);
  }
  if (!mw->loadSettingsXml(file_info.absoluteFilePath())) {
    EG_ERR_RETURN("cannot read settings file: " + m_Opt.settings_file);
  }
  if (mw->getXmlSection("engrid/bc").trimmed().isEmpty()) {
    // settings without boundary definitions: keep the imported names, all patches
    cout << "[batch] settings carry no boundary conditions -- keeping the imported patch names" << endl;
    foreach (int bc, m_ImportedNames.keys()) {
      mw->setBC(bc, BoundaryCondition(m_ImportedNames[bc], "patch", bc));
    }
  }
  mw->updateBoundaryCodes(true);
  QStringList problems;
  foreach (int bc, m_ImportedNames.keys()) {
    QString name = mw->getBC(bc).getName();
    if (name != m_ImportedNames[bc]) {
      problems << QString("code %1: geometry '%2', settings '%3'").arg(bc).arg(m_ImportedNames[bc]).arg(name);
    }
  }
  if (!problems.isEmpty()) {
    EG_ERR_RETURN("boundary names in the settings do not match the imported geometry:\n" + problems.join("\n"));
  }
  if (mw->getXmlSection("engrid/surface/settings").trimmed().isEmpty()) {
    EG_ERR_RETURN("settings file has no engrid/surface/settings section");
  }
  if (m_FarFieldCode > 0) {
    // the settings were written for the geometry without the box: its code is ticked for the surface mesher here
    tickSurfaceCodes(QList<int>() << m_FarFieldCode);
  }
  //
  // Units: the settings' edge lengths against the geometry's size. A file in millimetres with settings in metres
  // asks for a surface mesh of billions of triangles -- the mesher would run for days (measured 2026-11-09).
  // The estimate is the total area over the area of an equilateral triangle of the maximal edge length; the
  // refusal names the ratio and the fix. Only the batch knows the settings this early; the GUI sees them later.
  //
  if (m_Health.totalArea() > 0 && m_Health.boundingBoxDiagonal() > 0) {
    QString buffer = mw->getXmlSection("engrid/surface/settings").replace("\n", " ");
    QTextStream in(&buffer, QIODevice::ReadOnly);
    QString token;
    in >> token;
    double max_edge = 0;
    if (token == "v2") {
      in >> max_edge;
    } else {
      max_edge = token.toDouble();
    }
    if (max_edge > 0) {
      double triangles = m_Health.totalArea()/(0.25*sqrt(3.0)*max_edge*max_edge);
      double ratio     = m_Health.boundingBoxDiagonal()/max_edge;
      cout << "[batch] units: bounding box diagonal " << m_Health.boundingBoxDiagonal() << " = " << ratio << " x the maximal edge length " << max_edge
           << "; the surface needs at least " << QString::number(triangles, 'g', 3).toStdString() << " triangles at that length" << endl;
      if (triangles > 1e8) {
        EG_ERR_RETURN(QString("the maximal edge length %1 asks for about %2 surface triangles on a geometry whose bounding box diagonal is %3 "
                              "(%4 x the edge length) -- the geometry is probably in millimetres while the settings are in metres (or the edge "
                              "length is a typo); scale the geometry or the settings")
                      .arg(max_edge).arg(QString::number(triangles, 'g', 3)).arg(m_Health.boundingBoxDiagonal()).arg(QString::number(ratio, 'g', 3)));
      }
    }
  }
  if (!m_ThinRules.isEmpty()) {
    // the settings replaced the case's XML: the rules of the thin objects go in again, after the settings' own rules
    QString rules = mw->getXmlSection("engrid/surface/rules");
    if (!rules.trimmed().isEmpty() && !rules.endsWith("\n")) {
      rules += "\n";
    }
    mw->setXmlSection("engrid/surface/rules", rules + m_ThinRules);
    mw->setXmlSection("engrid/repair/thin", m_ThinRecord);
    cout << "[batch] rules of the thin objects (factor " << m_Opt.thin_factor << "):" << endl;
    foreach (QString line, m_ThinRules.split("\n", Qt::SkipEmptyParts)) {
      cout << "        " << qPrintable(line) << endl;
    }
  }
  // the feature tree was built at the import, before the settings were known
  mw->updateFeatureTree();
  cout << "[batch] settings loaded from " << qPrintable(m_Opt.settings_file) << " (feature angle " << mw->featureAngle() << " deg)" << endl;
}

void BatchDriver::tickSurfaceCodes(const QList<int> &codes)
{
  SurfaceRepair::tickSurfaceCodes(codes);
}

void BatchDriver::createSurfaceMesh()
{
  runSurfaceMesher("");
  printGridSummary("surface mesh");
}

void BatchDriver::runSurfaceMesher(QString what)
{
  // one mesher per iteration, so that the summary and the optional case go out after every iteration; SurfaceMesher's stop
  // criterion is asked of each single-iteration run, the iteration count is the guard
  QString tag = what.isEmpty() ? QString("") : what + ": ";
  cout << "[batch] " << qPrintable(tag) << "surface mesher: at most " << m_Opt.surface_iterations << " iterations, stop when the fluctuation ratio <= "
       << m_Opt.fluctuation_limit << "% and |change ratio| <= " << m_Opt.change_limit << "%" << endl;
  for (int iter = 1; ; ++iter) {
    SurfaceMesher mesher;
    mesher.setGrid(GuiMainWindow::pointer()->getGrid());
    mesher.setMaxNumIterations(1);
    mesher.setNumSmoothSteps(m_Opt.smooth_steps);
    mesher.setNumDelaunaySweeps(m_Opt.delaunay_sweeps);
    mesher.setFluctuationLimit(m_Opt.fluctuation_limit);
    mesher.setChangeLimit(m_Opt.change_limit);
    mesher.setDeleteNodes(true);
    mesher.setInsertNodes(true);
    mesher();
    printGridSummary(tag + QString("surface mesh after iteration %1").arg(iter));
    if (m_Opt.save_each_iteration && what.isEmpty()) {
      saveCase(QString("surface_iter%1").arg(iter));
    }
    QString ratios = QString("fluctuation ratio %1%, change ratio %2%").arg(mesher.lastFluctuationRatio(), 0, 'f', 2).arg(mesher.lastChangeRatio(), 0, 'f', 2);
    if (mesher.converged()) {
      cout << "[batch] " << qPrintable(tag) << "surface mesh converged after " << iter << " iteration(s) (" << qPrintable(ratios) << ")" << endl;
      break;
    }
    if (iter >= m_Opt.surface_iterations) {
      cout << "[batch] " << qPrintable(tag) << "surface mesh: maximum of " << iter << " iterations reached without the stop criterion (" << qPrintable(ratios) << ")" << endl;
      break;
    }
  }
}

void BatchDriver::repairSurface()
{
  GuiMainWindow *mw = GuiMainWindow::pointer();
  SurfaceRepair repair;
  repair.setGrid(mw->getGrid());
  repair.setVoxelSize(m_Opt.repair_voxel);
  repair.setFeatureAngle(mw->featureAngle());
  if (m_FarFieldCode > 0) {
    repair.setExcludedCodes(QSet<int>() << m_FarFieldCode);
  }
  repair.classify();
  saveCase("classified");   // the coarse shapes with the union, the buried faces and the patches under their codes
  //
  // every boundary condition, the new ones (NAME__buried, NAME-p1 ...) and those of the input, ticked for the surface
  // mesher (the repair remeshes every code of a shell), and every rule naming a split code is written once per patch
  // (a prefix rule "NAME*" needs nothing)
  //
  SurfaceRepair::tickSurfaceCodes(mw->getAllBoundaryCodes().values(), true);
  SurfaceRepair::expandRules(repair.splitNames());
  SurfaceRepair::inheritLayerStates(repair.splitNames());
  repair.setRemeshCallback([this](const QString &what) { runSurfaceMesher(what); });
  repair.assemble();
  SurfaceRepair::dropCodes(repair.buriedCodes());
  mw->setXmlSection("engrid/repair/stage", repair.record());
  printGridSummary("repair");
}

void BatchDriver::createBoundaryLayer()
{
  m_Volume.setGrid(GuiMainWindow::pointer()->getGrid());
  if (!m_Opt.layer.isEmpty()) {
    m_Volume.setMethod(VolumeMesher::methodFromName(m_Opt.layer));
  }
  if (!m_Opt.march.isEmpty()) {
    m_Volume.setDirection(VolumeMesher::directionFromName(m_Opt.march));
  }
  m_Volume.setCreateTets(m_Opt.create_tets);   // with the fill to follow the prism layer is kept aside
  m_Volume.createLayer();
  printGridSummary("boundary layer");
}

void BatchDriver::createVolumeMesh()
{
  m_Volume.setGrid(GuiMainWindow::pointer()->getGrid());
  m_Volume.setTetPasses(m_Opt.tet_passes);
  m_Volume.setTetRefineInPlace(m_Opt.tet_mode == "refine");
  m_Volume.setTetRefineQuality(m_Opt.tet_refine_quality);
  m_Volume.createTets();
  printGridSummary(m_Opt.create_layer ? "prisms + tets" : "tetrahedral fill");
}


void BatchDriver::dualInPlace()
{
  // the GUI's "Create dual mesh (in place)": the volume grid becomes the one-go dual (polyhedra plus the boundary
  // polygons); the export then writes that grid through its face-mesh view
  CreateDualMesh op;
  op.setGrid(GuiMainWindow::pointer()->getGrid());
  op.setAllCells();
  op.setFeatureAngle(m_Opt.dual_feature_angle);
  op.setSplitColumns(m_Opt.dual_split);
  op.setTopSplit(m_Opt.dual_top_split);
  op.setValidate(m_Opt.dual_validate);
  op();
  if (m_Opt.dual_validate && !op.valid()) {
    EG_ERR_RETURN("dual in place: the validation failed (open cells, negative volumes or a patch volume mismatch -- see the [dual] report above)");
  }
  printGridSummary("dual in place");
}

void BatchDriver::exportPolyMesh()
{
  QDir out_dir(m_Opt.output_dir);
  if (!out_dir.exists()) {
    if (!QDir().mkpath(out_dir.absolutePath())) {
      EG_ERR_RETURN("cannot create output directory " + out_dir.absolutePath());
    }
  }
  //
  // a grid whose volume cells are all polyhedra is a dual already: made in place in this run, or loaded from a
  // saved NAME_dual.egc. The writer of the primal grid knows no polyhedra (it left the polyMesh without a face),
  // the face-mesh view does. A grid that mixes polyhedra with other volume cells is not taken here.
  //
  bool only_polyhedra = false;
  {
    vtkUnstructuredGrid *grid = GuiMainWindow::pointer()->getGrid();
    vtkIdType num_volume_cells = 0, num_polyhedra = 0;
    for (vtkIdType id_cell = 0; id_cell < grid->GetNumberOfCells(); ++id_cell) {
      if (isVolume(id_cell, grid)) {
        ++num_volume_cells;
        if (grid->GetCellType(id_cell) == VTK_POLYHEDRON) ++num_polyhedra;
      }
    }
    only_polyhedra = num_polyhedra > 0 && num_polyhedra == num_volume_cells;
  }
  if (m_Opt.dual_in_place || (m_Opt.dual == "none" && only_polyhedra)) {
    // the grid is the dual already: its face-mesh view goes to the polyMesh and, with --dnm, to DrNUM's file
    if (!m_Opt.dual_in_place) {
      cout << "[batch] note: the volume cells of the case are polyhedra (a saved dual); they are written as they are, the dual is not validated again" << endl;
    }
    {
      // in a block: the face mesh is freed before the DNM writer builds its own
      GridFaceMesh face_mesh(GuiMainWindow::pointer()->getGrid());
      FoamWriter writer;
      writer.setGrid(GuiMainWindow::pointer()->getGrid());
      writer.setAllCells();
      writer.writeFaceMeshToDirectory(face_mesh, out_dir.absolutePath());
      cout << (m_Opt.dual_in_place ? "[batch] dual (in place) written: " : "[batch] polyhedral grid written: ") << face_mesh.numCells() << " cells, " << face_mesh.numFaces() << " faces, " << face_mesh.totalNumNodes() << " points";
      if (face_mesh.numUnassignedBoundaryFaces() > 0) {
        cout << "; WARNING: " << face_mesh.numUnassignedBoundaryFaces() << " boundary faces without a boundary code (patch " << face_mesh.unassignedCode() << ")";
      }
      cout << endl;
    }
    if (!m_Opt.dnm_file.isEmpty()) {
      DnmWriter dnm;
      dnm.setGrid(GuiMainWindow::pointer()->getGrid());
      dnm.writeGrid(GuiMainWindow::pointer()->getGrid(), m_Opt.dnm_file);
    }
    cout << "[batch] polyMesh written to " << qPrintable(out_dir.absolutePath()) << "/constant/polyMesh (" << qPrintable(FoamWriter::foamFileName(out_dir.absolutePath())) << " for ParaView)" << endl;
    return;
  }
  if (m_Opt.dual == "full") {
    Dualiser dual(GuiMainWindow::pointer()->getGrid(), m_Opt.dual_feature_angle, m_Opt.dual_split);
    dual.setVerbose(true);
    dual.setSplitConcave(m_Opt.dual_split_concave);
    dual.setTopSplit(m_Opt.dual_top_split);
    dual.setMergeThin(m_Opt.dual_merge_thin);
    dual.setMergeByVolume(m_Opt.dual_merge_measure == "volume");
    dual.setMergeTop(m_Opt.dual_merge_top);
    dual.setUnsplitOpenSectors(m_Opt.dual_unsplit_open);
    dual.operate();
    bool valid = m_Opt.dual_validate ? dual.validate() : true;
    FoamWriter writer;
    writer.setGrid(GuiMainWindow::pointer()->getGrid());
    writer.setAllCells();
    writer.writeFaceMeshToDirectory(dual, out_dir.absolutePath());
    if (!m_Opt.dnm_file.isEmpty()) {
      // DrNUM's native file straight from the dual: no polyMesh round trip, no converter, the concave faces whole
      QMap<int, QString> names;
      foreach (int bc, GuiMainWindow::pointer()->getAllBoundaryCodes()) {
        names[bc] = GuiMainWindow::pointer()->getBC(bc).getName();
      }
      DnmWriter::writeFaceMesh(dual, m_Opt.dnm_file, names);
    }
    cout << "[batch] one-go dual written: " << dual.numCells() << " cells, " << dual.numFaces() << " faces, " << dual.totalNumNodes() << " points"
         << (m_Opt.dual_validate ? (valid ? QString(" -- validation passed") + (dual.numResidualFaces() > 0 ? QString(", WARNING: %1 faces with a non-positive sub-tet").arg(dual.numResidualFaces()) : QString("")) : QString(" -- VALIDATION FAILED")) : QString(" (not validated)")).toStdString() << endl;
    if (m_Opt.dual_validate && !valid) {
      // the mesh is written for inspection, but the stage has failed (exit code 2): a dual with open or negative cells is no deliverable
      EG_ERR_RETURN("one-go dual: the validation failed (open cells, negative volumes or a patch volume mismatch -- see the [dual] report above)");
    }
  } else if (m_Opt.dual == "polymesh") {
    // the existing PolyMesh dual: nodes touching tets become polyhedra, prisms/hexes/polyhedra are kept as cells
    if (!m_Opt.dnm_file.isEmpty()) {
      // parseArguments refuses the combination; this holds if the options ever come from elsewhere
      EG_ERR_RETURN("--dnm is not written with --dual polymesh");
    }
    FoamWriter writer;
    writer.setGrid(GuiMainWindow::pointer()->getGrid());
    writer.setAllCells();
    writer.setDualise(true);
    writer.writeToDirectory(out_dir.absolutePath());
    cout << "[batch] PolyMesh dual written" << endl;
  } else {
    SimpleFoamWriter writer;
    writer.setGrid(GuiMainWindow::pointer()->getGrid());
    writer.setAllCells();
    writer.setFileName(out_dir.absolutePath());
    writer.operateOnGivenFileName();
    if (!m_Opt.dnm_file.isEmpty()) {
      // the primal grid (or a dual made in place) as DrNUM's native file
      DnmWriter dnm;
      dnm.setGrid(GuiMainWindow::pointer()->getGrid());
      dnm.writeGrid(GuiMainWindow::pointer()->getGrid(), m_Opt.dnm_file);
    }
  }
  cout << "[batch] polyMesh written to " << qPrintable(out_dir.absolutePath()) << "/constant/polyMesh (" << qPrintable(FoamWriter::foamFileName(out_dir.absolutePath())) << " for ParaView)" << endl;
}

int BatchDriver::run()
{
  GuiMainWindow *mw = GuiMainWindow::pointer();
  QDir out_dir(m_Opt.output_dir);
  if (!out_dir.exists()) {
    QDir().mkpath(out_dir.absolutePath());
  }
  GuiMainWindow::setCwd(out_dir.absolutePath());
  mw->setFilename(caseFile("batch"));

  QString stage = "start";
  QElapsedTimer total;
  total.start();
  try {
    QElapsedTimer timer;
    auto begin = [&](QString name) {
      stage = name;
      timer.start();
      cout << "\n[batch] === " << qPrintable(name) << " ===" << endl;
    };
    auto end = [&]() {
      double peak_mb = -1.0;
#ifdef _WIN32
      PROCESS_MEMORY_COUNTERS usage = {};
      if (GetProcessMemoryInfo(GetCurrentProcess(), &usage, sizeof(usage))) {
        peak_mb = double(usage.PeakWorkingSetSize)/(1024.0*1024.0);
      }
#else
      struct rusage usage = {};
      if (getrusage(RUSAGE_SELF, &usage) == 0) {
#ifdef __APPLE__
        peak_mb = double(usage.ru_maxrss)/(1024.0*1024.0);
#else
        peak_mb = double(usage.ru_maxrss)/1024.0;
#endif
      }
#endif
      cout << "[batch] " << qPrintable(stage) << " done in " << timer.elapsed()/1000.0 << " s, peak RSS so far " << peak_mb << " MB" << endl;
    };
    if (m_Opt.flow_only) {
      begin("flow"); applyFlow(); end();
      return 0;
    }
    if (!m_Opt.case_file.isEmpty()) {
      begin("case");   loadCase();          end();
      if (m_Opt.export_only) {
        // a saved volume case: straight to the export (another dual rule or merge setting on the same primal)
        if (m_Opt.dual_in_place) {
          begin("dual"); dualInPlace(); saveCase("dual"); end();
        }
        begin("export"); exportPolyMesh(); end();
        cout << "[batch] finished in " << total.elapsed()/1000.0 << " s" << endl;
        return 0;
      }
      if (!m_Opt.flow_text.isEmpty()) {
        begin("flow"); applyFlow(); saveCase("flow"); end();
      }
      begin("orient"); orientSurface();     end();
      if (m_Opt.surface_from_case) {
        begin("surface"); createSurfaceMesh(); saveCase("surface"); end();
      }
    } else {
      begin("import");   importGeometry();    end();
      if (m_Opt.repair) {
        // the settings first (the per-shell remesh of the repair needs them), the repair, then the far-field box and
        // the orient stage with the health gate on the repaired surface
        begin("settings"); loadSettings();
        if (!m_Opt.flow_text.isEmpty()) {
          applyFlow();
        }
        end();
        begin("repair");   repairSurface();     saveCase("repair"); end();
        if (!m_Opt.farfield_box.isEmpty()) {
          begin("farfield");
          addFarFieldBox();
          tickSurfaceCodes(QList<int>() << m_FarFieldCode);
          end();
        }
        begin("orient");   orientSurface();     saveCase("import"); end();   // the repaired geometry with the settings: a case to open in the GUI
      } else {
        begin("orient");   orientSurface();     end();
        begin("settings"); loadSettings();
        if (!m_Opt.flow_text.isEmpty()) {
          applyFlow();
        }
        saveCase("import"); end();   // the geometry with the settings: a case to open in the GUI
      }
      begin("surface");  createSurfaceMesh(); saveCase("surface"); end();
    }
    if (m_Opt.node_types) {
      begin("types");
      m_Volume.setGrid(GuiMainWindow::pointer()->getGrid());
      if (!m_Opt.layer.isEmpty()) m_Volume.setMethod(VolumeMesher::methodFromName(m_Opt.layer));
      m_Volume.setTypesOnly(true);
      m_Volume.createLayer();
      saveCase("types");
      end();
      return 0;
    }
    if (m_Opt.create_layer) {
      begin("layer");  createBoundaryLayer(); saveCase("layer"); end();
    }
    if (m_Opt.create_tets) {
      begin("volume"); createVolumeMesh();  saveCase("volume"); end();
    }
    if (m_Opt.dual_in_place) {
      begin("dual"); dualInPlace(); saveCase("dual"); end();
    }
    begin("export");   exportPolyMesh();    end();
  } catch (Error err) {
    cout.flush();
    cerr << "\n[batch] ERROR in stage '" << qPrintable(stage) << "':\n" << qPrintable(err.getText()) << endl;
    return 2;
  } catch (std::exception &e) {
    cout.flush();
    cerr << "\n[batch] ERROR in stage '" << qPrintable(stage) << "': " << e.what() << endl;
    return 2;
  }
  cout << "\n[batch] finished in " << total.elapsed()/1000.0 << " s" << endl;
  return 0;
}

void BatchDriver::applyFlow()
{
  FlowConditions flow;
  QString error;
  QString existing = GuiMainWindow::pointer()->getXmlSection("engrid/flow");
  if (existing.trimmed().isEmpty()) {
    for (int q = 0; q < FlowConditions::NumQuantities; ++q) {
      flow.given[q] = false;   // no section: the command line names the inputs (the dialog's defaults would be a third one)
    }
  } else if (!flow.read(existing, error)) {
    cout << "[batch] warning: the case's flow section: " << qPrintable(error) << endl;
  }
  if (!flow.read(m_Opt.flow_text, error, true)) {
    EG_ERR_RETURN(error);
  }
  if (!flow.solve()) {
    EG_ERR_RETURN("flow conditions: " + flow.message);
  }
  QString text = flow.write();
  cout << qPrintable(text);
  GuiMainWindow::pointer()->setXmlSection("engrid/flow", text);
}
