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
#include "createoffsetsurface.h"
#include "guimainwindow.h"
#include "meshpartition.h"

#include <vtkCellArray.h>
#include <vtkDoubleArray.h>
#include <vtkPoints.h>
#include <vtkXMLPolyDataWriter.h>

#include <QFileInfo>
#include <QMap>

#include <iostream>

CreateOffsetSurface::CreateOffsetSurface()
{
  EG_TYPENAME;
  m_PatchName  = "offset";
  m_AddAsPatch = true;
}

void CreateOffsetSurface::operate()
{
  m_Output = NULL;
  m_Report = "";
  if (m_BoundaryCodes.isEmpty()) {
    EG_ERR_RETURN("offset surface: no boundary codes selected");
  }

  //
  // the selected patches as a triangle surface with its own point numbering
  //
  QVector<vtkIdType> cells;
  getSurfaceCells(m_BoundaryCodes, cells, m_Grid);
  if (cells.isEmpty()) {
    EG_ERR_RETURN("offset surface: the selected boundary codes hold no surface cells");
  }
  QVector<vtkIdType> old2new(m_Grid->GetNumberOfPoints(), -1);
  QVector<vtkIdType> new2old;
  foreach (vtkIdType id_cell, cells) {
    if (m_Grid->GetCellType(id_cell) != VTK_TRIANGLE) {
      EG_ERR_RETURN("offset surface: the selected patches must consist of triangles");
    }
    EG_GET_CELL(id_cell, m_Grid);
    for (int i = 0; i < num_pts; ++i) {
      if (old2new[pts[i]] == -1) {
        old2new[pts[i]] = new2old.size();
        new2old.append(pts[i]);
      }
    }
  }
  vtkSmartPointer<vtkPolyData> surface = vtkSmartPointer<vtkPolyData>::New();
  {
    vtkSmartPointer<vtkPoints> points = vtkSmartPointer<vtkPoints>::New();
    points->SetDataTypeToDouble();
    points->SetNumberOfPoints(new2old.size());
    for (vtkIdType i = 0; i < new2old.size(); ++i) {
      vec3_t x;
      m_Grid->GetPoint(new2old[i], x.data());
      points->SetPoint(i, x.data());
    }
    surface->SetPoints(points);
    vtkSmartPointer<vtkCellArray> polys = vtkSmartPointer<vtkCellArray>::New();
    foreach (vtkIdType id_cell, cells) {
      EG_GET_CELL(id_cell, m_Grid);
      vtkIdType ids[3] = { old2new[pts[0]], old2new[pts[1]], old2new[pts[2]] };
      polys->InsertNextCell(3, ids);
    }
    surface->SetPolys(polys);
  }
  vtkSmartPointer<vtkDoubleArray> height;
  if (m_Params.variable) {
    vtkDataArray *field = m_Grid->GetPointData()->GetArray(qPrintable(m_HeightArray));
    if (!field) {
      EG_ERR_RETURN("offset surface: the grid has no point field '" + m_HeightArray + "'");
    }
    height = vtkSmartPointer<vtkDoubleArray>::New();
    height->SetNumberOfValues(new2old.size());
    for (vtkIdType i = 0; i < new2old.size(); ++i) {
      height->SetValue(i, field->GetComponent(new2old[i], 0));
    }
  }

  //
  // the level-set offset
  //
  VdbOffsetSurface offset;
  offset.setSurface(surface, height);
  offset.setParameters(m_Params);
  offset.run();
  m_Output = vtkSmartPointer<vtkPolyData>::New();
  m_Output->DeepCopy(offset.getOutput());
  m_Report = offset.getReport();
  cout << qPrintable(m_Report);

  //
  // into the grid as a patch (for now: the surface can then be looked at in place)
  //
  if (m_AddAsPatch) {
    BoundaryCondition bc = GuiMainWindow::pointer()->getBC(BoundaryCondition(m_PatchName, "patch"));
    int code = bc.getCode();
    EG_VTKSP(vtkUnstructuredGrid, patch);
    allocateGrid(patch, m_Output->GetNumberOfPolys(), m_Output->GetNumberOfPoints());
    for (vtkIdType i = 0; i < m_Output->GetNumberOfPoints(); ++i) {
      double x[3];
      m_Output->GetPoint(i, x);
      patch->GetPoints()->SetPoint(i, x);
    }
    EG_VTKDCC(vtkIntArray, cell_code, patch, "cell_code");
    EG_VTKDCC(vtkIntArray, cell_orgdir, patch, "cell_orgdir");
    EG_VTKDCC(vtkIntArray, cell_curdir, patch, "cell_curdir");
    EG_VTKDCC(vtkIntArray, cell_voldir, patch, "cell_voldir");
    vtkCellArray *polys = m_Output->GetPolys();
    vtkIdType npts;
    const vtkIdType *pts;
    polys->InitTraversal();
    while (polys->GetNextCell(npts, pts)) {
      vtkIdType ids[3] = { pts[0], pts[1], pts[2] };
      vtkIdType id_cell = patch->InsertNextCell(VTK_TRIANGLE, 3, ids);
      cell_code->SetValue(id_cell, code);
      cell_orgdir->SetValue(id_cell, 0);
      cell_curdir->SetValue(id_cell, 0);
      cell_voldir->SetValue(id_cell, 0);
    }
    MeshPartition patch_part(patch, true);
    m_Part.setGrid(m_Grid);
    m_Part.setAllCells();
    m_Part.addPartition(patch_part, 0.0);
    createIndices(m_Grid);
    GuiMainWindow::pointer()->updateBoundaryCodes(true);
    cout << "offset surface added as patch '" << qPrintable(m_PatchName) << "' (boundary code " << code << ")" << endl;
  }
}

QString CreateOffsetSurface::usageText()
{
  QString txt;
  txt += "usage: engrid --offset-surface CASE.egc --bc CODES --offset D [options]\n";
  txt += "  --bc CODES              comma-separated boundary codes of the closed wall surface\n";
  txt += "  --offset D              the offset; > 0 outside the closed surface, < 0 inside; with --height-array the factor of the field\n";
  txt += "  --height-array NAME     point field of the case giving the offset per node (e.g. node_meshdensity_desired)\n";
  txt += "  --voxel H               voxel size of the level set (default: a quarter of the smallest offset)\n";
  txt += "  --band LO,HI            bounds of the result as factors of the offset (e.g. 0.8,1.2)\n";
  txt += "  --smooth N              mean-curvature smoothing iterations (default 0)\n";
  txt += "  --adaptivity A          adaptivity of the triangulation, 0 (uniform) .. 1\n";
  txt += "  --max-slope S           slope limit of a variable offset along the surface (default 0.5)\n";
  txt += "  --min-component N       drop connected components with fewer triangles (default 100)\n";
  txt += "  --mesh-smooth N         Laplacian sweeps on the triangulated result, each move clamped into the band by the exact distance\n";
  txt += "  --mesh-relax W          relaxation of those sweeps, new = (1 - W) old + W mean of the neighbours (default 0.5)\n";
  txt += "  --no-exact-distance     leave vertices which are closer to the input than requested where the level set put them\n";
  txt += "  --name NAME             name of the new patch (default 'offset')\n";
  txt += "  --out CASE_OUT.egc      save the case with the new patch under this name (default: not saved)\n";
  txt += "  --vtp FILE.vtp          also write the offset surface alone\n";
  txt += "exit codes: 0 success, 1 usage error, 2 failure\n";
  return txt;
}

int CreateOffsetSurface::runCommandLine(const QStringList &args)
{
  QString case_file, out_file, vtp_file, name = "offset", height_array;
  QSet<int> bcs;
  VdbOffsetSurface::Parameters p;
  bool have_offset = false;
  for (int i = 0; i < args.size(); ++i) {
    QString a = args[i];
    auto next = [&](QString &v) -> bool { if (i + 1 >= args.size()) { cerr << "engrid --offset-surface: " << qPrintable(a) << " needs a value\n"; return false; } v = args[++i]; return true; };
    QString v;
    if (a == "--bc") {
      if (!next(v)) return 1;
      foreach (QString s, v.split(",", Qt::SkipEmptyParts)) bcs.insert(s.toInt());
    } else if (a == "--offset") {
      if (!next(v)) return 1;
      p.offset = v.toDouble(); have_offset = true;
    } else if (a == "--height-array") {
      if (!next(v)) return 1;
      height_array = v; p.variable = true;
    } else if (a == "--voxel") {
      if (!next(v)) return 1;
      p.voxel = v.toDouble();
    } else if (a == "--band") {
      if (!next(v)) return 1;
      QStringList lh = v.split(",");
      if (lh.size() != 2) { cerr << "engrid --offset-surface: --band expects LO,HI\n"; return 1; }
      p.bandLo = lh[0].toDouble(); p.bandHi = lh[1].toDouble();
    } else if (a == "--smooth") {
      if (!next(v)) return 1;
      p.smooth = v.toInt();
    } else if (a == "--adaptivity") {
      if (!next(v)) return 1;
      p.adaptivity = v.toDouble();
    } else if (a == "--max-slope") {
      if (!next(v)) return 1;
      p.maxSlope = v.toDouble();
    } else if (a == "--min-component") {
      if (!next(v)) return 1;
      p.minComponent = v.toInt();
    } else if (a == "--mesh-smooth") {
      if (!next(v)) return 1;
      p.meshSmooth = v.toInt();
    } else if (a == "--no-exact-distance") {
      p.exactSnap = false;
    } else if (a == "--mesh-relax") {
      if (!next(v)) return 1;
      p.meshRelax = v.toDouble();
    } else if (a == "--name") {
      if (!next(v)) return 1;
      name = v;
    } else if (a == "--out") {
      if (!next(v)) return 1;
      out_file = v;
    } else if (a == "--vtp") {
      if (!next(v)) return 1;
      vtp_file = v;
    } else if (a.startsWith("-")) {
      cerr << "engrid --offset-surface: unknown option " << qPrintable(a) << "\n" << qPrintable(usageText());
      return 1;
    } else if (case_file.isEmpty()) {
      case_file = a;
    } else {
      cerr << "engrid --offset-surface: unexpected argument " << qPrintable(a) << "\n" << qPrintable(usageText());
      return 1;
    }
  }
  if (case_file.isEmpty() || bcs.isEmpty() || !have_offset) {
    cerr << qPrintable(usageText());
    return 1;
  }
  try {
    GuiMainWindow *mw = GuiMainWindow::pointer();
    QFileInfo file_info(case_file);
    if (!file_info.exists()) {
      EG_ERR_RETURN("case file not found: " + case_file);
    }
    mw->open(file_info.absoluteFilePath(), false);
    mw->updateBoundaryCodes(true);
    CreateOffsetSurface op;
    op.setGrid(mw->getGrid());
    op.setBoundaryCodes(bcs);
    op.setHeightArray(height_array);
    op.setPatchName(name);
    op.setParameters(p);
    op.setAddAsPatch(!out_file.isEmpty());
    op();
    if (!vtp_file.isEmpty()) {
      vtkSmartPointer<vtkXMLPolyDataWriter> writer = vtkSmartPointer<vtkXMLPolyDataWriter>::New();
      writer->SetFileName(qPrintable(vtp_file));
      writer->SetInputData(op.getOutput());
      writer->Write();
      cout << "offset surface written to " << qPrintable(vtp_file) << endl;
    }
    if (!out_file.isEmpty()) {
      QString saved = mw->saveAs(out_file, false);
      cout << "case saved as " << qPrintable(saved) << endl;
    }
  } catch (Error err) {
    // in batch mode Error::display() throws; the text goes to the terminal and the exit code tells the caller
    cout.flush();
    cerr << "\nengrid --offset-surface: ERROR\n" << qPrintable(err.getText()) << endl;
    return 2;
  }
  return 0;
}
