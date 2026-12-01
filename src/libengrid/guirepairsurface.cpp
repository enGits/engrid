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
#include "guirepairsurface.h"
#include "guimainwindow.h"
#include "surfacerepair.h"
#include "fillholes.h"
#include "surfacemesher.h"
#include "surfacehealthreport.h"

void GuiRepairSurface::before()
{
  m_Ui.m_CheckBoxFillHoles->setChecked(true);
  m_Ui.m_SpinBoxHoleEdges->setValue(100);   // the batch's --fill-holes default
  m_Ui.m_LineEditVoxel->setText("0");
  m_Ui.m_SpinBoxIterations->setValue(SurfaceAlgorithm::defaultMaxIterations());
  m_Ui.m_CheckBoxRemesh->setChecked(true);
}

void GuiRepairSurface::operate()
{
  GuiMainWindow *mw = GuiMainWindow::pointer();
  double voxel = m_Ui.m_LineEditVoxel->text().toDouble();
  int iterations = m_Ui.m_SpinBoxIterations->value();
  //
  // the remesh of every shell needs the surface mesh parameters of the case (edge lengths, growth, curvature); a case
  // without them (Mesh -> Edit mesh parameters not confirmed yet, or the old format without a code list) gets a set
  // the repair can run with (Oliver 2026-11-13: "set the number of nodes per quarter circle to 5 and run it anyway"):
  // no maximal edge length in effect (the bounding box diagonal), the minimal edge length a thousandth of it, growth
  // 1.5, 5 nodes per quarter circle; the boundary codes are ticked by the repair itself
  //
  QString settings = mw->getXmlSection("engrid/surface/settings").simplified();
  if (!settings.startsWith("v2 ")) {
    vec3_t x_min(1e99, 1e99, 1e99), x_max(-1e99, -1e99, -1e99);
    for (vtkIdType id_node = 0; id_node < mw->getGrid()->GetNumberOfPoints(); ++id_node) {
      vec3_t x;
      mw->getGrid()->GetPoint(id_node, x.data());
      for (int d = 0; d < 3; ++d) {
        x_min[d] = std::min(x_min[d], x[d]);
        x_max[d] = std::max(x_max[d], x[d]);
      }
    }
    double diagonal = (x_max - x_min).abs();
    QString buffer;
    QTextStream out(&buffer, QIODevice::WriteOnly);
    out << "v2\n" << diagonal << "\n" << 1e-3*diagonal << "\n" << 1.5 << "\n" << 5 << "\n" << 0 << "\n";
    mw->setXmlSection("engrid/surface/settings", buffer);
    cout << "[repair] the case had no surface mesh parameters: written for the repair -- maximal edge length " << diagonal
         << " (the bounding box diagonal, no limit in effect), minimal edge length " << 1e-3*diagonal << ", growth factor 1.5, "
         << "5 nodes per quarter circle, feature angle " << mw->featureAngle() << " deg (Mesh -> Edit mesh parameters to change them)" << endl;
  }
  if (m_Ui.m_CheckBoxFillHoles->isChecked()) {
    // an open shell gets no level set and passes untouched (its neighbours unresolved): the holes first, as the
    // batch does with --fill-holes before the stage
    FillHoles fill;
    fill.setGrid(mw->getGrid());
    fill.setMaxLoopEdges(m_Ui.m_SpinBoxHoleEdges->value());
    fill();
  }
  SurfaceRepair repair;
  repair.setGrid(mw->getGrid());
  repair.setVoxelSize(voxel > 0 ? voxel : 0);
  repair.setFeatureAngle(mw->featureAngle());
  repair.classify();
  SurfaceRepair::tickSurfaceCodes(mw->getAllBoundaryCodes().values(), true);   // the input's codes and the new ones
  SurfaceRepair::expandRules(repair.splitNames());
  SurfaceRepair::inheritLayerStates(repair.splitNames());
  if (m_Ui.m_CheckBoxRemesh->isChecked()) {
    repair.setRemeshCallback([iterations](const QString &what) {
      cout << "[repair] " << qPrintable(what) << ": surface mesher, at most " << iterations << " iterations" << endl;
      SurfaceMesher mesher;
      mesher.setGrid(GuiMainWindow::pointer()->getGrid());
      mesher.setMaxNumIterations(iterations);
      mesher.setDeleteNodes(true);
      mesher.setInsertNodes(true);
      mesher();
    });
  }
  repair.assemble();
  SurfaceRepair::dropCodes(repair.buriedCodes());
  mw->setXmlSection("engrid/repair/stage", repair.record());
  //
  // the repaired surface is the geometry from here on (the batch's orient stage does the same), and its health
  //
  mw->storeCadInterfaces(true);
  QMap<int, QString> names;
  foreach (int bc, mw->getAllBoundaryCodes()) {
    names[bc] = mw->getBC(bc).getName();
  }
  SurfaceHealthReport health;
  health.run(mw->getGrid(), names);
  health.print();
  if (!health.fatal().isEmpty()) {
    cout << "[repair] the result still has " << health.fatal().size() << " defect(s) (see the [health] lines above)" << endl;
  }
}
