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

#include "surfacemesher.h"
#include "guimainwindow.h"
#include "meshqualityfaceorientation.h"

#include "laplacesmoother.h"

#include <QElapsedTimer>

SurfaceMesher::SurfaceMesher() : SurfaceAlgorithm()
{
  EG_TYPENAME;
  m_PerformGeometricTests = true;
  getSet("surface meshing", "use surface projection for smoothing", true,  m_UseProjectionForSmoothing);
  getSet("surface meshing", "use normal correction for smoothing",  false, m_UseNormalCorrectionForSmoothing);
  getSet("surface meshing", "allow feature edge swapping",          false, m_AllowFeatureEdgeSwapping);
  getSet("surface meshing", "correct curvature",                    false, m_CorrectCurvature);
  getSet("surface meshing", "stop criterion: fluctuation ratio limit (%)", defaultFluctuationLimit(), m_FluctuationLimit);
  getSet("surface meshing", "stop criterion: change ratio limit (%)",      defaultChangeLimit(),      m_ChangeLimit);
  m_LastChangeRatio      = 0;
  m_LastFluctuationRatio = 0;
  m_LastIterations       = 0;
  //m_EdgeAngle = m_FeatureAngle;
}

void SurfaceMesher::operate()
{
  if (!GuiMainWindow::pointer()->checkCadInterfaces()) {
    GuiMainWindow::pointer()->storeCadInterfaces();
  }
  prepare();
  //computeMeshDensity(); //!!
  //prepare(); //!!
  if (m_BoundaryCodes.size() == 0) {
    EG_ERR_RETURN("surface mesher: no boundary codes selected for meshing (check the surface settings)");
  }
  {
    QVector<vtkIdType> cells;
    getSurfaceCells(m_BoundaryCodes, cells, m_Grid);
    reportDegenerateEdges(cells, "surface mesher, mesh at the start");
  }
  EG_VTKDCN(vtkDoubleArray, characteristic_length_desired, m_Grid, "node_meshdensity_desired");
  for (vtkIdType id_node = 0; id_node < m_Grid->GetNumberOfPoints(); ++id_node) {
    characteristic_length_desired->SetValue(id_node, 1e-6);
  }
  updateNodeInfo();
  int num_inserted = 0;
  int num_deleted = 0;
  // The loop ends with the first iteration whose fluctuation ratio max(inserted, deleted)/nodes and absolute change ratio
  // |inserted - deleted|/nodes are at or below their limits, and with iteration m_NumMaxIter at the latest: an operation cannot
  // be aborted from the GUI, and a mesh can keep churning below no limit -- TP1078 (136k nodes) settles at a fluctuation of
  // 1.0 .. 1.1 % with a change of 0.0 % from iteration 25 on, test_shape_01 at 7 .. 11 % on its symmetry planes (2026-10-26).
  // A single-iteration call (the batch runs one per iteration for its summaries) has nothing to say about the loop.
  const bool report_loop = (m_NumMaxIter > 1);
  if (report_loop) {
    cout << "surface mesher: at most " << m_NumMaxIter << " iterations, stop when the fluctuation ratio <= " << m_FluctuationLimit
         << "% and |change ratio| <= " << m_ChangeLimit << "%" << endl;
  }
  int iter = 0;
  bool done = false;
  m_LastChangeRatio      = 0;
  m_LastFluctuationRatio = 0;
  m_LastIterations       = 0;
  //int Nfull = 0;
  //int Nhalf = 0;
  QElapsedTimer timer;
  while (!done) {
    ++iter;
    cout << "surface mesher iteration " << iter << ":" << endl;
    // wall time per step of the iteration, in seconds
    double t_density = 0, t_insert = 0, t_swap = 0, t_delete = 0, t_smooth = 0, t_info = 0;
    timer.start();
    auto lap = [&timer]() { double t = 1e-9*timer.nsecsElapsed(); timer.restart(); return t; };
    computeMeshDensity();
    t_density += lap();
    //return;
    num_inserted = insertNodes();
    t_insert += lap();
    cout << "  inserted nodes : " << num_inserted << endl;
    updateNodeInfo();
    t_info += lap();
    swap();
    t_swap += lap();
    //computeMeshDensity(); //!!
    updateNodeInfo();
    t_info += lap();
    num_deleted = deleteNodes();
    t_delete += lap();
    cout << "  deleted nodes : " << num_deleted << endl;
    //computeMeshDensity(); // !!
    updateNodeInfo();
    t_info += lap();
    for (int i = 0; i < m_NumSmoothSteps; ++i) {
      smooth(1, m_CorrectCurvature);
      t_smooth += lap();
      swap();
      t_swap += lap();
    }
    // smoothing and swapping can lock a node inside a triangle again; such a node is of no use to the next iteration
    {
      int num_inscribed = deleteInscribedNodes();
      t_delete += lap();
      if (num_inscribed > 0) {
        cout << "  deleted nodes with three neighbours (after smoothing) : " << num_inscribed << endl;
        updateNodeInfo();
        t_info += lap();
      }
    }
    //int N_crit = m_Grid->GetNumberOfPoints()/100;
    cout << "  total nodes : " << m_Grid->GetNumberOfPoints() << endl;
    cout << "  total cells : " << m_Grid->GetNumberOfCells() << endl;
    cout << "  time : " << t_density + t_insert + t_swap + t_delete + t_smooth + t_info << " s"
         << " (density " << t_density << ", insert " << t_insert << ", swap " << t_swap
         << ", delete " << t_delete << ", smooth " << t_smooth << ", node info " << t_info << ")" << endl;
    {
      double N_new = m_Grid->GetNumberOfPoints();
      double N_chg = num_inserted - num_deleted;
      double N_max = max(num_inserted, num_deleted);
      double N_old = N_new - N_chg;
      m_LastChangeRatio      = (N_old > 0) ? 100*N_chg/N_old : 0;
      m_LastFluctuationRatio = (N_old > 0) ? 100*N_max/N_old : 0;
      m_LastIterations       = iter;
    }
    cout << "  change ratio : " << qPrintable(QString::number(m_LastChangeRatio, 'f', 2)) << "%" << endl;
    cout << "  fluctuation ratio : " << qPrintable(QString::number(m_LastFluctuationRatio, 'f', 2)) << "%" << endl;
    if (converged()) {
      done = true;
      if (report_loop) {
        cout << "surface mesher: converged after " << iter << " iteration(s) -- fluctuation ratio <= " << m_FluctuationLimit
             << "% and |change ratio| <= " << m_ChangeLimit << "%" << endl;
      }
    } else if (iter >= m_NumMaxIter) {
      done = true;
      if (report_loop) {
        cout << "surface mesher: maximum of " << iter << " iterations reached without the stop criterion (fluctuation ratio "
             << qPrintable(QString::number(m_LastFluctuationRatio, 'f', 2)) << "%, change ratio "
             << qPrintable(QString::number(m_LastChangeRatio, 'f', 2)) << "%)" << endl;
      }
    }
    /*
    if (!m_BCodeFeatureDefinition) {
      MeshQualityFaceOrientation quality1;
      quality1();
      quality1.printCellInfo(2);
    }
    */
  }
  createIndices(m_Grid);
  updateNodeInfo();
  //computeMeshDensity(); //!!
  {
    QVector<vtkIdType> cells;
    getSurfaceCells(m_BoundaryCodes, cells, m_Grid);
    reportDegenerateEdges(cells, "surface mesher, mesh at the end");
  }
}
