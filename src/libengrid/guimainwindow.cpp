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
#include "guimainwindow.h"

#include <QDialog>
#include <QDialogButtonBox>
#include <QFontDatabase>
#include <QLabel>
#include <QListWidget>
#include <QPushButton>
#include <QVBoxLayout>
#include <QThread>
#include "edgelengthsourcemanager.h"
#include "engrid.h"
#include "guiselectboundarycodes.h"
#include "guiimproveaspectratio.h"
#include "guinormalextrusion.h"
#include "guisetboundarycode.h"
#include "guipick.h"

#include "vtkEgPolyDataToUnstructuredGridFilter.h"
#include "stlreader.h"
#include "surfacehealthreport.h"
#include "gmshreader.h"
#include "gmshwriter.h"
#include "neutralwriter.h"
#include "stlwriter.h"
#include "plywriter.h"
#include "correctsurfaceorientation.h"
#include "guieditboundaryconditions.h"
#include "laplacesmoother.h"
#include "swaptriangles.h"
#include "triangularcadinterface.h"
#include "cgaltricadinterface.h"

#include <qmessagebox.h>
#include <vtkRenderer.h>
#include <vtkRenderWindow.h>
#include <vtkXMLUnstructuredGridWriter.h>
#include <vtkXMLUnstructuredGridReader.h>
#include <vtkProperty.h>
#include <vtkCallbackCommand.h>
#include <vtkCamera.h>
#include <vtkSignedCharArray.h>
#include <vtkTextActor.h>
#include <vtkVectorText.h>
#include <vtkFollower.h>
#include <vtkLookupTable.h>
#include <vtkScalarBarActor.h>
#include <vtkFileOutputWindow.h>
#include <QVTKInteractor.h>

#include <QFileDialog>
#include <QFileSystemWatcher>
#include <QFileInfo>
#include <QAction>
#include <QStatusBar>
#include <QInputDialog>

#include <stdlib.h>
#include <stdio.h>

#if !defined( _WIN32 ) //required for "dup" and "dup2" on POSIX systems
#include <unistd.h>
#endif

#include "geometrytools.h"
#include "engrid_version.h"

using namespace GeometryTools;

#include "guisettingsviewer.h"
#include "guitransform.h"
#include "featuretree.h"
#include "egvtkinteractorstyle.h"
#include "showinfo.h"
#include "engrid_version.h"

#include <csignal>

QString GuiMainWindow::m_cwd = ".";
QSettings GuiMainWindow::m_qset("enGits", QString("enGrid-") + ENGRID_VERSION_STRING);
GuiMainWindow* GuiMainWindow::THIS = NULL;
bool GuiMainWindow::m_BatchMode = false;
QMutex GuiMainWindow::m_Mutex;
bool GuiMainWindow::m_UnSaved = true;

GuiMainWindow::GuiMainWindow() : QMainWindow(NULL)
{
  setupGuiMainWindow();
  if(m_open_last && !m_BatchMode) {
    if(m_qset.contains("LatestFile")) {
//       qDebug()<<"Opening latest";
      open(m_qset.value("LatestFile").toString());
    }
  }
}

GuiMainWindow::GuiMainWindow(QString file_name) : QMainWindow(NULL)
{
  setupGuiMainWindow();
  open(file_name);
}

void GuiMainWindow::setupGuiMainWindow()
{
  m_SourceDisplay = NULL;
  //QMenuBar *menubar = new QMenuBar(0);
  ui.setupUi(this);
#ifdef __APPLE__
  QMenuBar *menubar = ui.menubar;
  menubar->setNativeMenuBar(true);
#endif
  THIS = this;

  // restore window size
  if(m_qset.contains("GuiMainWindow")) {
    setGeometry(m_qset.value("GuiMainWindow").toRect());
  }
  else {
    this->setWindowState(Qt::WindowMaximized);
  }

  // restore dockwidget positions
  if(m_qset.contains("dockWidget_states")) {
    restoreState(m_qset.value("dockWidget_states").toByteArray());
  }
  else {
    tabifyDockWidget(ui.dockWidget_output, ui.dockWidget_node_cell_info);
    tabifyDockWidget(ui.dockWidget_DisplayOptions, ui.dockWidget_DebuggingUtilities);
    ui.dockWidget_node_cell_info->hide();
    ui.dockWidget_DebuggingUtilities->hide();
  }

# include "std_connections.h"

  if (m_qset.contains("working_directory")) {
    m_cwd = m_qset.value("working_directory").toString();
  }

  setupVtk();

  m_CurrentFilename = "untitled.egc";
  setWindowTitle(m_CurrentFilename + " - enGrid");
  setUnsaved(true);

  m_StatusInfoLabel = new QLabel(this);
  statusBar()->addWidget(m_StatusInfoLabel);
  m_StatusInfoLabel->setText("");

  m_StatusProgressBar = new QProgressBar(this);
  statusBar()->addWidget(m_StatusProgressBar);

  m_StatusLabel = new QLabel(this);
  statusBar()->addWidget(m_StatusLabel);

  QString txt = "0 volume cells (0 tetras, 0 hexas, 0 pyramids, 0 prisms, 0 polys), ";
  txt += "0 surface cells (0 triangles, 0 quads, 0 polys), 0 nodes";
  m_StatusLabel->setText(txt);
  ui.label_node_cell_info->setText(txt);

  m_OriginalCoutBuffer = cout.rdbuf();
  if (!m_BatchMode) {
    cout.rdbuf(&m_CoutBuffer);
  }
  m_Log = true;

  m_Busy = false;

  setPickMode(true,true);
  m_PickedPoint = -1;
  m_PickedCell = -1;

  m_ClipBBoxCentre = vec3_t(0, 0, 0);
  m_ClipNormal     = vec3_t(1, 0, 0);
  m_ClipAxisExtent = 1.0;
  m_ClipDragging   = false;
  m_ClipPreview    = false;
  m_ClipSettleTimer = new QTimer(this);
  m_ClipSettleTimer->setSingleShot(true);
  m_ClipSettleTimer->setInterval(400);
  connect(m_ClipSettleTimer, SIGNAL(timeout()), this, SLOT(clipSettleTimerFired()));

  updateStatusBar();

  connect(&m_GarbageTimer, SIGNAL(timeout()), this, SLOT(periodicUpdate()));
  m_GarbageTimer.start(1000);

  connect(&m_LogTimer, SIGNAL(timeout()), this, SLOT(updateOutput()));
  m_LogTimer.start(1000);

  bool exp_features=false;
  getSet("General","enable experimental features",false,exp_features);
  // the undo history (the two switches of the old, never finished file-based undo go)
  m_qset.remove("bool/enable undo+redo");
  m_qset.remove("bool/use RAM for undo+redo operations");
  applyUndoSettings();
  getSet("General", "open last used file on startup", false, m_open_last);

  ui.actionMirrorMesh->setEnabled(exp_features);
  ui.actionImportFluentCase->setEnabled(exp_features);

  m_ReferenceSize=0.2;

  ui.doubleSpinBox_HueMin->setValue(0.667);
  ui.doubleSpinBox_HueMax->setValue(0);

  // egvtkInteractorStyle *style = egvtkInteractorStyle::New();
  // getInteractor()->SetInteractorStyle(style);
  // style->Delete();

  // initialise XML document
  m_XmlHandler = new XmlHandler("engridcase");
//   this->resetXmlDoc();

  m_SolverIndex = 0;

  readRecentFiles();

  // load plugins
  QString plugin_path;
  getSet("General", "plugin path", "/usr/lib/engrid", plugin_path);
  QDir plugin_dir(plugin_path);
  m_PluginOperations.clear();
  foreach (QString file_name, plugin_dir.entryList(QDir::Files)) {
    if (file_name.right(3) == ".so") {
      cout << qPrintable(plugin_dir.absoluteFilePath(file_name)) << endl;
      QPluginLoader loader(plugin_dir.absoluteFilePath(file_name));
      QObject *qobject = loader.instance();
      if (!qobject) {
        cout << "an error occurred while loading the plugins:\n";
        cout << qPrintable(loader.errorString()) << "\n" << endl;
      }
      if (Operation *operation = qobject_cast<Operation*>(qobject)) {
        //operation->setLockGui();
        QAction *action = new QAction(operation->getMenuText(), this);
        connect(action, SIGNAL(triggered()), this, SLOT(pluginCalled()));
        m_PluginOperations[action] = operation;
        ui.menuPlugins->addAction(action);
      }
    }
  }

  m_EscAction = new QAction("escape", this);
  addAction(m_EscAction);
  m_EscAction->setShortcut(QKeySequence(Qt::Key_Escape));
  connect(m_EscAction, SIGNAL(triggered()), this, SLOT(onEsc()));

  m_UniCadInterface = NULL;
  m_FeatureTree     = NULL;
}
//end of GuiMainWindow::GuiMainWindow() : QMainWindow(NULL)

void GuiMainWindow::pluginCalled()
{
  QAction *action = qobject_cast<QAction*>(QObject::sender());
  if (action) {
    Operation *operation = m_PluginOperations[action];
    operation->operator()();
  }
}

bool GuiMainWindow::loadSettingsXml(QString file_name)
{
  if (!m_XmlHandler->openXml(file_name)) {
    return false;
  }
  m_SettingsDirectory = QFileInfo(file_name).absolutePath();
  openBC();
  openPhysicalBoundaryConditions();
  return true;
}

void GuiMainWindow::resetXmlDoc()
{
  m_XmlHandler->resetXmlDoc();
}

GuiMainWindow::~GuiMainWindow()
{
  writeRecentFiles();

  m_qset.setValue("GuiMainWindow", this->geometry());
  m_qset.setValue("dockWidget_states", this->saveState());

  cout.rdbuf(m_OriginalCoutBuffer);

  foreach (vtkActor *actor, m_SourceActors) {
    actor->Delete();
  }
  delete m_SourceDisplay;
  delete m_XmlHandler;
}

void GuiMainWindow::updateSourceActors()
{
  bool    show = ui.checkBoxSources->isChecked();
  QString text = getXmlSection("engrid/sources");
  if (show && (text != m_SourceActorsText || (m_SourceActors.isEmpty() && !text.trimmed().isEmpty()))) {
    foreach (vtkActor *actor, m_SourceActors) {
      getRenderer()->RemoveActor(actor);
      actor->Delete();
    }
    m_SourceActors.clear();
    if (!m_SourceDisplay) {
      m_SourceDisplay = new EdgeLengthSourceManager;
    }
    m_SourceDisplay->clear();
    m_SourceDisplay->read();
    foreach (EdgeLengthSource *source, m_SourceDisplay->sources()) {
      vtkSmartPointer<vtkPolyData> surface = source->displaySurface();
      if (!surface) {
        continue;
      }
      vtkPolyDataMapper *mapper = vtkPolyDataMapper::New();
      mapper->SetInputData(surface);
      mapper->ScalarVisibilityOff();
      vtkActor *actor = vtkActor::New();
      actor->SetMapper(mapper);
      mapper->Delete();
      actor->GetProperty()->SetColor(1.0, 0.65, 0.2);
      actor->GetProperty()->SetRepresentationToSurface();
      actor->GetProperty()->EdgeVisibilityOff();
      actor->SetPickable(0);
      getRenderer()->AddActor(actor);
      m_SourceActors.append(actor);
    }
    m_SourceActorsText = text;
  }
  foreach (vtkActor *actor, m_SourceActors) {
    actor->GetProperty()->SetOpacity(ui.doubleSpinBoxSourceOpacity->value());
    actor->SetVisibility(show ? 1 : 0);
  }
}

void GuiMainWindow::setupVtk()
{

// avoid VTK pop-up window on Windows
#ifdef WIN32
  vtkFileOutputWindow *w = vtkFileOutputWindow::New();
  QString vtk_log_file = m_qset.value("tmp_directory").toString() + "/enGrid-vtk-errors.txt";
  w->SetFileName(qPrintable(vtk_log_file));
  vtkOutputWindow::SetInstance(w);
  w->Delete();
#endif

  // colour settings
  getSet("Colours", "'A' faces (1-red)",   0.5, m_ColAR);
  getSet("Colours", "'A' faces (2-green)", 1.0, m_ColAG);
  getSet("Colours", "'A' faces (3-blue)",  0.5, m_ColAB);

  getSet("Colours", "'B' faces (1-red)",   1.0, m_ColBR);
  getSet("Colours", "'B' faces (2-green)", 1.0, m_ColBG);
  getSet("Colours", "'B' faces (3-blue)",  0.5, m_ColBB);

  getSet("Colours", " tetras (1-red)",     1.0, m_ColTetraR);
  getSet("Colours", " tetras (2-green)",   0.0, m_ColTetraG);
  getSet("Colours", " tetras (3-blue)",    0.0, m_ColTetraB);

  getSet("Colours", " prisms (1-red)",     0.0, m_ColPrismR);
  getSet("Colours", " prisms (2-green)",   1.0, m_ColPrismG);
  getSet("Colours", " prisms (3-blue)",    0.0, m_ColPrismB);

  getSet("Colours", " pyramids (1-red)",   1.0, m_ColPyraR);
  getSet("Colours", " pyramids (2-green)", 1.0, m_ColPyraG);
  getSet("Colours", " pyramids (3-blue)",  0.0, m_ColPyraB);

  getSet("Colours", " hexes (1-red)",      0.0, m_ColHexR);
  getSet("Colours", " hexes (2-green)",    0.7, m_ColHexG);
  getSet("Colours", " hexes (3-blue)",     1.0, m_ColHexB);

  getSet("Colours", " polys (1-red)",      0.7, m_ColPolyR);
  getSet("Colours", " polys (2-green)",    1.0, m_ColPolyG);
  getSet("Colours", " polys (3-blue)",     1.0, m_ColPolyB);

  m_Grid = vtkUnstructuredGrid::New();
  m_Renderer = vtkRenderer::New();
  getRenderWindow()->AddRenderer(m_Renderer);

  // coordinate axes
  m_Axes = vtkCubeAxesActor2D::New();
  //
  m_Axes->SetCamera(getRenderer()->GetActiveCamera());
  getRenderer()->AddActor(m_Axes);
  m_Axes->SetVisibility(0);

  // surface pipelines
  m_BackfaceProperty  = vtkProperty::New();
  m_SurfaceFilter     = vtkDataSetSurfaceFilter::New();
  m_SurfaceMapper     = vtkPolyDataMapper::New();
  m_BCodesFilter      = vtkEgBoundaryCodesFilter::New();
  m_LookupTable       = vtkLookupTable::New();
  m_SurfaceActor      = vtkActor::New();
  m_LegendActor       = vtkScalarBarActor::New();
  //
  m_BCodesFilter->SetBoundaryCodes(m_DisplayBoundaryCodes);
  m_BCodesFilter->SetInputData(m_Grid);
  m_SurfaceFilter->SetInputConnection(m_BCodesFilter->GetOutputPort());
  m_SurfaceMapper->SetInputConnection(m_SurfaceFilter->GetOutputPort());
  m_SurfaceMapper->SetLookupTable(m_LookupTable);
  m_SurfaceActor->GetProperty()->SetRepresentationToSurface();
  m_SurfaceActor->GetProperty()->SetColor(m_ColAR, m_ColAG, m_ColAB);
  m_SurfaceActor->SetBackfaceProperty(m_BackfaceProperty);
  m_SurfaceActor->GetBackfaceProperty()->SetColor(m_ColBR, m_ColBG, m_ColBB);
  m_SurfaceActor->GetProperty()->EdgeVisibilityOn();
  m_SurfaceActor->GetProperty()->SetEdgeColor(0,0,1);
  m_SurfaceActor->SetMapper(m_SurfaceMapper);
  getRenderer()->AddActor(m_SurfaceActor);
  m_SurfaceActor->SetVisibility(1);
  m_LegendActor->SetLookupTable(m_LookupTable);
  getRenderer()->AddActor(m_LegendActor);
  m_LegendActor->SetVisibility(0);

  // tetra pipline
  m_ExtrTetras   = vtkEgExtractVolumeCells::New();
  m_TetraActor   = vtkActor::New();
  m_TetraGeometry = vtkDataSetSurfaceFilter::New();
  m_TetraMapper  = vtkPolyDataMapper::New();
  //
  m_ExtrTetras->SetInputData(m_Grid);
  m_ExtrTetras->SetAllOff();
  m_ExtrTetras->SetTetrasOn();;
  m_TetraGeometry->SetInputConnection(m_ExtrTetras->GetOutputPort());
  m_TetraMapper->SetInputConnection(m_TetraGeometry->GetOutputPort());
  m_TetraActor->SetMapper(m_TetraMapper);
  m_TetraActor->GetProperty()->SetColor(m_ColTetraR, m_ColTetraG, m_ColTetraB);
  m_TetraActor->GetProperty()->EdgeVisibilityOn();
  m_TetraActor->GetProperty()->SetEdgeColor(0,0,1);
  getRenderer()->AddActor(m_TetraActor);
  m_TetraActor->SetVisibility(0);

  // pyramid pipeline
  m_PyramidActor   = vtkActor::New();
  m_ExtrPyramids   = vtkEgExtractVolumeCells::New();
  m_PyramidGeometry = vtkDataSetSurfaceFilter::New();
  m_PyramidMapper  = vtkPolyDataMapper::New();
  //
  m_ExtrPyramids->SetInputData(m_Grid);
  m_ExtrPyramids->SetAllOff();
  m_ExtrPyramids->SetPyramidsOn();
  m_PyramidGeometry->SetInputConnection(m_ExtrPyramids->GetOutputPort());
  m_PyramidMapper->SetInputConnection(m_PyramidGeometry->GetOutputPort());
  m_PyramidActor->SetMapper(m_PyramidMapper);
  m_PyramidActor->GetProperty()->SetColor(m_ColPyraR, m_ColPyraG, m_ColPyraB);
  m_PyramidActor->GetProperty()->EdgeVisibilityOn();
  m_PyramidActor->GetProperty()->SetEdgeColor(0,0,1);
  getRenderer()->AddActor(m_PyramidActor);
  m_PyramidActor->SetVisibility(0);

  // wedge pipeline
  m_WedgeActor   = vtkActor::New();
  m_ExtrWedges   = vtkEgExtractVolumeCells::New();
  m_WedgeGeometry = vtkDataSetSurfaceFilter::New();
  m_WedgeMapper  = vtkPolyDataMapper::New();
  //
  m_ExtrWedges->SetInputData(m_Grid);
  m_ExtrWedges->SetAllOff();
  m_ExtrWedges->SetWedgesOn();
  m_WedgeGeometry->SetInputConnection(m_ExtrWedges->GetOutputPort());
  m_WedgeMapper->SetInputConnection(m_WedgeGeometry->GetOutputPort());
  m_WedgeActor->SetMapper(m_WedgeMapper);
  m_WedgeActor->GetProperty()->SetColor(m_ColPrismR, m_ColPrismG, m_ColPrismB);
  m_WedgeActor->GetProperty()->EdgeVisibilityOn();
  m_WedgeActor->GetProperty()->SetEdgeColor(0,0,1);
  getRenderer()->AddActor(m_WedgeActor);
  m_WedgeActor->SetVisibility(0);

  // hexa pipeline
  m_HexaActor   = vtkActor::New();
  m_ExtrHexes   = vtkEgExtractVolumeCells::New();
  m_HexaGeometry = vtkDataSetSurfaceFilter::New();
  m_HexaMapper  = vtkPolyDataMapper::New();
  //
  m_ExtrHexes->SetInputData(m_Grid);
  m_ExtrHexes->SetAllOff();
  m_ExtrHexes->SetHexesOn();
  m_HexaGeometry->SetInputConnection(m_ExtrHexes->GetOutputPort());
  m_HexaMapper->SetInputConnection(m_HexaGeometry->GetOutputPort());
  m_HexaActor->SetMapper(m_HexaMapper);
  m_HexaActor->GetProperty()->SetColor(m_ColHexR, m_ColHexG, m_ColHexB);
  m_HexaActor->GetProperty()->EdgeVisibilityOn();
  m_HexaActor->GetProperty()->SetEdgeColor(0,0,1);
  getRenderer()->AddActor(m_HexaActor);
  m_HexaActor->SetVisibility(0);

  // polyhedra pipeline
  m_PolyhedraActor    = vtkActor::New();
  m_ExtrPolyhedra     = vtkEgExtractVolumeCells::New();
  m_PolyhedraGeometry = vtkDataSetSurfaceFilter::New();
  m_PolyhedraMapper   = vtkPolyDataMapper::New();
  //
  m_ExtrPolyhedra->SetInputData(m_Grid);
  m_ExtrPolyhedra->SetAllOff();
  m_ExtrPolyhedra->SetPolysOn();
  m_PolyhedraGeometry->SetInputConnection(m_ExtrPolyhedra->GetOutputPort());
  m_PolyhedraMapper->SetInputConnection(m_PolyhedraGeometry->GetOutputPort());
  m_PolyhedraActor->SetMapper(m_PolyhedraMapper);
  m_PolyhedraActor->GetProperty()->SetColor(m_ColPolyR, m_ColPolyG, m_ColPolyB);
  m_PolyhedraActor->GetProperty()->EdgeVisibilityOn();
  m_PolyhedraActor->GetProperty()->SetEdgeColor(0,0,1);
  getRenderer()->AddActor(m_PolyhedraActor);
  m_PolyhedraActor->SetVisibility(0);

  // picker stuff
  m_PickSphere  = vtkSphereSource::New();
  m_PickMapper  = vtkPolyDataMapper::New();
  m_PickActor   = vtkActor::New();
  m_CellPicker  = vtkCellPicker::New();
  m_PointPicker = vtkPointPicker::New();

  m_PickSphere->SetRadius(0.25); //in case the user starts picking points instead of cells
  m_PickSphere->SetThetaResolution(16);
  m_PickSphere->SetPhiResolution(16);
  m_PickMapper->SetInputConnection(m_PickSphere->GetOutputPort());
  m_PickActor->SetMapper(m_PickMapper);
  m_PickActor->GetProperty()->SetRepresentationToSurface();
  m_PickActor->GetProperty()->SetColor(0,0,1);
  m_PickActor->VisibilityOff();
  m_PickActor->PickableOff();   // otherwise the marker is picked instead of the surface underneath it
  getRenderer()->AddActor(m_PickActor);

  // the clip plane shown while the offset slider is touched: a transparent square, sized and placed when the preview
  // starts, moved with every tick, removed when it ends (enterClipPreview / setClipOffsetFromSlider / leaveClipPreview)
  m_ClipPlaneSource = vtkPlaneSource::New();
  m_ClipPlaneMapper = vtkPolyDataMapper::New();
  m_ClipPlaneActor  = vtkActor::New();
  m_ClipPlaneMapper->SetInputConnection(m_ClipPlaneSource->GetOutputPort());
  m_ClipPlaneMapper->ScalarVisibilityOff();
  m_ClipPlaneActor->SetMapper(m_ClipPlaneMapper);
  m_ClipPlaneActor->GetProperty()->SetColor(0.3, 0.6, 1.0);
  m_ClipPlaneActor->GetProperty()->SetOpacity(0.3);
  m_ClipPlaneActor->GetProperty()->SetAmbient(0.6);
  m_ClipPlaneActor->GetProperty()->SetDiffuse(0.4);
  m_ClipPlaneActor->GetProperty()->LightingOff();
  m_ClipPlaneActor->PickableOff();

  vtkCallbackCommand *cbc = vtkCallbackCommand::New();
  cbc->SetCallback(pickCallBack);

  m_CellPicker->AddObserver(vtkCommand::EndPickEvent, cbc);
  m_PointPicker->AddObserver(vtkCommand::EndPickEvent, cbc);

  // keep the pick marker at a fixed size on screen while the camera moves
  vtkCallbackCommand *rcb = vtkCallbackCommand::New();
  rcb->SetCallback(renderCallBack);
  getRenderer()->AddObserver(vtkCommand::StartEvent, rcb);
  rcb->Delete();

  m_PickedObject = 0;

  // 'n' key: pick nearest node and print diagnostic info
  vtkCallbackCommand *nkc = vtkCallbackCommand::New();
  nkc->SetCallback(nodeKeyCallBack);
  nkc->SetClientData(this);
  getInteractor()->AddObserver(vtkCommand::CharEvent, nkc, 0.5);
  nkc->Delete();

  // orientation axes marker (bottom-left corner)
  vtkAxesActor* axesActor = vtkAxesActor::New();
  m_OrientationWidget = vtkOrientationMarkerWidget::New();
  m_OrientationWidget->SetOrientationMarker(axesActor);
  m_OrientationWidget->SetInteractor(getInteractor());
  m_OrientationWidget->SetViewport(0.0, 0.0, 0.15, 0.15);
  m_OrientationWidget->SetEnabled(1);
  m_OrientationWidget->InteractiveOff();
  axesActor->Delete();

  viewFront();

  // Create a new QVTKInteractor instance
  //vtkSmartPointer<QVTKInteractor> interactor = vtkSmartPointer<QVTKInteractor>::New();

  // Set the interactor for your QVTKOpenGLNativeWidget or QVTKOpenGLStereoWidget
  //ui.centralwidget->GetRenderWindow()->SetInteractor(interactor);

  // Initialize the interactor
  //interactor->Initialize();

  // Render the scene
  //ui.myVtkWidget->GetRenderWindow()->Render();


  // ui.centralwidget->setFocusPolicy(Qt::StrongFocus);
  // vtkSmartPointer<vtkRenderWindowInteractor> interactor = ui.centralwidget->GetInteractor();
  // interactor->Initialize();
  //interactor->Start();


}

void GuiMainWindow::updateOutput()
{
  if (m_Log) {
    QString txt = m_CoutBuffer.str().c_str();
    m_CoutBuffer.str("");
    if (txt.right(1) == "\n") {
      txt = txt.left(txt.size()-1);
    }
    if (txt.size() > 0) {
      ui.textEditOutput->append(txt);
    }
  }
}

void GuiMainWindow::exit()
{
  QCoreApplication::exit();
}

vtkRenderWindow* GuiMainWindow::getRenderWindow()
{
  return ui.centralwidget->renderWindow();
}

vtkRenderer* GuiMainWindow::getRenderer()
{
  return m_Renderer;
}

QVTKInteractor* GuiMainWindow::getInteractor()
{
  return ui.centralwidget->interactor();
}

QString GuiMainWindow::getCwd()
{
  return m_cwd;
}

void GuiMainWindow::setCwd(QString dir)
{
  m_cwd = dir;
  m_qset.setValue("working_directory",dir);
}

void GuiMainWindow::setUnsaved(bool unsaved)
{
  m_UnSaved = unsaved;
}

void GuiMainWindow::scaleToData()
{
  int current_field=ui.comboBox_Field->currentIndex();
  if(current_field>0)
  {
    double range[2];

    m_SurfaceFilter->GetOutput()->GetPointData()->GetArray(current_field-1)->GetRange(range);
    //boundary_pd->GetPointData()->GetArray(current_field-1)->GetRange(range);
    cout<<"current_field="<<current_field<<endl;
    cout<<"range[0]="<<range[0]<<endl;
    cout<<"range[1]="<<range[1]<<endl;
    ui.doubleSpinBox_FieldMin->setRange(range[0],range[1]);
    ui.doubleSpinBox_FieldMax->setRange(range[0],range[1]);
    ui.doubleSpinBox_FieldMin->setValue(range[0]);
    ui.doubleSpinBox_FieldMax->setValue(range[1]);
  }
}

void GuiMainWindow::setClipX(const QString &txt)
{
  m_ExtrTetras->Setx(txt.toDouble());
  m_ExtrPyramids->Setx(txt.toDouble());
  m_ExtrWedges->Setx(txt.toDouble());
  m_ExtrHexes->Setx(txt.toDouble());
  m_ExtrPolyhedra->Setx(txt.toDouble());
}

void GuiMainWindow::setClipY(const QString &txt)
{
  m_ExtrTetras->Sety(txt.toDouble());
  m_ExtrPyramids->Sety(txt.toDouble());
  m_ExtrWedges->Sety(txt.toDouble());
  m_ExtrHexes->Sety(txt.toDouble());
  m_ExtrPolyhedra->Sety(txt.toDouble());
}

void GuiMainWindow::setClipZ(const QString &txt)
{
  m_ExtrTetras->Setz(txt.toDouble());
  m_ExtrPyramids->Setz(txt.toDouble());
  m_ExtrWedges->Setz(txt.toDouble());
  m_ExtrHexes->Setz(txt.toDouble());
  m_ExtrPolyhedra->Setz(txt.toDouble());
}

void GuiMainWindow::setClipNX(const QString &txt)
{
  m_ExtrTetras->Setnx(txt.toDouble());
  m_ExtrPyramids->Setnx(txt.toDouble());
  m_ExtrWedges->Setnx(txt.toDouble());
  m_ExtrHexes->Setnx(txt.toDouble());
  m_ExtrPolyhedra->Setnx(txt.toDouble());
}

void GuiMainWindow::setClipNY(const QString &txt)
{
  m_ExtrTetras->Setny(txt.toDouble());
  m_ExtrPyramids->Setny(txt.toDouble());
  m_ExtrWedges->Setny(txt.toDouble());
  m_ExtrHexes->Setny(txt.toDouble());
  m_ExtrPolyhedra->Setny(txt.toDouble());
}

void GuiMainWindow::setClipNZ(const QString &txt)
{
  m_ExtrTetras->Setnz(txt.toDouble());
  m_ExtrPyramids->Setnz(txt.toDouble());
  m_ExtrWedges->Setnz(txt.toDouble());
  m_ExtrHexes->Setnz(txt.toDouble());
  m_ExtrPolyhedra->Setnz(txt.toDouble());
}

void GuiMainWindow::setClipOrigin(vec3_t x)
{
  vtkEgExtractVolumeCells *extr[5] = { m_ExtrTetras, m_ExtrPyramids, m_ExtrWedges, m_ExtrHexes, m_ExtrPolyhedra };
  for (int i = 0; i < 5; ++i) {
    extr[i]->Setx(x[0]);
    extr[i]->Sety(x[1]);
    extr[i]->Setz(x[2]);
  }
}

void GuiMainWindow::setClipNormal(vec3_t n)
{
  vtkEgExtractVolumeCells *extr[5] = { m_ExtrTetras, m_ExtrPyramids, m_ExtrWedges, m_ExtrHexes, m_ExtrPolyhedra };
  for (int i = 0; i < 5; ++i) {
    extr[i]->Setnx(n[0]);
    extr[i]->Setny(n[1]);
    extr[i]->Setnz(n[2]);
  }
}

void GuiMainWindow::applyQuickClip(vec3_t normal)
{
  if (m_Grid->GetNumberOfPoints() == 0) {
    return;
  }

  double bounds[6];
  m_Grid->GetBounds(bounds);
  m_ClipBBoxCentre = vec3_t(0.5*(bounds[0]+bounds[1]), 0.5*(bounds[2]+bounds[3]), 0.5*(bounds[4]+bounds[5]));
  m_ClipNormal = normal;

  // compute half-extent along the chosen axis
  double dx = fabs(normal[0]) * 0.5*(bounds[1] - bounds[0]);
  double dy = fabs(normal[1]) * 0.5*(bounds[3] - bounds[2]);
  double dz = fabs(normal[2]) * 0.5*(bounds[5] - bounds[4]);
  m_ClipAxisExtent = dx + dy + dz;

  // block signals on lineEdits to avoid recursive updates
  ui.lineEditClipX->blockSignals(true);
  ui.lineEditClipY->blockSignals(true);
  ui.lineEditClipZ->blockSignals(true);
  ui.lineEditClipNX->blockSignals(true);
  ui.lineEditClipNY->blockSignals(true);
  ui.lineEditClipNZ->blockSignals(true);
  ui.lineEditOffset->blockSignals(true);
  ui.horizontalSliderClipOffset->blockSignals(true);

  ui.lineEditClipX->setText(QString::number(m_ClipBBoxCentre[0]));
  ui.lineEditClipY->setText(QString::number(m_ClipBBoxCentre[1]));
  ui.lineEditClipZ->setText(QString::number(m_ClipBBoxCentre[2]));
  ui.lineEditClipNX->setText(QString::number(m_ClipNormal[0]));
  ui.lineEditClipNY->setText(QString::number(m_ClipNormal[1]));
  ui.lineEditClipNZ->setText(QString::number(m_ClipNormal[2]));
  ui.lineEditOffset->setText("0");
  ui.horizontalSliderClipOffset->setValue(0);

  ui.lineEditClipX->blockSignals(false);
  ui.lineEditClipY->blockSignals(false);
  ui.lineEditClipZ->blockSignals(false);
  ui.lineEditClipNX->blockSignals(false);
  ui.lineEditClipNY->blockSignals(false);
  ui.lineEditClipNZ->blockSignals(false);
  ui.lineEditOffset->blockSignals(false);
  ui.horizontalSliderClipOffset->blockSignals(false);

  // apply to all extractors
  setClipOrigin(m_ClipBBoxCentre);
  setClipNormal(m_ClipNormal);

  ui.checkBoxClip->setChecked(true);
  forceUpdateActors();
}

void GuiMainWindow::clipPosX() { applyQuickClip(vec3_t( 1, 0, 0)); }
void GuiMainWindow::clipNegX() { applyQuickClip(vec3_t(-1, 0, 0)); }
void GuiMainWindow::clipPosY() { applyQuickClip(vec3_t( 0, 1, 0)); }
void GuiMainWindow::clipNegY() { applyQuickClip(vec3_t( 0,-1, 0)); }
void GuiMainWindow::clipPosZ() { applyQuickClip(vec3_t( 0, 0, 1)); }
void GuiMainWindow::clipNegZ() { applyQuickClip(vec3_t( 0, 0,-1)); }

void GuiMainWindow::setClipOffsetFromSlider(int sliderValue)
{
  // only user moves arrive here (every programmatic setValue blocks the signals): the preview follows the slider, the
  // clipped volume is built once at the end of the interaction
  double offset = (sliderValue / 100.0) * m_ClipAxisExtent;
  vec3_t origin = m_ClipBBoxCentre + offset * m_ClipNormal;

  ui.lineEditOffset->blockSignals(true);
  ui.lineEditOffset->setText(QString::number(offset));
  ui.lineEditOffset->blockSignals(false);

  setClipOrigin(origin);
  enterClipPreview();
  m_ClipPlaneSource->SetCenter(origin[0], origin[1], origin[2]);
  if (!m_ClipDragging) {
    m_ClipSettleTimer->start();   // wheel, keys, groove click: rebuild when the slider has rested
  }
  getRenderWindow()->Render();
}

void GuiMainWindow::enterClipPreview()
{
  if (m_ClipPreview) {
    return;
  }
  m_ClipPreview = true;
  //
  // the volume actors go off (their pipelines are not executed while invisible); the transparent plane is a square
  // over the grid's bounding-box diagonal at the slider's current position
  //
  updateVolumeActors(false);
  if (m_Grid->GetNumberOfPoints() > 0) {
    double bounds[6];
    m_Grid->GetBounds(bounds);
    const double d = 0.5*sqrt(sqr(bounds[1] - bounds[0]) + sqr(bounds[3] - bounds[2]) + sqr(bounds[5] - bounds[4]));
    const double offset = (ui.horizontalSliderClipOffset->value()/100.0)*m_ClipAxisExtent;
    const vec3_t origin = m_ClipBBoxCentre + offset*m_ClipNormal;
    m_ClipPlaneSource->SetOrigin(-d, -d, 0);
    m_ClipPlaneSource->SetPoint1( d, -d, 0);
    m_ClipPlaneSource->SetPoint2(-d,  d, 0);
    m_ClipPlaneSource->SetNormal(m_ClipNormal[0], m_ClipNormal[1], m_ClipNormal[2]);
    m_ClipPlaneSource->SetCenter(origin[0], origin[1], origin[2]);
    getRenderer()->AddActor(m_ClipPlaneActor);
  }
}

void GuiMainWindow::leaveClipPreview()
{
  m_ClipSettleTimer->stop();
  if (!m_ClipPreview) {
    return;
  }
  m_ClipPreview = false;
  getRenderer()->RemoveActor(m_ClipPlaneActor);
  forceUpdateActors();
}

void GuiMainWindow::clipSliderPressed()
{
  m_ClipDragging = true;
  m_ClipSettleTimer->stop();
  enterClipPreview();
  getRenderWindow()->Render();
}

void GuiMainWindow::clipSliderReleased()
{
  m_ClipDragging = false;
  leaveClipPreview();
}

void GuiMainWindow::clipSettleTimerFired()
{
  if (!m_ClipDragging) {
    leaveClipPreview();
  }
}

void GuiMainWindow::setClipOffsetFromText(const QString &txt)
{
  bool ok;
  double offset = txt.toDouble(&ok);
  if (!ok) {
    return;
  }

  vec3_t origin = m_ClipBBoxCentre + offset * m_ClipNormal;

  ui.horizontalSliderClipOffset->blockSignals(true);
  int sliderVal = 0;
  if (m_ClipAxisExtent > 1e-10) {
    sliderVal = qBound(-100, int(offset / m_ClipAxisExtent * 100.0), 100);
  }
  ui.horizontalSliderClipOffset->setValue(sliderVal);
  ui.horizontalSliderClipOffset->blockSignals(false);

  setClipOrigin(origin);
  forceUpdateActors();
}

void GuiMainWindow::updateSurfaceActors(bool forced)
{
  if (ui.checkBoxSurface->isChecked()) {
    if (forced) {
      m_SurfaceFilter->Update();
    }

    //
    // Fill the node field combo box. The selection is restored BY NAME: these boxes are
    // rebuilt on every refresh, and restoring a plain index silently selects a different
    // array as soon as the set of arrays changes -- adding one array shifts everything
    // after it, and the surface is then suddenly coloured by an unrelated field.
    //
    QString current_field_name = ui.comboBox_Field->currentText();
    ui.comboBox_Field->clear();
    ui.comboBox_Field->addItem("None");
    for (int i = 0; i < m_Grid->GetPointData()->GetNumberOfArrays(); ++i) {
      ui.comboBox_Field->addItem(m_Grid->GetPointData()->GetArrayName(i));
    }
    {
      int idx = ui.comboBox_Field->findText(current_field_name);
      ui.comboBox_Field->setCurrentIndex(idx >= 0 ? idx : 0);
    }

    // fill cell field combobox, same rule
    QString current_cell_field_name = ui.comboBox_CellTextField->currentText();
    ui.comboBox_CellTextField->clear();
    ui.comboBox_CellTextField->addItem("Cell ID");
    for (int i = 0; i < m_SurfaceFilter->GetOutput()->GetCellData()->GetNumberOfArrays(); ++i) {
      ui.comboBox_CellTextField->addItem(m_Grid->GetCellData()->GetArrayName(i));
    }
    {
      int idx = ui.comboBox_CellTextField->findText(current_cell_field_name);
      ui.comboBox_CellTextField->setCurrentIndex(idx >= 0 ? idx : 0);
    }
    int current_field = ui.comboBox_Field->currentIndex();
    if(current_field > 0) {
      double range[2];
      m_SurfaceFilter->GetOutput()->GetPointData()->GetArray(current_field-1)->GetRange(range);
      ui.doubleSpinBox_FieldMin->setRange(range[0],range[1]);
      ui.doubleSpinBox_FieldMax->setRange(range[0],range[1]);
    }

    if(ui.comboBox_Field->currentIndex() > 0) {
      m_SurfaceMapper->SetColorModeToMapScalars();
      m_LookupTable->SetNumberOfColors(ui.spinBox_Color->value());
      m_LookupTable->SetHueRange(ui.doubleSpinBox_HueMin->value(),ui.doubleSpinBox_HueMax->value());
      m_LookupTable->Build();
      m_SurfaceMapper->SetScalarModeToUsePointFieldData();
      m_SurfaceMapper->ColorByArrayComponent(qPrintable(ui.comboBox_Field->currentText()),0);
      m_SurfaceMapper->SetScalarRange(ui.doubleSpinBox_FieldMin->value(),ui.doubleSpinBox_FieldMax->value());
      m_SurfaceMapper->ScalarVisibilityOn();
      if(ui.checkBox_Legend->checkState()) {
        m_LegendActor->SetVisibility(1);
      } else {
        m_LegendActor->SetVisibility(0);
      }
    } else {
      m_SurfaceMapper->SetColorModeToDefault();
      m_SurfaceMapper->ScalarVisibilityOff();
      m_LegendActor->SetVisibility(0);
    }
    if (forced) {
      m_BCodesFilter->Update();
    }
    if(ui.checkBox_ShowPickSphere->checkState()) {
      if(m_UseVTKInteractor) {
        if(ui.radioButton_CellPicker->isChecked()) {
          getInteractor()->SetPicker(m_CellPicker);
          vtkIdType id_cell = getPickedCell();
          pickCell(id_cell);
        } else {
          getInteractor()->SetPicker(m_PointPicker);
          vtkIdType id_node = getPickedPoint();
          pickPoint(id_node);
        }
      } else {
        if (ui.radioButton_CellPicker->isChecked()) {
          pickCell(m_PickedCell);
        } else {
          pickPoint(m_PickedPoint);
        }
      }
    }
    m_SurfaceActor->SetVisibility(1);
  } else {
    m_SurfaceActor->SetVisibility(0);
  }
}

void GuiMainWindow::updateVolumeActors(bool forced)
{
  if (ui.checkBoxVolume->isChecked() && !m_ClipPreview) {
    if (ui.checkBoxTetra->isChecked()) {
      if (ui.checkBoxClip->isChecked()) {
        m_ExtrTetras->SetClippingOn();
      } else {
        m_ExtrTetras->SetClippingOff();
      }
      if (forced) {
        m_TetraGeometry->Update();
      }
      m_TetraActor->SetVisibility(1);
    } else {
      m_TetraActor->SetVisibility(0);
    }
    if (ui.checkBoxPyramid->isChecked()) {
      if (ui.checkBoxClip->isChecked()) {
        m_ExtrPyramids->SetClippingOn();
      } else {
        m_ExtrPyramids->SetClippingOff();
      }
      if (forced) {
        m_PyramidGeometry->Update();
      }
      m_PyramidActor->SetVisibility(1);
    } else {
      m_PyramidActor->SetVisibility(0);
    }
    if (ui.checkBoxWedge->isChecked()) {
      if (ui.checkBoxClip->isChecked()) {
        m_ExtrWedges->SetClippingOn();
      } else {
        m_ExtrWedges->SetClippingOff();
      }
      if (forced) {
        m_WedgeGeometry->Update();
      }
      m_WedgeActor->SetVisibility(1);
    } else {
      m_WedgeActor->SetVisibility(0);
    }
    if (ui.checkBoxHexa->isChecked()) {
      if (ui.checkBoxClip->isChecked()) {
        m_ExtrHexes->SetClippingOn();
      } else {
        m_ExtrHexes->SetClippingOff();
      }
      if (forced) {
        m_HexaGeometry->Update();
      }
      m_HexaActor->SetVisibility(1);
    } else {
      m_HexaActor->SetVisibility(0);
    }
    if (ui.checkBoxPoly->isChecked()) {
      if (ui.checkBoxClip->isChecked()) {
        m_ExtrPolyhedra->SetClippingOn();
      } else {
        m_ExtrPolyhedra->SetClippingOff();
      }
      if (forced) {
        m_PolyhedraGeometry->Update();
      }
      m_PolyhedraActor->SetVisibility(1);
    } else {
      m_PolyhedraActor->SetVisibility(0);
    }

  } else {
    m_TetraActor->VisibilityOff();
    m_PyramidActor->VisibilityOff();
    m_WedgeActor->VisibilityOff();
    m_HexaActor->VisibilityOff();
    m_PolyhedraActor->VisibilityOff();
  }
}

void GuiMainWindow::updateActors(bool forced)
{
  if (m_BatchMode) {
    return;
  }
  if (QThread::currentThread() != thread()) {
    // called from an operation's thread: the pipelines and the render window belong to the GUI thread, so it is done
    // there, and the operation waits for it so that the grid is not modified while it is drawn
    QMetaObject::invokeMethod(this, [this, forced]() { updateActorsNow(forced); }, Qt::BlockingQueuedConnection);
    return;
  }
  if (m_Busy) {
    // an operation runs in its thread and owns the grid; the view is updated when it finishes (operationFinished)
    cout << "the view is updated when the running operation has finished" << endl;
    return;
  }
  updateActorsNow(forced);
}

void GuiMainWindow::updateActorsNow(bool forced)
{
  QApplication::setOverrideCursor(QCursor(Qt::WaitCursor));
  try {
    m_Axes->SetInputData(m_Grid);
    updateSurfaceActors(forced);
    updateVolumeActors(forced);
    updateSourceActors();
    updateStatusBar();
  } catch (Error err) {
    err.display();
  }
  // the OpenGL widget draws only on an explicit render -- without it the new pipelines appeared at the next mouse
  // movement (the interactor renders), neither after an operation nor on "Redraw" (2026-11-05)
  getRenderWindow()->Render();
  QApplication::restoreOverrideCursor();
}

void GuiMainWindow::operationFinished()
{
  setIdle();
  if (m_Grid->GetNumberOfPoints()) {
    updateBoundaryCodes(false);
  }
  updateActors();
}

void GuiMainWindow::forceUpdateActors()
{
  if (m_BatchMode) {
    return;
  }
  updateActors(true);
}


double GuiMainWindow::pickMarkerRadius(vec3_t x)
{
  if (m_BatchMode) {
    return 0;
  }
  vtkRenderer *ren = getRenderer();
  if (!ren || !ren->GetActiveCamera()) {
    return 0;
  }
  //
  // World size of a fixed number of pixels, from the camera alone. It deliberately avoids
  // vtkRenderer::WorldToDisplay()/DisplayToWorld(), which mutate renderer state.
  //
  vtkCamera *cam = ren->GetActiveCamera();
  const double num_pixels = 6.0;
  int *size = ren->GetSize();
  if (!size || size[1] <= 0) {
    return 0;
  }
  double world_per_pixel = 0;
  if (cam->GetParallelProjection()) {
    world_per_pixel = 2.0*cam->GetParallelScale()/size[1];
  } else {
    vec3_t x_cam(cam->GetPosition()[0], cam->GetPosition()[1], cam->GetPosition()[2]);
    double dist = (x - x_cam).abs();
    world_per_pixel = 2.0*dist*tan(0.5*GeometryTools::deg2rad(cam->GetViewAngle()))/size[1];
  }
  double r = num_pixels*world_per_pixel;
  if (!(r > 0) || r != r) {
    return 0;
  }
  double bounds[6];
  m_Grid->GetBounds(bounds);
  double dx = bounds[1] - bounds[0];
  double dy = bounds[3] - bounds[2];
  double dz = bounds[5] - bounds[4];
  double diagonal = sqrt(dx*dx + dy*dy + dz*dz);
  if (diagonal > 0) {
    r = min(r, 0.02*diagonal);
  }
  return r;
}

void GuiMainWindow::updatePickMarkerSize()
{
  if (m_BatchMode || !m_PickActor || !m_PickActor->GetVisibility()) {
    return;
  }
  double c[3];
  m_PickSphere->GetCenter(c);
  vec3_t x(c[0], c[1], c[2]);
  double r = pickMarkerRadius(x);
  // recomputed per render: a wheel zoom moves the camera without picking, and a marker sized
  // only at pick time keeps its world size and swells across the view
  if (r > 0 && fabs(r - m_PickSphere->GetRadius()) > 1e-3*r) {
    m_PickSphere->SetRadius(r);
  }
}

void GuiMainWindow::renderCallBack(vtkObject *caller, unsigned long int eid, void *clientdata, void *calldata)
{
  caller = caller;
  eid = eid;
  clientdata = clientdata;
  calldata = calldata;
  if (THIS) {
    THIS->updatePickMarkerSize();
  }
}

void GuiMainWindow::updatePickerMode()
{
  if (m_BatchMode) {
    return;
  }
  if (!getInteractor()) {
    return;
  }
  if (ui.radioButton_CellPicker->isChecked()) {
    getInteractor()->SetPicker(m_CellPicker);
  } else {
    getInteractor()->SetPicker(m_PointPicker);
    // the picked point is the node nearest to the ray within this fraction of the window
    // diagonal; the VTK default is loose enough to catch a neighbour on a fine mesh
    m_PointPicker->SetTolerance(0.005);
  }
  if (m_Grid->GetNumberOfPoints() == 0) {
    return;   // called once during start-up, before anything has been loaded
  }
  updateActors();
  updateStatusBar();
  getRenderWindow()->Render();
}

void GuiMainWindow::setPickMode(bool a_UseVTKInteractor,bool a_CellPickerMode)
{
  m_UseVTKInteractor=a_UseVTKInteractor;
  if (a_UseVTKInteractor) {
    ui.checkBox_UseVTKInteractor->setCheckState(Qt::Checked);
  } else {
    ui.checkBox_UseVTKInteractor->setCheckState(Qt::Unchecked);
  }
  if (a_CellPickerMode) {
    ui.radioButton_CellPicker->toggle();
  } else {
    ui.radioButton_PointPicker->toggle();
  }
  updatePickerMode();
}

void GuiMainWindow::setUseVTKInteractor(int a_UseVTKInteractor)
{
  m_UseVTKInteractor = a_UseVTKInteractor;
}

bool GuiMainWindow::pickPoint(vtkIdType id_node)
{
  if ((id_node >= 0) && (id_node < m_Grid->GetNumberOfPoints())) {
    vec3_t x(0,0,0);
    m_Grid->GetPoints()->GetPoint(id_node, x.data());
    m_PickSphere->SetCenter(x.data());
    // Compute sphere radius as 1/4 of average adjacent edge length
    vtkSmartPointer<vtkIdList> cell_ids = vtkSmartPointer<vtkIdList>::New();
    m_Grid->GetPointCells(id_node, cell_ids);
    double R = 0;
    int count = 0;
    for (vtkIdType i = 0; i < cell_ids->GetNumberOfIds(); ++i) {
      EG_GET_CELL(cell_ids->GetId(i), m_Grid);
      for (int j = 0; j < num_pts; ++j) {
        if (pts[j] != id_node) {
          vec3_t xp(0,0,0);
          m_Grid->GetPoints()->GetPoint(pts[j], xp.data());
          R += (xp - x).abs();
          ++count;
        }
      }
    }
    R = (count > 0) ? (R / count) * 0.25 : m_ReferenceSize;
    m_ReferenceSize = R;   // the text annotations are scaled with this
    double R_view = pickMarkerRadius(x);
    m_PickSphere->SetRadius(R_view > 0 ? R_view : R);
    m_PickedPoint = id_node;
    m_PickActor->GetProperty()->SetColor(0,0,1);
    m_PickActor->VisibilityOn();
    m_PickedObject = 1;
    return(true);
  } else {
    m_PickActor->VisibilityOff();
    m_PickedObject = 0;
    return(false);
  }
}

bool GuiMainWindow::pickCell(vtkIdType id_cell)
{
  if ((id_cell >= 0) && (id_cell < m_Grid->GetNumberOfCells())) {
    EG_GET_CELL(id_cell, m_Grid);
    vec3_t x(0,0,0);
    for (vtkIdType i = 0; i < num_pts; ++i) {
      vec3_t xp;
      m_Grid->GetPoints()->GetPoint(pts[i], xp.data());
      x += double(1)/num_pts * xp;
    }
    m_PickSphere->SetCenter(x.data());
    double R = 1e99;
    for (vtkIdType i = 0; i < num_pts; ++i) {
      vec3_t xp;
      m_Grid->GetPoints()->GetPoint(pts[i], xp.data());
      R = min(R, 0.25*(xp-x).abs());
    }
    m_ReferenceSize = R; //Used for text annotations too!
    double R_view = pickMarkerRadius(x);
    m_PickSphere->SetRadius(R_view > 0 ? R_view : R);
    m_PickedCell = id_cell;
    m_PickActor->GetProperty()->SetColor(1,0,0);
    m_PickActor->VisibilityOn();
    m_PickedObject = 2;
    return(true);
  } else {
    m_PickActor->VisibilityOff();
    m_PickedObject = 0;
    return(false);
  }
}

void GuiMainWindow::importSTL()
{
  StlReader stl;
  stl();
  //FIXME: emits an error if no file is imported, so check if there is a valid file
  updateBoundaryCodes(true);
  if (m_Grid->GetNumberOfCells()) {
    reportGeometryHealth();
  }
  updateActors();
  updateStatusBar();
  zoomAll();
}

void GuiMainWindow::reportGeometryHealth()
{
  // the same report the batch driver prints after its import: holes, non-manifold edges, faces without area,
  // duplicates, shells with their orientation, overlaps -- named at the import, not three stages later
  try {
    QMap<int, QString> names;
    foreach (int bc, getAllBoundaryCodes()) {
      names[bc] = getBC(bc).getName();
    }
    SurfaceHealthReport health;
    health.run(m_Grid, names);
    health.print();
    if (!health.fatal().isEmpty()) {
      statusBar()->showMessage(QString("geometry: %1 defect(s) -- see the console").arg(health.fatal().size()), 30000);
    }
  } catch (Error err) {
    err.display();
  }
}

void GuiMainWindow::importGmsh1Ascii()
{
  GmshReader gmsh;
  gmsh.setV1Ascii();
  gmsh();
  updateBoundaryCodes(true);
  updateActors();
  updateStatusBar();
  zoomAll();
}

void GuiMainWindow::exportGmsh1Ascii()
{
  GmshWriter gmsh;
  gmsh.setV1Ascii();
  gmsh();
}

void GuiMainWindow::importGmsh2Ascii()
{
  GmshReader gmsh;
  gmsh.setV2Ascii();
  gmsh();
  updateBoundaryCodes(true);
  updateActors();
  updateStatusBar();
  zoomAll();
}

void GuiMainWindow::exportGmsh2Ascii()
{
  GmshWriter gmsh;
  gmsh.setV2Ascii();
  gmsh();
}

void GuiMainWindow::exportNeutral()
{
  NeutralWriter neutral;
  neutral();
}

void GuiMainWindow::zoomAll()
{
  if (m_BatchMode) {
    return;
  }
  getRenderer()->ResetCamera();
  getRenderWindow()->Render();
}

void GuiMainWindow::zoomOnPickedObject()
{
  if (!m_PickActor->GetVisibility()) {
    return;
  }
  // frame a neighbourhood of the pick, not the marker: the marker is a fixed number of
  // pixels across. This also puts the FOCAL POINT on the pick, so the wheel then dollies
  // towards it instead of towards the centre of the domain.
  double c[3];
  m_PickSphere->GetCenter(c);
  double h = 20*m_ReferenceSize;
  if (!(h > 0)) {
    getRenderer()->ResetCamera(m_PickActor->GetBounds());
  } else {
    double bounds[6] = {c[0] - h, c[0] + h, c[1] - h, c[1] + h, c[2] - h, c[2] + h};
    getRenderer()->ResetCamera(bounds);
  }
  getRenderWindow()->Render();
}

void GuiMainWindow::centreView()
{
  if (m_BatchMode) {
    return;
  }
  vtkRenderer *ren = getRenderer();
  if (!ren) {
    return;
  }
  vtkCamera *cam = ren->GetActiveCamera();
  if (!cam) {
    return;
  }
  int *size = ren->GetSize();
  if (!size || size[0] <= 0 || size[1] <= 0) {
    return;
  }
  //
  // The wheel dollies the camera TOWARDS THE FOCAL POINT, so the camera can never get closer
  // to the geometry than the focal point is. zoomAll() leaves the focal point in the middle of
  // the domain, which is empty space, and there the magnification saturates: the surface stops
  // growing however much the wheel is turned. Putting the focal point onto the surface removes
  // that limit -- the camera then converges on the surface itself.
  //
  // The surface is looked for in the middle of the view first, then on two rings around it, so
  // the action still works when the very centre happens to look past the geometry.
  //
  double fx[] = {0.0,  0.10,  0.00, -0.10,  0.00,  0.25,  0.00, -0.25,  0.00};
  double fy[] = {0.0,  0.00,  0.10,  0.00, -0.10,  0.00,  0.25,  0.00, -0.25};
  // A picker of its own: m_CellPicker carries the observer which displays the pick marker and it
  // holds the user's current pick -- looking for the surface must neither pick a cell nor disturb
  // a node or a cell which has been picked.
  //
  vec3_t x_target(0, 0, 0);
  bool found = false;
  vtkSmartPointer<vtkCellPicker> ray_picker = vtkSmartPointer<vtkCellPicker>::New();
  ray_picker->SetTolerance(m_CellPicker->GetTolerance());
  for (int i = 0; i < 9 && !found; ++i) {
    int x = int(0.5*size[0] + fx[i]*size[0]);
    int y = int(0.5*size[1] + fy[i]*size[1]);
    if (ray_picker->Pick(x, y, 0, ren)) {
      double p[3];
      ray_picker->GetPickPosition(p);
      x_target = vec3_t(p[0], p[1], p[2]);
      found = true;
    }
  }
  if (!found) {
    cout << "centre view: no surface in the middle of the view" << endl;
    return;
  }
  vec3_t x_cam(cam->GetPosition()[0], cam->GetPosition()[1], cam->GetPosition()[2]);
  if ((x_target - x_cam).abs() < 1e-30) {
    return;
  }
  cam->SetFocalPoint(x_target[0], x_target[1], x_target[2]);
  cam->OrthogonalizeViewUp();
  ren->ResetCameraClippingRange();
  getRenderWindow()->Render();
  cout << "centre view: focal point on the surface at ("
       << x_target[0] << ", " << x_target[1] << ", " << x_target[2] << ")" << endl;
}

void GuiMainWindow::deselectAll()
{
  cout << "void GuiMainWindow::deselectAll()" << endl;
  m_PickActor->VisibilityOff();
  updateActors();
}

///\todo Should display a window
void GuiMainWindow::info()
{
  ShowInfo info(ui.radioButton_CellPicker->isChecked(), m_PickedPoint, m_PickedCell);
  info();
}

void GuiMainWindow::applyUndoSettings()
{
  getSet("General", "undo: enabled", true, m_UndoEnabled);
  int ram_mb  = 0;
  int disk_mb = 32768;
  getSet("General", "undo: RAM budget (MB, 0 = automatic: half of the available memory)", 0, ram_mb);
  getSet("General", "undo: disk budget (MB, 0 = no disk tier)", 32768, disk_mb);
  QString default_dir = QDir::tempPath();
#ifdef Q_OS_LINUX
  if (QDir("/var/tmp").exists()) {
    default_dir = "/var/tmp";   // /tmp is a RAM file system on many systems
  }
#endif
  QString dir;
  getSet("General", "undo: disk directory", default_dir, dir, 2);
  m_UndoStack.setRamBudget(qint64(ram_mb) * 1024 * 1024);
  m_UndoStack.setDiskBudget(qint64(disk_mb) * 1024 * 1024);
  m_UndoStack.setDirectory(dir);
  if (!m_UndoEnabled) {
    m_UndoStack.clear();
  }
  updateUndoActions();
}

QString GuiMainWindow::caseXml()
{
  saveBC();
  savePhysicalBoundaryConditions();
  return m_XmlHandler->toBuffer();
}

bool GuiMainWindow::restoreCaseXml(QString xml)
{
  if (!m_XmlHandler->fromBuffer(xml)) {
    return false;
  }
  openBC();
  openPhysicalBoundaryConditions();
  return true;
}

int GuiMainWindow::undoSnapshot(QString label)
{
  if (!m_UndoEnabled || m_BatchMode || m_Grid->GetNumberOfPoints() == 0) {
    return 0;
  }
  QString why;
  GridUndoStack::Tier tier = m_UndoStack.push(m_Grid, caseXml(), label, why);
  if (tier == GridUndoStack::NoTier) {
    cout << "undo: no snapshot before " << qPrintable(label) << " -- " << qPrintable(why) << endl;
  } else if (tier == GridUndoStack::DiskTier) {
    cout << "undo: the snapshot before " << qPrintable(label) << " went to disk ("
         << qPrintable(GridUndoStack::humanSize(GridUndoStack::gridBytes(m_Grid))) << ")" << endl;
  }
  updateUndoActions();
  return tier == GridUndoStack::NoTier ? 0 : m_UndoStack.topSeq();
}

void GuiMainWindow::undoDiscard(int seq)
{
  if (seq > 0) {
    m_UndoStack.discard(seq);
    updateUndoActions();
  }
}

void GuiMainWindow::undoClear()
{
  m_UndoStack.clear();
  updateUndoActions();
}

QString GuiMainWindow::undoSummary()
{
  return m_UndoStack.summary();
}

void GuiMainWindow::updateUndoActions()
{
  // while an operation runs in its thread the grid is its own: the actions (menu, toolbar, shortcuts) are off until operationFinished
  bool can_undo = m_UndoEnabled && !m_Busy && m_UndoStack.canUndo();
  bool can_redo = m_UndoEnabled && !m_Busy && m_UndoStack.canRedo();
  ui.actionUndo->setEnabled(can_undo);
  ui.actionRedo->setEnabled(can_redo);
  ui.actionUndo->setText(m_UndoStack.canUndo() ? "Undo " + m_UndoStack.undoLabel() : "Undo");
  ui.actionRedo->setText(m_UndoStack.canRedo() ? "Redo " + m_UndoStack.redoLabel() : "Redo");
  QString tip = m_UndoEnabled ? m_UndoStack.summary() : "undo is switched off in the settings";
  if (m_UndoEnabled && m_Busy) {
    tip += " -- not while an operation is running";
  }
  ui.actionUndo->setToolTip(tip);
  ui.actionRedo->setToolTip(ui.actionUndo->toolTip());
}

void GuiMainWindow::afterUndoRedo()
{
  if (m_Grid->GetNumberOfPoints()) {
    updateBoundaryCodes(false);
  }
  createIndices(m_Grid);
  m_Grid->Modified();
  setUnsaved(true);
  updateActors();
  updateStatusBar();
  updateUndoActions();
}

bool GuiMainWindow::undoSteps(int offset)
{
  if (!m_UndoEnabled || offset == 0) {
    return false;
  }
  if (!tryLock()) {
    QMessageBox::warning(this, "not permitted", "Undo and redo are not possible while an operation is running.");
    return false;
  }
  QApplication::setOverrideCursor(QCursor(Qt::WaitCursor));
  QString what = offset < 0 ? "undo" : "redo";
  QString label, why;
  bool ok = true;
  int done = 0;
  while (ok && done < qAbs(offset)) {
    QString xml;
    if (offset < 0) {
      if (!m_UndoStack.canUndo()) { why = "nothing to undo"; ok = false; break; }
      label = m_UndoStack.undoLabel();
      ok = m_UndoStack.undo(m_Grid, caseXml(), xml, why);
    } else {
      if (!m_UndoStack.canRedo()) { why = "nothing to redo"; ok = false; break; }
      label = m_UndoStack.redoLabel();
      ok = m_UndoStack.redo(m_Grid, caseXml(), xml, why);
    }
    if (ok) {
      ok = restoreCaseXml(xml);   // also the base of the next step's "current" XML
      if (!ok) {
        why = "the case's XML of the snapshot could not be restored";
      }
    }
    if (ok) {
      ++done;
    }
  }
  unlock();
  afterUndoRedo();
  QApplication::restoreOverrideCursor();
  if (ok) {
    QString msg = what + ": " + label;
    if (done > 1) {
      msg += QString(" (%1 steps)").arg(done);
    }
    cout << qPrintable(msg) << " -- " << qPrintable(m_UndoStack.summary()) << endl;
  } else {
    cout << qPrintable(what) << " of " << qPrintable(label) << " failed: " << qPrintable(why) << endl;
    QMessageBox::critical(this, what, what + " of " + label + " failed:\n" + why);
  }
  return ok;
}

void GuiMainWindow::undo()
{
  undoSteps(-1);
}

void GuiMainWindow::redo()
{
  undoSteps(1);
}

void GuiMainWindow::undoHistory()
{
  QDialog dialog(this);
  dialog.setWindowTitle("Undo history");
  dialog.resize(640, 400);
  QVBoxLayout *layout = new QVBoxLayout(&dialog);
  QLabel *summary = new QLabel(&dialog);
  QListWidget *list = new QListWidget(&dialog);
  list->setFont(QFontDatabase::systemFont(QFontDatabase::FixedFont));
  QDialogButtonBox *buttons = new QDialogButtonBox(QDialogButtonBox::Close, &dialog);
  QPushButton *jump = buttons->addButton("Jump to the selected state", QDialogButtonBox::ActionRole);
  layout->addWidget(summary);
  layout->addWidget(list);
  layout->addWidget(buttons);

  auto fill = [&]() {
    list->clear();
    QListWidgetItem *current = NULL;
    auto add_current = [&]() {
      current = new QListWidgetItem(QString("%1  %2").arg("", 4).arg("current state"), list);
      current->setData(Qt::UserRole, 0);
      QFont bold = list->font();
      bold.setBold(true);
      current->setFont(bold);
    };
    foreach (const GridUndoStack::Step &s, m_UndoStack.steps()) {
      if (s.offset > 0 && !current) {
        add_current();
      }
      QString when  = s.offset < 0 ? QString("before %1").arg(s.label) : QString("after %1").arg(s.label);
      QString where = s.tier == GridUndoStack::RamTier ? "RAM " : "disk";
      QString dist  = s.offset < 0 ? QString("%1 back").arg(-s.offset) : QString("%1 forward").arg(s.offset);
      QListWidgetItem *item = new QListWidgetItem(QString("%1  %2  %3 %4  (%5)").arg(s.seq, 4).arg(when, -40).arg(where).arg(GridUndoStack::humanSize(s.bytes), 7).arg(dist), list);
      item->setData(Qt::UserRole, s.offset);
    }
    if (!current) {
      add_current();
    }
    list->setCurrentItem(current);
    jump->setEnabled(!m_Busy);
    QString hint;
    if (m_Busy) {
      hint = " -- an operation is running, no jumping until it has finished";
    } else if (m_UndoStack.canUndo() || m_UndoStack.canRedo()) {
      hint = " -- double-click a line or press the button to jump there";
    }
    summary->setText(m_UndoStack.summary() + hint);
  };
  auto jump_to = [&](QListWidgetItem *item) {
    if (!item) {
      return;
    }
    int offset = item->data(Qt::UserRole).toInt();
    if (offset != 0 && !m_Busy && undoSteps(offset)) {
      fill();
    }
  };
  connect(list, &QListWidget::itemDoubleClicked, &dialog, jump_to);
  connect(jump, &QPushButton::clicked, &dialog, [&]() { jump_to(list->currentItem()); });
  connect(buttons, &QDialogButtonBox::rejected, &dialog, &QDialog::reject);
  fill();
  dialog.exec();
}

QString GuiMainWindow::getXmlSection(QString name)
{
  return m_XmlHandler->getXmlSection(name);
}

void GuiMainWindow::setXmlSection(QString name, QString contents)
{
  m_XmlHandler->setXmlSection(name,contents);
}

//
// The view is part of the case: the camera, which boundary codes are hidden, the display options (surface and
// volume elements, the cell types, the sources, the colouring by a node field, the mesh edges, the axes, the
// orthogonal projection) and the clipping plane go into the section engrid/view as "v1" and one "key value" per
// line. On opening a case the section is applied after the grid is loaded; a key the section does not have keeps
// the window's state, an unknown key is ignored, and a case saved without the section (before 2026-10-25) opens
// as it always did: everything visible, the camera reset on the grid. The batch neither writes the section (it
// has no view) nor reads it, so a --from-case run keeps the view its input case had.
//
void GuiMainWindow::storeViewSettings()
{
  if (m_BatchMode) {
    return;
  }
  QString buffer;
  QTextStream out(&buffer, QIODevice::WriteOnly);
  out.setRealNumberPrecision(12);
  auto v3 = [&](const char *key, const double *x) { out << key << " " << x[0] << " " << x[1] << " " << x[2] << "\n"; };
  out << "v1\n";
  vtkCamera *cam = getRenderer()->GetActiveCamera();
  v3("camera_position", cam->GetPosition());
  v3("camera_focal_point", cam->GetFocalPoint());
  v3("camera_view_up", cam->GetViewUp());
  out << "camera_view_angle " << cam->GetViewAngle() << "\n";
  out << "camera_parallel_scale " << cam->GetParallelScale() << "\n";
  out << "orthogonal " << int(ui.actionViewOrthogonal->isChecked()) << "\n";
  out << "axes " << int(ui.actionViewAxes->isChecked()) << "\n";
  out << "mesh_edges " << int(ui.actionViewMeshEdges->isChecked()) << "\n";
  // the hidden codes rather than the visible ones: a code the case gets later shows up
  QList<int> hidden;
  foreach (int bc, m_AllBoundaryCodes) {
    if (!m_DisplayBoundaryCodes.contains(bc)) {
      hidden << bc;
    }
  }
  std::sort(hidden.begin(), hidden.end());
  out << "hidden_bcs";
  foreach (int bc, hidden) {
    out << " " << bc;
  }
  out << "\n";
  out << "surface " << int(ui.checkBoxSurface->isChecked()) << "\n";
  out << "volume " << int(ui.checkBoxVolume->isChecked()) << "\n";
  out << "tetra " << int(ui.checkBoxTetra->isChecked()) << "\n";
  out << "pyramid " << int(ui.checkBoxPyramid->isChecked()) << "\n";
  out << "wedge " << int(ui.checkBoxWedge->isChecked()) << "\n";
  out << "hexa " << int(ui.checkBoxHexa->isChecked()) << "\n";
  out << "poly " << int(ui.checkBoxPoly->isChecked()) << "\n";
  out << "sources " << int(ui.checkBoxSources->isChecked()) << "\n";
  out << "source_opacity " << ui.doubleSpinBoxSourceOpacity->value() << "\n";
  out << "clip " << int(ui.checkBoxClip->isChecked()) << "\n";
  vec3_t clip_point(ui.lineEditClipX->text().toDouble(), ui.lineEditClipY->text().toDouble(), ui.lineEditClipZ->text().toDouble());
  vec3_t clip_normal(ui.lineEditClipNX->text().toDouble(), ui.lineEditClipNY->text().toDouble(), ui.lineEditClipNZ->text().toDouble());
  v3("clip_point", clip_point.data());
  v3("clip_normal", clip_normal.data());
  out << "clip_offset " << ui.lineEditOffset->text().toDouble() << "\n";
  out << "field " << ui.comboBox_Field->currentText() << "\n";
  out << "field_range " << ui.doubleSpinBox_FieldMin->value() << " " << ui.doubleSpinBox_FieldMax->value() << "\n";
  out << "legend " << int(ui.checkBox_Legend->isChecked()) << "\n";
  out << "hue " << ui.doubleSpinBox_HueMin->value() << " " << ui.doubleSpinBox_HueMax->value() << "\n";
  out << "colors " << ui.spinBox_Color->value() << "\n";
  setXmlSection("engrid/view", buffer);
}

void GuiMainWindow::restoreViewSettings()
{
  if (m_BatchMode) {
    return;
  }
  QString buffer = getXmlSection("engrid/view");
  if (buffer.trimmed().isEmpty()) {
    return;
  }
  QMap<QString, QString> kv;
  foreach (QString line, buffer.split("\n")) {
    line = line.trimmed();
    int sep = line.indexOf(' ');
    if (sep > 0) {
      kv[line.left(sep)] = line.mid(sep + 1).trimmed();
    } else if (!line.isEmpty()) {
      kv[line] = "";
    }
  }
  auto num  = [&](const char *key, double &v) { if (kv.contains(key)) { bool ok; double x = kv[key].toDouble(&ok); if (ok) v = x; } };
  auto flag = [&](const char *key, bool &v)   { if (kv.contains(key)) v = (kv[key] == "1" || kv[key] == "true"); };
  auto vec  = [&](const char *key, vec3_t &v) {
    if (kv.contains(key)) {
      QStringList parts = kv[key].split(' ', Qt::SkipEmptyParts);
      if (parts.size() == 3) {
        bool ok[3];
        vec3_t w(parts[0].toDouble(&ok[0]), parts[1].toDouble(&ok[1]), parts[2].toDouble(&ok[2]));
        if (ok[0] && ok[1] && ok[2]) v = w;
      }
    }
  };
  auto check = [&](const char *key, QCheckBox *box) { bool b = box->isChecked(); flag(key, b); box->setChecked(b); };

  // the hidden boundary codes (the grid's codes are all visible after openGrid)
  if (kv.contains("hidden_bcs")) {
    foreach (QString txt, kv["hidden_bcs"].split(' ', Qt::SkipEmptyParts)) {
      bool ok;
      int bc = txt.toInt(&ok);
      if (ok) m_DisplayBoundaryCodes.remove(bc);
    }
    m_BCodesFilter->SetBoundaryCodes(m_DisplayBoundaryCodes);
  }

  // the display options (the boxes have no slots of their own: the redraw below applies them)
  check("surface", ui.checkBoxSurface);
  check("volume", ui.checkBoxVolume);
  check("tetra", ui.checkBoxTetra);
  check("pyramid", ui.checkBoxPyramid);
  check("wedge", ui.checkBoxWedge);
  check("hexa", ui.checkBoxHexa);
  check("poly", ui.checkBoxPoly);
  check("sources", ui.checkBoxSources);
  check("legend", ui.checkBox_Legend);
  {
    double opacity = ui.doubleSpinBoxSourceOpacity->value();
    num("source_opacity", opacity);
    ui.doubleSpinBoxSourceOpacity->setValue(opacity);
    double hue_min = ui.doubleSpinBox_HueMin->value(), hue_max = ui.doubleSpinBox_HueMax->value();
    if (kv.contains("hue")) {
      QStringList parts = kv["hue"].split(' ', Qt::SkipEmptyParts);
      if (parts.size() == 2) { hue_min = parts[0].toDouble(); hue_max = parts[1].toDouble(); }
    }
    ui.doubleSpinBox_HueMin->setValue(hue_min);
    ui.doubleSpinBox_HueMax->setValue(hue_max);
    double colors = ui.spinBox_Color->value();
    num("colors", colors);
    ui.spinBox_Color->setValue(int(colors + 0.5));
  }
  // the node field by name (the box holds the grid's fields since openGrid; an unknown name is "None"), then the
  // range: the spin boxes take the stored range so that the values fit, the redraw narrows it to the field's data
  if (kv.contains("field")) {
    int idx = ui.comboBox_Field->findText(kv["field"]);
    ui.comboBox_Field->setCurrentIndex(idx >= 0 ? idx : 0);
  }
  if (kv.contains("field_range")) {
    QStringList parts = kv["field_range"].split(' ', Qt::SkipEmptyParts);
    if (parts.size() == 2) {
      double lo = parts[0].toDouble(), hi = parts[1].toDouble();
      ui.doubleSpinBox_FieldMin->setRange(std::min(lo, hi), std::max(lo, hi));
      ui.doubleSpinBox_FieldMax->setRange(std::min(lo, hi), std::max(lo, hi));
      ui.doubleSpinBox_FieldMin->setValue(lo);
      ui.doubleSpinBox_FieldMax->setValue(hi);
    }
  }

  // the clipping plane: its point and normal as the fields show them, the offset along the normal as the slider
  // has it (the extractors get point + offset x normal), the slider's range from the grid's extent as the quick
  // clip buttons set it
  {
    vec3_t point(ui.lineEditClipX->text().toDouble(), ui.lineEditClipY->text().toDouble(), ui.lineEditClipZ->text().toDouble());
    vec3_t normal(ui.lineEditClipNX->text().toDouble(), ui.lineEditClipNY->text().toDouble(), ui.lineEditClipNZ->text().toDouble());
    double offset = ui.lineEditOffset->text().toDouble();
    vec("clip_point", point);
    vec("clip_normal", normal);
    num("clip_offset", offset);
    m_ClipBBoxCentre = point;
    m_ClipNormal     = normal;
    m_ClipAxisExtent = 1.0;
    if (m_Grid->GetNumberOfPoints() > 0) {
      double bounds[6];
      m_Grid->GetBounds(bounds);
      m_ClipAxisExtent = fabs(normal[0])*0.5*(bounds[1] - bounds[0]) + fabs(normal[1])*0.5*(bounds[3] - bounds[2]) + fabs(normal[2])*0.5*(bounds[5] - bounds[4]);
    }
    QLineEdit *edits[7] = { ui.lineEditClipX, ui.lineEditClipY, ui.lineEditClipZ, ui.lineEditClipNX, ui.lineEditClipNY, ui.lineEditClipNZ, ui.lineEditOffset };
    double values[7] = { point[0], point[1], point[2], normal[0], normal[1], normal[2], offset };
    for (int i = 0; i < 7; ++i) {
      edits[i]->blockSignals(true);
      edits[i]->setText(QString::number(values[i]));
      edits[i]->blockSignals(false);
    }
    int slider = 0;
    if (m_ClipAxisExtent > 1e-10) {
      slider = qBound(-100, int(offset/m_ClipAxisExtent*100.0), 100);
    }
    ui.horizontalSliderClipOffset->blockSignals(true);
    ui.horizontalSliderClipOffset->setValue(slider);
    ui.horizontalSliderClipOffset->blockSignals(false);
    setClipOrigin(point + offset*normal);
    setClipNormal(normal);
    check("clip", ui.checkBoxClip);
  }

  // the camera (zoomAll has just reset it on the grid); the actions' slots apply the axes, the edges and the projection
  {
    vtkCamera *cam = getRenderer()->GetActiveCamera();
    vec3_t position(cam->GetPosition()), focal(cam->GetFocalPoint()), up(cam->GetViewUp());
    double angle = cam->GetViewAngle(), scale = cam->GetParallelScale();
    vec("camera_position", position);
    vec("camera_focal_point", focal);
    vec("camera_view_up", up);
    num("camera_view_angle", angle);
    num("camera_parallel_scale", scale);
    if ((position - focal).abs() > 0 && up.abs() > 0 && angle > 0 && scale > 0) {
      cam->SetPosition(position.data());
      cam->SetFocalPoint(focal.data());
      cam->SetViewUp(up.data());
      cam->SetViewAngle(angle);
      cam->SetParallelScale(scale);
      cam->OrthogonalizeViewUp();
    }
    QAction *actions[3] = { ui.actionViewOrthogonal, ui.actionViewAxes, ui.actionViewMeshEdges };
    const char *keys[3] = { "orthogonal", "axes", "mesh_edges" };
    for (int i = 0; i < 3; ++i) {
      bool on = actions[i]->isChecked();
      flag(keys[i], on);
      actions[i]->blockSignals(true);
      actions[i]->setChecked(on);
      actions[i]->blockSignals(false);
    }
  }
  forceUpdateActors();
  setViewingMode();
  setAxesVisibility();
  setMeshEdgeVisibility();
  getRenderer()->ResetCameraClippingRange();
  getRenderWindow()->Render();
}

void GuiMainWindow::openPhysicalBoundaryConditions()
{
  m_PhysicalBoundaryConditionsMap.clear();
  QString buffer = getXmlSection("engrid/physical").trimmed();
  QStringList lines = buffer.split("\n");
  foreach (QString line, lines) {
    line = line.trimmed();
    QStringList parts = line.split(";", Qt::SkipEmptyParts);
    if (parts.size() > 0) {
      QStringList words = parts[0].split(" ", Qt::SkipEmptyParts);
      int index = words[0].trimmed().toInt();
      QString name = words[1].trimmed();
      QString type = words[2].trimmed();
      if ((name != "") && (type != "")) {
        PhysicalBoundaryCondition PBC;
        PBC.setName(name);
        PBC.setType(type);
        if (PBC.getNumVars() == parts.size() - 1) {
          PBC.setIndex(index);
          for (int i = 0; i < PBC.getNumVars(); ++i) {
            QStringList words = parts[i+1].split("=");
            PBC.setValueFromString(i, words[1].trimmed());
          }
          m_PhysicalBoundaryConditionsMap[name] = PBC;
        }
      }
    }
  }
}

void GuiMainWindow::savePhysicalBoundaryConditions()
{
  QString buffer("");
  QTextStream f(&buffer, QIODevice::WriteOnly);
  foreach (PhysicalBoundaryCondition PBC, m_PhysicalBoundaryConditionsMap) {
    f << PBC.xmlText() << "\n";
  }
  setXmlSection("engrid/physical", buffer);
}

void GuiMainWindow::openBC()
{
  m_bcmap.clear();
  m_VolMap.clear();
  QString buffer = getXmlSection("engrid/bc");
  QTextStream f(&buffer, QIODevice::ReadOnly);
  while (!f.atEnd()) {
    QString name, type;
    int i;
    f >> i >> name >> type;
    if(name!="" && type!="") {
      if (i > 0) {
        m_bcmap[i] = BoundaryCondition(name,type,i);
      } else {
        VolumeDefinition V(name, -i);
        QString text = type.replace(",", " ").replace(":", " ");
        QTextStream s(&text);
        while (!s.atEnd()) {
          QString bc_txt, sign_txt;
          s >> bc_txt >> sign_txt;
          V.addBC(bc_txt.toInt(), sign_txt.toInt());
        }
        m_VolMap[name] = V;
      }
    }
  }
}

void GuiMainWindow::saveBC()
{
  QString buffer("");
  QTextStream f(&buffer, QIODevice::WriteOnly);
  f << "\n";
  // every code with a name is written, not only those on a surface cell right now: after the shell layer the wall
  // triangles are prism bases and only the far field and the layer top remain as surface cells, so a layer case lost
  // its wall names and a --from-case rerun failed on the rules ("unknown boundary name", 2026-10-26)
  QSet<int> codes = m_AllBoundaryCodes;
  foreach (int i, m_bcmap.keys()) {
    if (i > 0) codes.insert(i);
  }
  QList<int> sorted_codes = codes.values();
  std::sort(sorted_codes.begin(), sorted_codes.end());
  foreach (int i, sorted_codes) {
    BoundaryCondition bc = m_bcmap[i];
    f << i << " " << bc.getName() << " " << bc.getType() << "\n";
  }
  foreach (VolumeDefinition V, m_VolMap) {
    QString dirs = "";
    bool first = true;
    foreach (int i, m_AllBoundaryCodes) {
      BoundaryCondition bc = m_bcmap[i];
      if (!first) {
        dirs += ",";
      } else {
        first = false;
      }
      QString num;
      num.setNum(i);
      dirs += num + ":";
      num.setNum(V.getSign(i));
      dirs += num;
    }
    f << "-" << V.getVC() << " " << V.getName() << " " << dirs << "\n";
  }
  setXmlSection("engrid/bc", buffer);
}

void GuiMainWindow::openGrid(QString file_name)
{
  file_name += ".vtu";
  EG_VTKSP(vtkXMLUnstructuredGridReader,vtu);
  vtu->SetFileName(qPrintable(file_name));
  vtu->Update();
  m_Grid->DeepCopy(vtu->GetOutput());
  if (m_Grid->GetPointData()->GetArray("node_meshdensity_current")) {
    m_Grid->GetPointData()->RemoveArray("node_meshdensity_current");
  }
  if (m_Grid->GetCellData()->GetArray("cell_VA")) {
    m_Grid->GetCellData()->RemoveArray("cell_VA");
  }
  createBasicFields(m_Grid, m_Grid->GetNumberOfCells(), m_Grid->GetNumberOfPoints());
  openBC();
  openPhysicalBoundaryConditions();
  updateBoundaryCodes(true);
  createIndices(m_Grid);
  updateActors();
  updateStatusBar();
  zoomAll();
}

///\todo I think this should also be a done by a subclass of IOOperation just like for import operations
void GuiMainWindow::open()
{
  QString file_name = QFileDialog::getOpenFileName(NULL, "open grid from file", getCwd(), "enGrid case files (*.egc *.EGC);; legacy grid files(*.vtu *.VTU)");
  if (!file_name.isNull()) {
    this->open(file_name);
  }
}

void GuiMainWindow::open(QString file_name, bool update_current_filename)
{
  cout << "Opening " << qPrintable(file_name) << endl;

  //QFileInfo file_info(file_name);
  bool no_case_file = false;
  QString file_extension = getExtension(file_name);
  QString grid_file_name = file_name;
  if (file_extension.toLower() == "vtu") {
    no_case_file = true;
    grid_file_name = stripFromExtension(file_name);
  }
  if (!no_case_file) {
    if(!m_XmlHandler->openXml(file_name)) {
      if (m_BatchMode) {
        EG_ERR_RETURN("Error reading enGrid case file: " + file_name);
      }
      QMessageBox::critical(this, tr("Open failed"), tr("Error reading enGrid case file:\n%1").arg(file_name));
      return;
    }
    m_SettingsDirectory = QFileInfo(file_name).absolutePath();   // the settings of this run come from the case: a geometry source's relative file is looked for beside it (a --from-case batch run keeps its output case elsewhere)
  }
  if(update_current_filename) {
    GuiMainWindow::setCwd(QFileInfo(file_name).absolutePath());
  }
  resetCadInterfaces();
  {
    QFile geo_file(file_name + ".geo.vtu");
    if (geo_file.exists()) {
      openGrid(file_name + ".geo");
      storeCadInterfaces(true);
    }
  }
  openGrid(grid_file_name);
  if (m_FeatureTree) {
    // m_Grid was the background geometry a moment ago and is the working mesh now; the ids
    // which came out of the .vtu are a warm start and are validated against the tree
    m_FeatureTree->imprintGeometric(m_Grid);
    // the lines the case's angle has and the saved types do not know (a case saved with another angle): nodes
    // right on them adopt them; the node types follow at the next surface operation (2026-10-22)
    m_FeatureTree->adoptEntitiesNearLines(m_Grid, 0.2);
  }
  openBC();
  openPhysicalBoundaryConditions();
  if (update_current_filename) {
    // the view the case was saved with (not on an undo/redo step: the view stays where the user has it)
    restoreViewSettings();
  }
  // update current filename
  if(update_current_filename) m_CurrentFilename = stripFromExtension(file_name) + ".egc";
  setWindowTitle(m_CurrentFilename + " - enGrid");
  setUnsaved(false);

  if(update_current_filename) {
    this->addRecentFile(file_name,QDateTime::currentDateTime());
    m_qset.setValue("LatestFile",file_name);
  }
  undoClear();   // another case: the history of the previous one goes
}

QString GuiMainWindow::saveAs(QString file_name, bool update_current_filename)
{
  QString buffer = m_XmlHandler->getBuffer(0);
  if(update_current_filename) {
    QApplication::setOverrideCursor(QCursor(Qt::WaitCursor));
  }
  QFileInfo file_info(file_name);
  if (file_info.suffix().toLower() != "egc") {
    file_name += ".egc";
  }
  if(update_current_filename) {
    GuiMainWindow::setCwd(file_info.absolutePath());
    m_CurrentFilename = file_name;
  }
  if(!saveGrid(m_Grid, file_name)) {
    QMessageBox::critical(this, QObject::tr("Save failed"), QObject::tr("The grid could not be saved as:\n%1").arg(file_name));
  }
  saveBC();
  savePhysicalBoundaryConditions();
  storeViewSettings();
  m_XmlHandler->saveXml(file_name);
  setWindowTitle(m_CurrentFilename + " - enGrid");
  setUnsaved(false);
  if(update_current_filename) {
    QApplication::restoreOverrideCursor();
  }
  if(update_current_filename) {
    this->addRecentFile(file_name,QDateTime::currentDateTime());
    m_qset.setValue("LatestFile",file_name);
  }
  return(file_name);
}

void GuiMainWindow::save()
{
  if ( m_CurrentFilename == "untitled.egc" || m_UnSaved ) {

    //FIXME: This is more of a hack than a fix...
    if(GuiMainWindow::tryLock()) {
      GuiMainWindow::unlock(); //must unlock before continuing.
      saveAs();
    } else {
      cout <<endl
           << "WARNING: Please save the project before running the requested operation "
              "or after the current operation is complete."
           <<endl;
    }
  } else {
    saveAs(m_CurrentFilename);
  }
}

void GuiMainWindow::saveAs()
{
  QApplication::restoreOverrideCursor();
  //saveGrid(m_Grid, m_CurrentFilename + ".geo");
  bool geo_file_exists = false;
  QString old_geo_file = m_CurrentFilename + ".geo.vtu";
  {
    if (QFileInfo(old_geo_file).exists()) {
      geo_file_exists = true;
    }
  }
  QFileDialog dialog(NULL, "write case to file", getCwd(), "enGrid case files (*.egc)");
  QFileInfo file_info(m_CurrentFilename);
  dialog.selectFile(file_info.completeBaseName() + ".egc");
  dialog.setAcceptMode(QFileDialog::AcceptSave);
  dialog.setOption(QFileDialog::DontConfirmOverwrite, false);
  if (dialog.exec()) {
    QApplication::setOverrideCursor(QCursor(Qt::WaitCursor));
    QStringList selected_files = dialog.selectedFiles();
    QString file_name = selected_files[0];
    if (!file_name.isNull()) {
      QString new_geo_file = file_name + ".geo.vtu";
      {
        QFile file(new_geo_file);
        file.remove();
      }
      QFile geo_file(old_geo_file);
      geo_file.copy(new_geo_file);
      saveAs(file_name);
    }
  }
  QApplication::restoreOverrideCursor();
}

void GuiMainWindow::updateStatusBar()
{
  QString num, txt = "enGrid is currently busy with an operation ...";
  if (m_Busy || !tryLock()) {
    // an operation owns the grid (busy is set before its thread starts, so the lock may still be free): no counting now
    if (!m_Busy) {
      txt = "";
    }
    m_StatusLabel->setText(txt);
    ui.label_node_cell_info->setText(txt);
    return;
  }
  txt = "";   // a4970471 moved the reset into the branch above: every idle line began with the busy text
  vtkIdType Ncells = m_Grid->GetNumberOfCells();
  vtkIdType Nnodes = m_Grid->GetNumberOfPoints();
  vtkIdType Ntris  = 0;
  vtkIdType Nquads = 0;
  vtkIdType Nplgs  = 0;
  vtkIdType Ntets  = 0;
  vtkIdType Npyras = 0;
  vtkIdType Nprism = 0;
  vtkIdType Nhexas = 0;
  vtkIdType Npolys = 0;
  for (vtkIdType i = 0; i < Ncells; ++i) {
    int ct = m_Grid->GetCellType(i);
    if      (ct == VTK_TRIANGLE)   ++Ntris;
    else if (ct == VTK_QUAD)       ++Nquads;
    else if (ct == VTK_POLYGON)    ++Nplgs;
    else if (ct == VTK_TETRA)      ++Ntets;
    else if (ct == VTK_WEDGE)      ++Nprism;
    else if (ct == VTK_PYRAMID)    ++Npyras;
    else if (ct == VTK_HEXAHEDRON) ++Nhexas;
    else if (ct == VTK_POLYHEDRON) ++Npolys;
  }
  num.setNum(Ntets + Npyras + Nprism + Nhexas + Npolys); txt += num + " volume cells(";
  num.setNum(Ntets);  txt += num + " tetras, ";
  num.setNum(Npyras); txt += num + " pyramids, ";
  num.setNum(Nprism); txt += num + " prisms, ";
  num.setNum(Nhexas); txt += num + " hexas, ";
  num.setNum(Npolys); txt += num + " polys), ";
  num.setNum(Ntris + Nquads + Nplgs); txt += num + " surface cells(";
  num.setNum(Ntris);  txt += num + " triangles, ";
  num.setNum(Nquads); txt += num + " quads, ";
  num.setNum(Nplgs);  txt += num + " polys), ";
  num.setNum(Nnodes); txt += num + " nodes";
  if (m_UndoEnabled) {
    txt += ", " + m_UndoStack.summary();
  }

  if(ui.radioButton_CellPicker->isChecked())
  {
    QString pick_txt = ", picked cell: ";
    vtkIdType id_cell = m_PickedCell;
    if (id_cell < 0 || id_cell>=m_Grid->GetNumberOfCells()) {
      pick_txt += "no cell picked";
    } else {
      EG_GET_CELL(id_cell, m_Grid);
      if      (type_cell == VTK_TRIANGLE)   pick_txt += "tri";
      else if (type_cell == VTK_QUAD)       pick_txt += "qua";
      else if (type_cell == VTK_POLYGON)    pick_txt += "plg";
      else if (type_cell == VTK_TETRA)      pick_txt += "tet";
      else if (type_cell == VTK_PYRAMID)    pick_txt += "pyr";
      else if (type_cell == VTK_WEDGE)      pick_txt += "pri";
      else if (type_cell == VTK_HEXAHEDRON) pick_txt += "hex";
      else if (type_cell == VTK_POLYHEDRON) pick_txt += "pol";
      pick_txt += " [";
      for (int i_pts = 0; i_pts < num_pts; ++i_pts) {
        QString num;
        num.setNum(pts[i_pts]);
        pick_txt += num;
        if (i_pts < num_pts-1) {
          pick_txt += ",";
        }
      }
      pick_txt += "]";
      QString tmp;
      EG_VTKDCC(vtkIntArray, cell_code, m_Grid, "cell_code");
      tmp.setNum(cell_code->GetValue(id_cell));
      pick_txt += " code=" + tmp;
      tmp.setNum(id_cell);
      pick_txt += " id=" + tmp;
    }
    txt += pick_txt;
  }
  else
  {
    QString pick_txt = ", picked node: ";
    vtkIdType id_node = m_PickedPoint;
    if (id_node < 0) {
      pick_txt += "no node picked";
    } else {
      QString tmp;
      EG_VTKDCN(vtkDoubleArray, characteristic_length_desired, m_Grid, "node_meshdensity_desired");
      tmp.setNum(characteristic_length_desired->GetValue(id_node));
      pick_txt += " wanted density=" + tmp;
      EG_VTKDCN(vtkIntArray, node_specified_density, m_Grid, "node_specified_density");
      tmp.setNum(node_specified_density->GetValue(id_node));
      pick_txt += " node_specified_density=" + tmp;
      EG_VTKDCN(vtkCharArray_t, node_type, m_Grid, "node_type");
      pick_txt += " type=" + QString(VertexType2Str( node_type->GetValue(id_node)));
      if (vtkDataArray *layer_type = m_Grid->GetPointData()->GetArray("node_layer_type")) {
        static const char *layer_names[] = { "none", "normal", "edge", "corner" };
        int t = std::max(0, std::min(3, int(layer_type->GetComponent(id_node, 0))));
        pick_txt += QString(" layer type=%1").arg(layer_names[t]);
        if (vtkDataArray *fe = m_Grid->GetPointData()->GetArray("node_feature_edges")) pick_txt += QString(" feature edges=%1").arg(int(fe->GetComponent(id_node, 0)));
      }
      tmp.setNum(id_node);
      pick_txt += " id_node=" + tmp;
    }

    txt += pick_txt;
  }

  m_StatusLabel->setText(txt);
  ui.label_node_cell_info->setText(txt);
  unlock();
}

void GuiMainWindow::selectBoundaryCodes()
{
  GuiSelectBoundaryCodes bcodes;
  bcodes.setDisplayBoundaryCodes(m_DisplayBoundaryCodes);
  bcodes.setBoundaryCodes(m_AllBoundaryCodes);
  bcodes();
  bcodes.getThread().wait();
  bcodes.getSelectedBoundaryCodes(m_DisplayBoundaryCodes);
  m_BCodesFilter->SetBoundaryCodes(m_DisplayBoundaryCodes);
  updateActors();
}

void GuiMainWindow::updateBoundaryCodes(bool all_on)
{
  if (QThread::currentThread() != thread()) {
    // called from an operation's thread (the repair stage loads shell after shell into the grid): the display filter
    // belongs to the GUI thread, so it is done there and the operation waits for it
    QMetaObject::invokeMethod(this, [this, all_on]() { updateBoundaryCodes(all_on); }, Qt::BlockingQueuedConnection);
    return;
  }
  try {
    m_AllBoundaryCodes.clear();
    EG_VTKDCC(vtkIntArray, cell_code, m_Grid, "cell_code");
    for (vtkIdType i = 0; i < m_Grid->GetNumberOfCells(); ++i) {
      int ct = m_Grid->GetCellType(i);
      if ((ct == VTK_TRIANGLE) || (ct == VTK_QUAD) || (ct == VTK_POLYGON)) {
        m_AllBoundaryCodes.insert(cell_code->GetValue(i));
      }
    }
    if (all_on) {
      m_DisplayBoundaryCodes.clear();
      foreach (int bc, m_AllBoundaryCodes) {
        m_DisplayBoundaryCodes.insert(bc);
      }
    } else {
      QSet<int> dbcs;
      foreach (int bc, m_DisplayBoundaryCodes) {
        if (m_AllBoundaryCodes.contains(bc)) {
          dbcs.insert(bc);
        }
      }
      m_DisplayBoundaryCodes.clear();
      foreach (int bc, m_AllBoundaryCodes) {
        if (dbcs.contains(bc)) {
          m_DisplayBoundaryCodes.insert(bc);
        }
      }
    }
    m_BCodesFilter->SetBoundaryCodes(m_DisplayBoundaryCodes);
  } catch (Error err) {
    err.display();
  }
}

void GuiMainWindow::normalExtrusion()
{
  GuiNormalExtrusion extr;
  extr();
  updateBoundaryCodes(false);
  updateActors();
}

void GuiMainWindow::setAxesVisibility()
{
  if (ui.actionViewAxes->isChecked()) {
    m_Axes->VisibilityOn();
  } else {
    m_Axes->VisibilityOff();
  }
  getRenderWindow()->Render();
}

void GuiMainWindow::setMeshEdgeVisibility()
{
  //
  // The edges are drawn one pixel wide whatever the cell is. On a patch tessellated with
  // long thin triangles -- a CAD cylinder is the usual case -- the two edges of a sliver
  // cover the whole triangle as soon as its projected width falls below about two pixels,
  // and the surface turns into a solid blue mass which zooming in makes worse, not better.
  //
  int on = ui.actionViewMeshEdges->isChecked() ? 1 : 0;
  m_SurfaceActor->GetProperty()->SetEdgeVisibility(on);
  m_TetraActor->GetProperty()->SetEdgeVisibility(on);
  m_PyramidActor->GetProperty()->SetEdgeVisibility(on);
  m_WedgeActor->GetProperty()->SetEdgeVisibility(on);
  m_HexaActor->GetProperty()->SetEdgeVisibility(on);
  m_PolyhedraActor->GetProperty()->SetEdgeVisibility(on);
  getRenderWindow()->Render();
}

void GuiMainWindow::setViewingMode()
{
  if (ui.actionViewOrthogonal->isChecked()) getRenderer()->GetActiveCamera()->ParallelProjectionOn();
  else getRenderer()->GetActiveCamera()->ParallelProjectionOff();
  getRenderWindow()->Render();
}

void GuiMainWindow::viewNodeIDs()
{
  int N = m_Grid->GetNumberOfPoints();
  cout<<"N="<<N<<endl;
  if (ui.actionViewNodeIDs->isChecked()) {
    cout<<"Activating node ID view"<<endl;
    m_NodeTextVectorText.resize(N);
    m_NodeTextPolyDataMapper.resize(N);
    m_NodeTextFollower.resize(N);
    for(int i = 0; i < N; ++i){
      m_NodeTextVectorText[i]=vtkVectorText::New();
      QString tmp;
      tmp.setNum(i);
      m_NodeTextVectorText[i]->SetText(qPrintable(tmp));
      m_NodeTextPolyDataMapper[i]=vtkPolyDataMapper::New();
      m_NodeTextPolyDataMapper[i]->SetInputConnection(m_NodeTextVectorText[i]->GetOutputPort());
      m_NodeTextFollower[i]=vtkFollower::New();
      m_NodeTextFollower[i]->SetMapper(m_NodeTextPolyDataMapper[i]);
      m_NodeTextFollower[i]->SetScale(m_ReferenceSize, m_ReferenceSize, m_ReferenceSize);
      vec3_t M;
      m_Grid->GetPoint(i, M.data());
      vec3_t tmp_M = M;
      vec3_t OffSet = m_ReferenceSize*tmp_M.normalise();
      M = M + OffSet;
      m_NodeTextFollower[i]->AddPosition(M[0], M[1], M[2]);
      m_NodeTextFollower[i]->SetCamera(getRenderer()->GetActiveCamera());
      m_NodeTextFollower[i]->GetProperty()->SetColor(0,0,1);
      getRenderer()->AddActor(m_NodeTextFollower[i]);
    }
  }
  else {
    cout<<"Deactivating node ID view"<<endl;
    for(unsigned int i = 0; i < m_NodeTextFollower.size();i++){
      getRenderer()->RemoveActor(m_NodeTextFollower[i]);
      m_NodeTextFollower[i]->Delete();
      m_NodeTextPolyDataMapper[i]->Delete();
      m_NodeTextVectorText[i]->Delete();
    }
    m_NodeTextFollower.clear();
    m_NodeTextPolyDataMapper.clear();
    m_NodeTextVectorText.clear();
  }

  getRenderWindow()->Render();
}

void GuiMainWindow::viewCellIDs()
{
  vtkIdType N = m_Grid->GetNumberOfCells();
  cout<<"N="<<N<<endl;
  if (ui.actionViewCellIDs->isChecked()) {
    cout<<"Activating cell ID view"<<endl;
    m_CellTextVectorText.resize(N);
    m_CellTextPolyDataMapper.resize(N);
    m_CellTextFollower.resize(N);
    for (vtkIdType id_cell = 0; id_cell < N; ++id_cell){
      m_CellTextVectorText[id_cell] = vtkVectorText::New();

      QString tmp;

      if(ui.comboBox_CellTextField->currentIndex()==0) {
        tmp.setNum(id_cell);
      } else if (ui.comboBox_CellTextField->currentIndex()>0) {
        EG_VTKDCC(vtkIntArray, current_cell_field, m_Grid, qPrintable(ui.comboBox_CellTextField->currentText()));
        tmp.setNum(current_cell_field->GetValue(id_cell));
      }
      else EG_BUG;

      m_CellTextVectorText[id_cell]->SetText(qPrintable(tmp));
      m_CellTextPolyDataMapper[id_cell]=vtkPolyDataMapper::New();
      m_CellTextPolyDataMapper[id_cell]->SetInputConnection(m_CellTextVectorText[id_cell]->GetOutputPort());
      m_CellTextFollower[id_cell]=vtkFollower::New();
      m_CellTextFollower[id_cell]->SetMapper(m_CellTextPolyDataMapper[id_cell]);
      m_CellTextFollower[id_cell]->SetScale(m_ReferenceSize, m_ReferenceSize, m_ReferenceSize);
      EG_GET_CELL(id_cell, m_Grid);
      vec3_t Center(0,0,0);
      for (int p = 0; p < num_pts; ++p) {
        vec3_t M;
        m_Grid->GetPoint(pts[p],M.data());
        Center+=M.data();
      }
      vec3_t OffSet = m_ReferenceSize*triNormal(m_Grid, pts[0], pts[1], pts[2]).normalise();
      Center = 1.0/(double)num_pts*Center+OffSet;
      m_CellTextFollower[id_cell]->AddPosition(Center[0], Center[1], Center[2]);
      m_CellTextFollower[id_cell]->SetCamera(getRenderer()->GetActiveCamera());
      m_CellTextFollower[id_cell]->GetProperty()->SetColor(1, 0, 0);
      getRenderer()->AddActor(m_CellTextFollower[id_cell]);
    }
  } else {
    cout<<"Deactivating cell ID view"<<endl;
    for (vtkIdType id_cell = 0; id_cell < (vtkIdType) m_CellTextFollower.size(); ++id_cell) {
      getRenderer()->RemoveActor(m_CellTextFollower[id_cell]);
      m_CellTextFollower[id_cell]->Delete();
      m_CellTextPolyDataMapper[id_cell]->Delete();
      m_CellTextVectorText[id_cell]->Delete();
    }
    m_CellTextFollower.clear();
    m_CellTextPolyDataMapper.clear();
    m_CellTextVectorText.clear();
  }

  getRenderWindow()->Render();
}

void GuiMainWindow::pickCallBack
(
  vtkObject *caller,
  unsigned long int eid,
  void *clientdata,
  void *calldata
)
{
  caller = caller;
  eid = eid;
  clientdata = clientdata;
  calldata = calldata;
  THIS->updateActors();
  THIS->updateStatusBar();
}

void GuiMainWindow::nodeKeyCallBack
(
  vtkObject *caller,
  unsigned long int eid,
  void *clientdata,
  void *calldata
)
{
  eid = eid; calldata = calldata;
  vtkRenderWindowInteractor *rwi = static_cast<vtkRenderWindowInteractor*>(caller);
  if (!rwi) return;
  GuiMainWindow *gmw = static_cast<GuiMainWindow*>(clientdata);
  if (rwi->GetKeyCode() == 'k') {
    // 'k': report the camera to the terminal, so a "cannot zoom in" can be diagnosed.
    // Not 'c' (Check surface integrity), and not j/t/c/a which vtkInteractorStyleSwitch
    // uses, nor the v/s/e/d/i/b of the menu.
    vtkRenderer *ren = gmw->getRenderer();
    vtkCamera *cam = ren->GetActiveCamera();
    double cr[2];
    cam->GetClippingRange(cr);
    double b[6];
    ren->ComputeVisiblePropBounds(b);
    cerr << "camera: " << (cam->GetParallelProjection() ? "parallel" : "perspective")
         << "  distance to focal point " << cam->GetDistance()
         << "  clipping range " << cr[0] << " .. " << cr[1]
         << "  near/distance " << cr[0]/max(cam->GetDistance(), 1e-30) << endl;
    cerr << "        position (" << cam->GetPosition()[0] << "," << cam->GetPosition()[1] << "," << cam->GetPosition()[2] << ")"
         << "  focal point (" << cam->GetFocalPoint()[0] << "," << cam->GetFocalPoint()[1] << "," << cam->GetFocalPoint()[2] << ")"
         << "  parallel scale " << cam->GetParallelScale()
         << "  view angle " << cam->GetViewAngle() << endl;
    cerr << "        visible prop bounds x " << b[0] << ".." << b[1]
         << "  y " << b[2] << ".." << b[3] << "  z " << b[4] << ".." << b[5]
         << "  (near plane tolerance " << ren->GetNearClippingPlaneTolerance() << ")" << endl;
    return;
  }
  if (rwi->GetKeyCode() == 'z') {
    // 'z': frame the picked object, which is the way to inspect a node without flying into
    // the middle of the far field -- dolly moves towards the focal point, not towards the pick
    gmw->zoomOnPickedObject();
    return;
  }
  if (rwi->GetKeyCode() != 'n') return;
  int x = rwi->GetEventPosition()[0];
  int y = rwi->GetEventPosition()[1];
  vtkIdType id_node = gmw->pickNearestNode(x, y, gmw->getRenderer());
  if (id_node >= 0) {
    gmw->pickPoint(id_node);
    gmw->updateStatusBar();
    gmw->getRenderWindow()->Render();
    gmw->infoPoint(id_node);
  } else {
    cout << "no node found near cursor" << endl;
  }
}

vtkIdType GuiMainWindow::getPickedCell()
{
  if(!ui.radioButton_CellPicker->isChecked()) return(-1);

  vtkIdType picked_cell = -1;
  if (m_Grid->GetNumberOfCells() > 0) {
    // as for the points: read the id from the data set which is rendered. The cell order
    // happens to be identical for a surface-only grid, but not once the grid holds volume
    // cells and the surface filter extracts their boundary faces.
    m_SurfaceFilter->Update();
    vtkPolyData *rendered_cells = m_SurfaceFilter->GetOutput();
    if (rendered_cells->GetNumberOfCells() > 0) {
      EG_VTKDCC(vtkLongArray_t, cell_index, rendered_cells, "cell_index");
      if (m_UseVTKInteractor) {
        picked_cell = m_CellPicker->GetCellId();
        if (picked_cell >= 0 && picked_cell < rendered_cells->GetNumberOfCells()
            && m_CellPicker->GetDataSet() == rendered_cells) {
          picked_cell = cell_index->GetValue(picked_cell);
        } else {
          picked_cell = -1;
        }
      } else {
        picked_cell = m_PickedCell;
      }
    }
  }
  return picked_cell;
}

vtkIdType GuiMainWindow::getPickedPoint()
{
  if(ui.radioButton_CellPicker->isChecked()) return(-1);

  vtkIdType picked_point = -1;
  if (m_Grid->GetNumberOfCells() > 0) {
    //
    // The id has to be looked up in the data set which is actually rendered and therefore
    // picked -- the output of m_SurfaceFilter -- and not in the output of m_BCodesFilter one
    // stage earlier. vtkDataSetSurfaceFilter keeps the cells in order, which is why the cell
    // picker survives the same mistake, but it compacts and REORDERS the points: on a
    // 2715 node case only 4 of them keep their index. Reading node_index at the picked
    // position in the earlier data set therefore returned an unrelated node somewhere else
    // on the model, and the marker was drawn there.
    //
    m_SurfaceFilter->Update();
    vtkPolyData *rendered = m_SurfaceFilter->GetOutput();
    if (rendered->GetNumberOfPoints() > 0) {
      EG_VTKDCN(vtkLongArray_t, node_index, rendered, "node_index");
      if (m_UseVTKInteractor) {
        picked_point = m_PointPicker->GetPointId();
        if (picked_point >= 0 && picked_point < rendered->GetNumberOfPoints()
            && m_PointPicker->GetDataSet() == rendered) {
          picked_point = node_index->GetValue(picked_point);
        } else {
          picked_point = -1;   // nothing was hit, or a different actor was
        }
      } else {
        picked_point = m_PickedPoint;
      }
    }
  }
  return picked_point;
}

vtkIdType GuiMainWindow::pickNearestNode(int x, int y, vtkRenderer *ren)
{
  m_BCodesFilter->Update();
  if (m_BCodesFilter->GetOutput()->GetNumberOfCells() == 0) return -1;
  // Use CellPicker: correctly handles occlusion and picks only visible surface
  if (!m_CellPicker->Pick(x, y, 0, ren)) return -1;
  vtkIdType id_pick = m_CellPicker->GetCellId();
  if (id_pick < 0) return -1;
  // Map filtered output cell index to grid cell index
  vtkLongArray_t *cell_index = dynamic_cast<vtkLongArray_t*>(
    m_BCodesFilter->GetOutput()->GetCellData()->GetArray("cell_index"));
  if (!cell_index || id_pick >= cell_index->GetNumberOfTuples()) return -1;
  vtkIdType id_cell = cell_index->GetValue(id_pick);
  // Find the vertex in the picked cell closest to the 3D pick position
  double pick_pos[3];
  m_CellPicker->GetPickPosition(pick_pos);
  EG_GET_CELL(id_cell, m_Grid);
  vtkIdType id_closest = -1;
  double min_dist2 = 1e99;
  for (int i = 0; i < num_pts; ++i) {
    double xp[3];
    m_Grid->GetPoint(pts[i], xp);
    double d2 = 0;
    for (int k = 0; k < 3; ++k) { double d = xp[k] - pick_pos[k]; d2 += d*d; }
    if (d2 < min_dist2) { min_dist2 = d2; id_closest = pts[i]; }
  }
  return id_closest;
}

void GuiMainWindow::infoPoint(vtkIdType id_node)
{
  ShowInfo info(false, id_node, m_PickedCell);
  info();
}

vtkIdType GuiMainWindow::pickNearestCell(int x, int y, vtkRenderer *ren)
{
  m_BCodesFilter->Update();
  if (m_BCodesFilter->GetOutput()->GetNumberOfCells() == 0) return -1;
  if (!m_CellPicker->Pick(x, y, 0, ren)) return -1;
  vtkIdType id_pick = m_CellPicker->GetCellId();
  if (id_pick < 0) return -1;
  vtkLongArray_t *cell_index = dynamic_cast<vtkLongArray_t*>(
    m_BCodesFilter->GetOutput()->GetCellData()->GetArray("cell_index"));
  if (!cell_index || id_pick >= cell_index->GetNumberOfTuples()) return -1;
  return cell_index->GetValue(id_pick);
}

void GuiMainWindow::infoCell(vtkIdType id_cell)
{
  ShowInfo info(true, m_PickedPoint, id_cell);
  info();
}

void GuiMainWindow::changeSurfaceOrientation()
{
  for (vtkIdType cellId = 0; cellId < m_Grid->GetNumberOfCells(); ++cellId) {
    m_Grid->GetCells()->ReverseCellAtId(cellId);
    // EG_GET_CELL(cellId, m_Grid);
    // QVector<vtkIdType> nodes(num_pts);
    // for (vtkIdType j = 0; j < num_pts; ++j) nodes[j]          = pts[j];
    // for (vtkIdType j = 0; j < num_pts; ++j) pts[num_pts - j - 1] = nodes[j];
  }
  updateActors();
  m_Grid->Modified();// to make sure VTK notices the changes and changes the cell colors
  //m_Renderer->GetRenderWindow()->Render();
}

void GuiMainWindow::checkSurfaceOrientation()
{
  CorrectSurfaceOrientation corr_surf;
  corr_surf();
  updateActors();
  m_Grid->Modified();// to make sure VTK notices the changes and changes the cell colors
  //m_Renderer->GetRenderWindow()->Render();
}

void GuiMainWindow::improveAspectRatio()
{
  GuiImproveAspectRatio impr_ar;
  impr_ar();
  updateActors();
}

void GuiMainWindow::exportAsciiStl()
{
  StlWriter stl;
  stl.setFileTypeToASCII();
  stl();
}

void GuiMainWindow::exportBinaryStl()
{
  StlWriter stl;
  stl.setFileTypeToBinary();
  stl();
}

void GuiMainWindow::exportAsciiPly()
{
  PlyWriter ply;
  ply.setFileTypeToASCII();
  ply();
}

void GuiMainWindow::exportBinaryPly()
{
  PlyWriter ply;
  ply.setFileTypeToBinary();
  ply();
}

void GuiMainWindow::periodicUpdate()
{
  Operation::collectGarbage();
  updateStatusBar();
}

void GuiMainWindow::viewRight()
{
  bool use_blender;
  getSet("General","use Blender definition for front, top, etc.", true, use_blender);
  getRenderer()->ResetCamera();
  double x[3];
  getRenderer()->GetActiveCamera()->GetFocalPoint(x);
  if (use_blender) {
    x[0] += 1;
    getRenderer()->GetActiveCamera()->SetPosition(x);
    getRenderer()->GetActiveCamera()->ComputeViewPlaneNormal();
    getRenderer()->GetActiveCamera()->SetViewUp(0,0,1);
  } else {
    x[0] += 1;
    getRenderer()->GetActiveCamera()->SetPosition(x);
    getRenderer()->GetActiveCamera()->ComputeViewPlaneNormal();
    getRenderer()->GetActiveCamera()->SetViewUp(0,1,0);
  }
  getRenderer()->ResetCamera();
  getRenderWindow()->Render();
}

void GuiMainWindow::viewLeft()
{
  bool use_blender;
  getSet("General","use Blender definition for front, top, etc.", true, use_blender);
  getRenderer()->ResetCamera();
  double x[3];
  getRenderer()->GetActiveCamera()->GetFocalPoint(x);
  if (use_blender) {
    x[0] -= 1;
    getRenderer()->GetActiveCamera()->SetPosition(x);
    getRenderer()->GetActiveCamera()->ComputeViewPlaneNormal();
    getRenderer()->GetActiveCamera()->SetViewUp(0,0,1);
  } else {
    x[0] -= 1;
    getRenderer()->GetActiveCamera()->SetPosition(x);
    getRenderer()->GetActiveCamera()->ComputeViewPlaneNormal();
    getRenderer()->GetActiveCamera()->SetViewUp(0,1,0);
  }
  getRenderer()->ResetCamera();
  getRenderWindow()->Render();
}

void GuiMainWindow::viewTop()
{
  bool use_blender;
  getSet("General","use Blender definition for front, top, etc.", true, use_blender);
  getRenderer()->ResetCamera();
  double x[3];
  getRenderer()->GetActiveCamera()->GetFocalPoint(x);
  if (use_blender) {
    x[2] += 1;
    getRenderer()->GetActiveCamera()->SetPosition(x);
    getRenderer()->GetActiveCamera()->ComputeViewPlaneNormal();
    getRenderer()->GetActiveCamera()->SetViewUp(0,1,0);
  } else {
    x[1] += 1;
    getRenderer()->GetActiveCamera()->SetPosition(x);
    getRenderer()->GetActiveCamera()->ComputeViewPlaneNormal();
    getRenderer()->GetActiveCamera()->SetViewUp(0,0,-1);
  }
  getRenderer()->ResetCamera();
  getRenderWindow()->Render();
}

void GuiMainWindow::viewBottom()
{
  bool use_blender;
  getSet("General","use Blender definition for front, top, etc.", true, use_blender);
  getRenderer()->ResetCamera();
  double x[3];
  getRenderer()->GetActiveCamera()->GetFocalPoint(x);
  if (use_blender) {
    x[2] -= 1;
    getRenderer()->GetActiveCamera()->SetPosition(x);
    getRenderer()->GetActiveCamera()->ComputeViewPlaneNormal();
    getRenderer()->GetActiveCamera()->SetViewUp(0,-1,0);
  } else {
    x[1] -= 1;
    getRenderer()->GetActiveCamera()->SetPosition(x);
    getRenderer()->GetActiveCamera()->ComputeViewPlaneNormal();
    getRenderer()->GetActiveCamera()->SetViewUp(0,0,-1);
  }
  getRenderer()->ResetCamera();
  getRenderWindow()->Render();
}

void GuiMainWindow::viewFront()
{
  bool use_blender;
  getSet("General","use Blender definition for front, top, etc.", true, use_blender);
  getRenderer()->ResetCamera();
  double x[3];
  getRenderer()->GetActiveCamera()->GetFocalPoint(x);
  if (use_blender) {
    x[1] -= 1;
    getRenderer()->GetActiveCamera()->SetPosition(x);
    getRenderer()->GetActiveCamera()->ComputeViewPlaneNormal();
    getRenderer()->GetActiveCamera()->SetViewUp(0,0,1);
  } else {
    x[2] += 1;
    getRenderer()->GetActiveCamera()->SetPosition(x);
    getRenderer()->GetActiveCamera()->ComputeViewPlaneNormal();
    getRenderer()->GetActiveCamera()->SetViewUp(0,1,0);
  }
  getRenderer()->ResetCamera();
  getRenderWindow()->Render();
}

void GuiMainWindow::viewBack()
{
  bool use_blender;
  getSet("General","use Blender definition for front, top, etc.", true, use_blender);
  getRenderer()->ResetCamera();
  double x[3];
  getRenderer()->GetActiveCamera()->GetFocalPoint(x);
  if (use_blender) {
    x[1] += 1;
    getRenderer()->GetActiveCamera()->SetPosition(x);
    getRenderer()->GetActiveCamera()->ComputeViewPlaneNormal();
    getRenderer()->GetActiveCamera()->SetViewUp(0,0,1);
  } else {
    x[2] -= 1;
    getRenderer()->GetActiveCamera()->SetPosition(x);
    getRenderer()->GetActiveCamera()->ComputeViewPlaneNormal();
    getRenderer()->GetActiveCamera()->SetViewUp(0,1,0);
  }
  getRenderer()->ResetCamera();
  getRenderWindow()->Render();
}

void GuiMainWindow::callFixSTL()
{
  FixSTL *fix;
  fix = new FixSTL();
  fix->setLockGui();
  (*fix)();   // the view follows in operationFinished
}

void GuiMainWindow::callDeletePickedPoint()
{
  EG_STDINTERSLOT( DeletePickedPoint );
}

void GuiMainWindow::editBoundaryConditions()
{
  GuiEditBoundaryConditions editbcs;
  editbcs.setBoundaryCodes(m_AllBoundaryCodes);
  editbcs.setMap(&m_bcmap);
  editbcs();
}

void GuiMainWindow::configure()
{
  {
    // Just to create initial entries in the settings file
    // so that the options menu isn't empty at first start.
    try {
      GridSmoother tmp01;
      CreateBoundaryLayer tmp02;
      //TriSurfaceProjection tmp03;
      SurfaceMesher tmp04;
      UpdateDesiredMeshDensity tmp05;
      InsertPoints tmp06;
      RemovePoints tmp07;
      LaplaceSmoother tmp08;
      SwapTriangles tmp09;
      SolverTools tmp10;
      BlenderReader tmp11;
    } catch (Error err) {
      err.display();
    }
  }
  GuiSettingsViewer settings(&m_qset);
  settings.CreateViewer();
  settings.exec();
  applyUndoSettings();
}

void GuiMainWindow::about()
{
  //Load the HTML code snippet with the list of contributions
  QFileInfo fileinfo;
  fileinfo.setFile(":/contributions.htm");
  QFile file(fileinfo.filePath());
  if (!file.exists()) {
    qDebug() << "ERROR: " << fileinfo.filePath() << " not found.";
    EG_BUG;
  }
  if (!file.open(QIODevice::ReadOnly | QIODevice::Text)) {
    qDebug() << "ERROR:  Failed to open file " << fileinfo.filePath();
    EG_BUG;
  }
  QTextStream text_stream(&file);
  QString contributionsIncluded = text_stream.readAll();
  file.close();


  //Do the About box
  QMessageBox box(this);

  QString title="ENGRID";
  QString version = QString("version=") + ENGRID_VERSION + "<br/>branch=" + GIT_BRANCH + "<br/>commit=" + GIT_SHA1;
  version += "<br/>built on ";
  version += QString(__DATE__);
  version += " at ";
  version += QString(__TIME__);

  QString address = tr("ENGRID is being developed and maintained by:<br/>"
                       "enGits GmbH<br/>"
                       "Langenbachstrasse 3<br/>"
                       "79674 Todtnau<br/>"
                       "Germany<br/>");

  QString mainurl="<a href=\"http://engits.eu/\">http://engits.eu</a>";
  QString mail="<a href=\"mailto:info@engits.com\">info@engits.com</a>";
  QString gnuurl="<a href=\"http://www.gnu.org/licenses\">http://www.gnu.org/licenses</a>";
  QString license=tr("ENGRID is licenced under the GPL version 3.<br/>"
                     "(see ")+gnuurl+tr(" for details)<br/>");
  QString contributions=tr("Contributions:");

  box.setText(QString::fromLatin1("<center><img src=\":/icons/resources/icons/G.png\">"
                                  "<h3>%1</h3>"
                                  "<p>%2</p>"
                                  "<p>%3</p>"
                                  "<p>Homepage: %4</p>"
                                  "<p>E-mail: %5</p>"
                                  "<p>%6</p></center>"
                                  "<p>%7</p><blockquote>%8</blockquote>")
              .arg(title).arg(version).arg(address).arg(mainurl).arg(mail).arg(license)
              .arg(contributions).arg(contributionsIncluded));
  box.setWindowTitle(tr("about ENGRID"));
  box.setIcon(QMessageBox::NoIcon);
  box.exec();

}

///\todo Why not use bcs = m_AllBoundaryCodes; ?
void GuiMainWindow::getAllBoundaryCodes(QVector<int> &bcs)
{
  bcs.resize(m_AllBoundaryCodes.size());
  std::copy(m_AllBoundaryCodes.begin(), m_AllBoundaryCodes.end(), bcs.begin());
  std::sort(bcs.begin(), bcs.end());
}

QSet<int> GuiMainWindow::getAllBoundaryCodes()
{
  return m_AllBoundaryCodes;
}

void GuiMainWindow::getDisplayBoundaryCodes(QSet<int> &bcs)
{
  bcs.clear();
  foreach (int bc, m_DisplayBoundaryCodes) {
    bcs.insert(bc);
  }
}

QList<VolumeDefinition> GuiMainWindow::getAllVols()
{
  QList<VolumeDefinition> vols;
  foreach(VolumeDefinition vol, m_VolMap) {
    vols.push_back(vol);
  }
  return vols;
}

void GuiMainWindow::setAllVols(QList<VolumeDefinition> vols)
{
  m_VolMap.clear();
  foreach (VolumeDefinition V, vols) {
    m_VolMap[V.getName()] = V;
  }
}

QList<PhysicalBoundaryCondition> GuiMainWindow::getAllPhysicalBoundaryConditions()
{
  QList<PhysicalBoundaryCondition> physical_boundary_conditions;
  foreach(PhysicalBoundaryCondition PBC, m_PhysicalBoundaryConditionsMap) {
    physical_boundary_conditions.push_back(PBC);
  }
  return physical_boundary_conditions;
}

void GuiMainWindow::setAllPhysicalBoundaryConditions(QList<PhysicalBoundaryCondition> physical_boundary_conditions)
{
  m_PhysicalBoundaryConditionsMap.clear();
  foreach (PhysicalBoundaryCondition PBC, physical_boundary_conditions) {
    m_PhysicalBoundaryConditionsMap[PBC.getName()] = PBC;
  }
}

void GuiMainWindow::setAllPhysicalBoundaryConditions(QMap<QString,PhysicalBoundaryCondition> physical_boundary_conditions) {
  m_PhysicalBoundaryConditionsMap = physical_boundary_conditions;
}

void GuiMainWindow::createDefaultVol()
{
  QList<VolumeDefinition> vols = getAllVols();
  if (vols.size() == 0) {
    VolumeDefinition V("default", 1);
    QVector<int> bcs;
    getAllBoundaryCodes(bcs);
    foreach (int bc, bcs) {
      V.addBC(bc, 1);
    }
    vols.append(V);
    setAllVols(vols);
  }
}

QString GuiMainWindow::getFilePath()
{
  QFileInfo fileinfo(m_CurrentFilename);
  return fileinfo.absolutePath()+"/";
}

void GuiMainWindow::markOutputLine()
{
  cout << "\n****************************************\n";
  cout << qPrintable(QTime::currentTime().toString("hh:mm:ss"));
  cout << "\n****************************************\n" << endl;
}

void GuiMainWindow::storeCadInterfaces(bool nosave)
{
  try {
    resetCadInterfaces();
    CgalTriCadInterface *cad = new CgalTriCadInterface(m_Grid);
    setUniversalCadInterface(cad);
    //
    // The feature tree has the same lifetime and the same source grid as the CAD interface:
    // this function is what declares m_Grid to be the geometry. At this moment the working
    // mesh IS that grid, so every node gets its entity exactly, with no geometric lookup.
    //
    m_FeatureTree = new FeatureTree(m_Grid);
    m_FeatureTree->imprintExact(m_Grid);
    if (!nosave) {
      save();
      saveGrid(m_Grid, m_CurrentFilename + ".geo");
    }

  } catch (Error E) {
    E.display();
  }
}

double GuiMainWindow::featureAngle()
{
  QString text = getXmlSection("engrid/surface/feature_angle").trimmed();
  bool ok = false;
  double angle = text.toDouble(&ok);
  if (ok && angle > 0) {
    return angle;
  }
  //
  // not in the case yet: the machine setting of enGrid before 2026-10-16 if the settings file has one, else 20
  // degrees; written into the case, which owns it from now on (a case which is not loaded yet takes nothing)
  //
  angle = 20.0;
  QSettings *qset = settings();
  qset->beginGroup("surface meshing");
  if (qset->contains("double/feature angle")) {
    angle = qset->value("double/feature angle").toDouble();
  }
  qset->endGroup();
  if (angle <= 0) {
    angle = 20.0;
  }
  setXmlSection("engrid/surface/feature_angle", QString::number(angle));
  if (!getXmlSection("engrid/surface/feature_angle").trimmed().isEmpty()) {
    cout << "feature angle " << angle << " deg written into the case: it is a setting of the case, not of the machine" << endl;
  }
  return angle;
}

void GuiMainWindow::setFeatureAngle(double degrees)
{
  if (degrees <= 0) {
    EG_ERR_RETURN("the feature angle must be positive (degrees)");
  }
  setXmlSection("engrid/surface/feature_angle", QString::number(degrees));
  updateFeatureTree();
}

void GuiMainWindow::updateFeatureTree()
{
  if (!m_FeatureTree) {
    return;
  }
  double angle = GeometryTools::deg2rad(featureAngle());
  if (fabs(m_FeatureTree->featureAngle() - angle) < 1e-12) {
    return;
  }
  cout << "feature angle " << GeometryTools::rad2deg(angle) << " deg: the feature tree and the CAD interface are built again from the geometry" << endl;
  m_FeatureTree->rebuild();
  m_FeatureTree->imprintGeometric(m_Grid);
  m_FeatureTree->adoptEntitiesNearLines(m_Grid, 0.2);   // the lines a smaller angle adds; the node types follow at the next surface operation
  CgalTriCadInterface *cad = new CgalTriCadInterface(m_FeatureTree->backgroundGrid());
  delete m_UniCadInterface;
  m_UniCadInterface = NULL;
  setUniversalCadInterface(cad);
}

void GuiMainWindow::setUniversalCadInterface(CadInterface *cad_interface)
{
  m_UniCadInterface = cad_interface;
  cad_interface->setForegroundGrid(m_Grid);
}

void GuiMainWindow::resetCadInterfaces()
{
  delete m_FeatureTree;
  m_FeatureTree = NULL;
  delete m_UniCadInterface;
  m_UniCadInterface = NULL;
  foreach (CadInterface* cad_interface, m_CadInterfaces) {
    delete cad_interface;
  }
  m_CadInterfaces.clear();
}

CadInterface *GuiMainWindow::getCadInterface(int bc, bool allow_null)
{
  QString bc_txt;
  bc_txt.setNum(bc);
  if (!m_CadInterfaces.contains(bc)) {
    bc = 0;
  }
  if (!m_CadInterfaces.contains(bc)) {
    if (m_UniCadInterface) {
      return m_UniCadInterface;
    }
    if (allow_null) {
      return NULL;
    }
    EG_ERR_RETURN("No surface projection found for boundary code " + bc_txt);
  }
  return m_CadInterfaces[bc];
}

bool GuiMainWindow::checkCadInterfaces()
{
  bool ok = true;
  if (!m_UniCadInterface) {
    foreach (int bc, m_AllBoundaryCodes) {
      if (!m_CadInterfaces.contains(bc)) {
        ok = false;
        break;
      }
    }
  }
  return ok;
}

void GuiMainWindow::openRecent(QAction *action)
{
  qDebug()<<"GuiMainWindow::openRecent called";
  QString file_name = action->text().right(action->text().length()-23);
  this->open(file_name);
}

void GuiMainWindow::readRecentFiles()
{
  m_RecentFiles.clear();
  this->recentFileMenu()->clear();
  QStringList file_names = m_qset.value("FileNames").toStringList();
  QStringList file_dates = m_qset.value("FileDates").toStringList();
  int N = min(10,m_qset.value("NumberOfFiles").toInt());
//   cout << "NumberOfFiles=" << N << endl;
  for (int i = 0; i < N; ++i) {
    QString new_file = file_names.at(i);
    QString date_text = file_dates.at(i);
    QDateTime date = QDateTime::fromString(date_text,"dd.MM.yyyy_hh:mm:ss");
    addRecentFile(new_file,date);
  }
}

void GuiMainWindow::writeRecentFiles()
{
  m_qset.setValue("NumberOfFiles",m_RecentFiles.size());
  QStringList file_names;
  QStringList file_dates;
  for (QMap<QString,QDateTime>::iterator i = m_RecentFiles.begin(); i != m_RecentFiles.end(); ++i) {
    QString file_name = i.key();
    QString date_text = i.value().toString("dd.MM.yyyy_hh:mm:ss");
    file_names.append(file_name);
    file_dates.append(date_text);
  }
  m_qset.setValue("FileNames",file_names);
  m_qset.setValue("FileDates",file_dates);
}

void GuiMainWindow::addRecentFile(QString file_name, QDateTime date)
{
  m_RecentFiles[file_name] = date;
  while (m_RecentFiles.size() > 10) {
    QMap<QString,QDateTime>::iterator i,j;
    QDateTime old = QDateTime::currentDateTime();
    for (i = m_RecentFiles.begin(); i != m_RecentFiles.end(); ++i) {
      if (i.value() <= old) {
        old = i.value();
        j = i;
      }
    }
    m_RecentFiles.erase(j);
  }
  this->recentFileMenu()->clear();
  QMap<int,QString> menu_map;
  QDateTime now = QDateTime::currentDateTime();
  for (QMap<QString,QDateTime>::iterator i = m_RecentFiles.begin(); i != m_RecentFiles.end(); ++i) {
    QString action_text = i.value().toString("dd.MM.yyyy hh:mm:ss");
    action_text += " -> ";
    action_text += i.key();
    menu_map[i.value().secsTo(now)] = action_text;
  }
  {
    for (QMap<int,QString>::iterator i = menu_map.begin(); i != menu_map.end(); ++i) {
      QAction *action = new QAction(i.value(),this);
      this->recentFileMenu()->addAction(action);
    }
  }
}

void GuiMainWindow::callInsertNewCell()
{
  bool ok1,ok2,ok3,ok4;
  vtkIdType pts[3];
#if QT_VERSION < 0x040500
  pts[0] = QInputDialog::getInteger(this, tr("id_node1"),tr("id_node1:"), 0, 0, m_Grid->GetNumberOfPoints(), 1, &ok1);
  pts[1] = QInputDialog::getInteger(this, tr("id_node2"),tr("id_node2:"), 0, 0, m_Grid->GetNumberOfPoints(), 1, &ok2);
  pts[2] = QInputDialog::getInteger(this, tr("id_node3"),tr("id_node3:"), 0, 0, m_Grid->GetNumberOfPoints(), 1, &ok3);
  vtkIdType id_cell = QInputDialog::getInteger(this, tr("copy cell data from id_cell"),tr("copy cell data from id_cell:"), 0, 0, m_Grid->GetNumberOfCells(), 1, &ok4);
#else
  pts[0] = QInputDialog::getInt(this, tr("id_node1"),tr("id_node1:"), 0, 0, m_Grid->GetNumberOfPoints(), 1, &ok1);
  pts[1] = QInputDialog::getInt(this, tr("id_node2"),tr("id_node2:"), 0, 0, m_Grid->GetNumberOfPoints(), 1, &ok2);
  pts[2] = QInputDialog::getInt(this, tr("id_node3"),tr("id_node3:"), 0, 0, m_Grid->GetNumberOfPoints(), 1, &ok3);
  vtkIdType id_cell = QInputDialog::getInt(this, tr("copy cell data from id_cell"),tr("copy cell data from id_cell:"), 0, 0, m_Grid->GetNumberOfCells(), 1, &ok4);
#endif
  if (ok1 && ok2 && ok3 && ok4) {
    undoSnapshot("InsertNewCell");
    EG_VTKSP( vtkUnstructuredGrid, new_grid );
    allocateGrid( new_grid, m_Grid->GetNumberOfCells() + 1, m_Grid->GetNumberOfPoints() );
    makeCopyNoAlloc(m_Grid, new_grid);
    vtkIdType id_new_cell = new_grid->InsertNextCell(VTK_TRIANGLE, 3, pts);
    copyCellData(m_Grid, id_cell, new_grid, id_new_cell);
    makeCopy(new_grid, m_Grid);
    m_Grid->Modified();
    QMessageBox::information(NULL, "new cell", tr("The new cell has ID = %1").arg(id_new_cell));
    qDebug()<<tr("The new cell has ID = %1").arg(id_new_cell);
  }
}

void GuiMainWindow::callMergeNodes()
{
  bool ok1,ok2;
#if QT_VERSION < 0x040500
  vtkIdType id_node1 = QInputDialog::getInteger(this, tr("id_node1"),tr("id_node1:"), 0, 0, m_Grid->GetNumberOfPoints(), 1, &ok1);
  vtkIdType id_node2 = QInputDialog::getInteger(this, tr("id_node2"),tr("id_node2:"), 0, 0, m_Grid->GetNumberOfPoints(), 1, &ok2);
#else
  vtkIdType id_node1 = QInputDialog::getInt(this, tr("id_node1"),tr("id_node1:"), 0, 0, m_Grid->GetNumberOfPoints(), 1, &ok1);
  vtkIdType id_node2 = QInputDialog::getInt(this, tr("id_node2"),tr("id_node2:"), 0, 0, m_Grid->GetNumberOfPoints(), 1, &ok2);
#endif
  if (ok1 && ok2) {
    undoSnapshot("MergeNodes");
    EG_VTKSP( vtkUnstructuredGrid, new_grid );
    allocateGrid( new_grid, m_Grid->GetNumberOfCells(), m_Grid->GetNumberOfPoints() - 1 );

    QVector<vtkIdType> old2new_nodes(m_Grid->GetNumberOfPoints(), -1);
    QVector<vtkIdType> old2new_cells(m_Grid->GetNumberOfCells(), -1);

    vtkIdType id_new_node = 0;
    for (vtkIdType id_node = 0; id_node < m_Grid->GetNumberOfPoints(); ++id_node) {
      if(id_node!=id_node1 && id_node!=id_node2) {
        vec3_t x;
        m_Grid->GetPoints()->GetPoint(id_node, x.data());
        new_grid->GetPoints()->SetPoint(id_new_node, x.data());
        copyNodeData(m_Grid, id_node, new_grid, id_new_node);
        old2new_nodes[id_node] = id_new_node;
        id_new_node++;
      }
      else if(id_node==id_node1) {
        vec3_t x1;
        m_Grid->GetPoints()->GetPoint(id_node1, x1.data());
        vec3_t x2;
        m_Grid->GetPoints()->GetPoint(id_node2, x2.data());
        vec3_t x = 0.5*(x1+x2);
        new_grid->GetPoints()->SetPoint(id_new_node, x.data());
        copyNodeData(m_Grid, id_node, new_grid, id_new_node);
        old2new_nodes[id_node1] = id_new_node;
        old2new_nodes[id_node2] = id_new_node;
        id_new_node++;
      }
      else {
      }
    }

    for (vtkIdType id_cell = 0; id_cell < m_Grid->GetNumberOfCells(); ++id_cell) {
      EG_GET_CELL_IDLIST(id_cell, m_Grid);
      for (int i = 0; i < num_pts; ++i) {
        ptIds->SetId(i, old2new_nodes[pts[i]]);
      }
      vtkIdType id_new_cell = new_grid->InsertNextCell(type_cell, ptIds);
      copyCellData(m_Grid, id_cell, new_grid, id_new_cell);
    }

    makeCopy(new_grid, m_Grid);
    m_Grid->Modified();
    qDebug()<<"The fusion is complete.";
  }

}

void GuiMainWindow::onEsc()
{
  setPickMode(true, true);
  pickCell(-1);
  m_CellPicker->Pick(-1e99,-1e99,0,m_Renderer);
  updateActors(true);
  updateStatusBar();
}

void GuiMainWindow::resetProgress(QString info_text, int p_max)
{
  m_StatusInfoLabel->setText(info_text);
  m_StatusProgressBar->setMaximum(p_max);
  m_StatusProgressBar->setValue(0);
  QApplication::processEvents();
}

void GuiMainWindow::setProgress(int p)
{
  m_StatusProgressBar->setValue(p);
  for (int i = 0; i < 3; ++i) {
    QApplication::processEvents();
  }
}

void GuiMainWindow::lock()
{
  m_Mutex.lock();
}

void GuiMainWindow::unlock()
{
  m_Mutex.unlock();
}

bool GuiMainWindow::tryLock()
{
  return m_Mutex.tryLock();
}

BoundaryCondition GuiMainWindow::getBC(BoundaryCondition BC)
{
  int last_code = 0;
  foreach (BoundaryCondition bc, m_bcmap.values()) {
    if (bc == BC) {
      return bc;
    }
    last_code = max(last_code, bc.getCode());
  }
  BC.setCode(last_code + 1);
  setBC(BC.getCode(), BC);
  return BC;
}
