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
#ifndef mainwindow_H
#define mainwindow_H

#define VTK_USE_RENDERING

#ifdef DLL_EXPORT
   #if defined(LIBENGRID_EXPORTS) || defined(libengrid_EXPORTS)
      #define LIBENGRID_DLL   __declspec(dllexport)
   #else
      #define LIBENGRID_DLL   __declspec(dllimport)
   #endif
   #define CLASS_LIBENGRID_DLL LIBENGRID_DLL
#else
   #define LIBENGRID_DLL
   #define CLASS_LIBENGRID_DLL
#endif

#include <stdio.h>

#include <QMainWindow>
#include <QSettings>
#include <QLabel>
#include <QSet>
#include <QFileSystemWatcher>
#include <QMutex>
#include <QTimer>

#include "dnmwriter.h"
#include "createdualmesh.h"
#include <QDockWidget>
#include <QDomDocument>
#include <QProgressBar>

#include <vtkUnstructuredGrid.h>
#include <vtkActor.h>
#include <vtkPolyDataMapper.h>
#include <vtkGeometryFilter.h>
#include <vtkCubeAxesActor2D.h>
#include <vtkCellPicker.h>
#include <vtkPointPicker.h>
#include <vtkSphereSource.h>
#include <vtkPlaneSource.h>
#include <vtkTextActor.h>
#include <vtkVectorText.h>
#include <vtkFollower.h>
#include <vtkScalarBarActor.h>
#include <vtkLookupTable.h>
#include <vtkDataSetSurfaceFilter.h>
#include <vtkAxesActor.h>
#include <vtkOrientationMarkerWidget.h>

#include "ui_guimainwindow.h"
#include "vtkEgBoundaryCodesFilter.h"
#include "vtkEgExtractVolumeCells.h"
#include "egvtkobject.h"
#include "boundarycondition.h"
#include "volumedefinition.h"
#include "physicalboundarycondition.h"
#include "checksurfaceintegrity.h"

#include "cadinterface.h"

#include "guitransform.h"
#include "solvertools.h"
#include "std_includes.h"
#include "fixcadgeometry.h"
#include "xmlhandler.h"
#include "gridundostack.h"

#include <QVTKOpenGLNativeWidget.h>

class FeatureTree;
class EdgeLengthSourceManager;

/**
 * This is the main GUI class of enGrid.
 */
class CLASS_LIBENGRID_DLL GuiMainWindow : public QMainWindow, public EgVtkObject
{

    Q_OBJECT;

  private: // attributes

    XmlHandler* m_XmlHandler;

    Ui::GuiMainWindow    ui;     ///< The user interface definition -- created by QtDesigner.
    vtkUnstructuredGrid *m_Grid; ///< The current state of the grid that is being generated.

    vtkRenderer *m_Renderer; ///< The VTK renderer object, used for visualising the grid

    vtkActor* m_SurfaceActor;
    vtkActor* m_TetraActor;
    vtkActor* m_WedgeActor;
    vtkActor* m_PyramidActor;
    vtkActor* m_HexaActor;
    vtkActor* m_PolyhedraActor;

    QList<vtkActor*>         m_SourceActors;      ///< one actor per edge length source (the 3D view of engrid/sources)
    QString                  m_SourceActorsText;  ///< the sources text the actors were built from
    EdgeLengthSourceManager *m_SourceDisplay;     ///< reads the sources for the actors (NULL until first used)
    QString                  m_SettingsDirectory; ///< directory of the last settings file loaded (a geometry source's relative file is looked for there too)

    vtkProperty*       m_BackfaceProperty;
    vtkLookupTable*    m_LookupTable;
    vtkScalarBarActor* m_LegendActor;

    vtkPolyDataMapper* m_SurfaceMapper;
    vtkPolyDataMapper* m_TetraMapper;
    vtkPolyDataMapper* m_PyramidMapper;
    vtkPolyDataMapper* m_WedgeMapper;
    vtkPolyDataMapper* m_HexaMapper;
    vtkPolyDataMapper* m_PolyhedraMapper;

    double m_ColTetraR, m_ColTetraG, m_ColTetraB;
    double m_ColPyraR,  m_ColPyraG,  m_ColPyraB;
    double m_ColPrismR, m_ColPrismG, m_ColPrismB;
    double m_ColHexR,   m_ColHexG,   m_ColHexB;
    double m_ColPolyR,  m_ColPolyG,  m_ColPolyB;
    double m_ColAR,     m_ColAG,     m_ColAB;
    double m_ColBR,     m_ColBG,     m_ColBB;

    vtkEgExtractVolumeCells *m_ExtrTetras;
    vtkEgExtractVolumeCells *m_ExtrPyramids;
    vtkEgExtractVolumeCells *m_ExtrWedges;
    vtkEgExtractVolumeCells *m_ExtrHexes;
    vtkEgExtractVolumeCells *m_ExtrPolyhedra;

    vtkDataSetSurfaceFilter *m_TetraGeometry;
    vtkDataSetSurfaceFilter *m_PyramidGeometry;
    vtkDataSetSurfaceFilter *m_WedgeGeometry;
    vtkDataSetSurfaceFilter *m_HexaGeometry;
    vtkDataSetSurfaceFilter *m_PolyhedraGeometry;

    vtkIdType m_PickedPoint;      ///< Picked point
    vtkIdType m_PickedCell;       ///< Picked cell
    bool      m_UseVTKInteractor; ///< Boolean value specifying whether the VTK Interactor should be used or not

    static QMutex    m_Mutex;

    vtkDataSetSurfaceFilter* m_SurfaceFilter; ///< VTK filter to extract the surface of the current grid.
    double                   m_ReferenceSize; ///< Size to use for picker objects and annotations

    vector <vtkTextActor*>      m_NodeText;               ///< 2D Text actor to display node IDs
    vector <vtkTextActor*>      m_CellText;               ///< 2D Text actor to display cell IDs
    vector <vtkVectorText*>     m_NodeTextVectorText;     ///< 3D Text actor to display node IDs
    vector <vtkPolyDataMapper*> m_NodeTextPolyDataMapper;
    vector <vtkFollower*>       m_NodeTextFollower;
    vector <vtkVectorText*>     m_CellTextVectorText;     ///< 3D Text actor to display cell IDs
    vector <vtkPolyDataMapper*> m_CellTextPolyDataMapper;
    vector <vtkFollower*>       m_CellTextFollower;

    vtkPolyDataMapper*        m_PickMapper;   ///< VTK mapper to map pick marker
    vtkActor*                 m_PickActor;    ///< VTK actor to display pick marker
    vtkSphereSource*          m_PickSphere;   ///< sphere to mark picked cell/points
    vtkPlaneSource*           m_ClipPlaneSource; ///< the clip plane shown while the offset slider is dragged (a square over the grid's diagonal)
    vtkPolyDataMapper*        m_ClipPlaneMapper;
    vtkActor*                 m_ClipPlaneActor;  ///< transparent; in the renderer only between press and release
    vtkCubeAxesActor2D*       m_Axes;         ///< VTK actor to display the coordinate system
    vtkOrientationMarkerWidget* m_OrientationWidget; ///< VTK widget to display orientation axes in the corner
    vtkEgBoundaryCodesFilter* m_BCodesFilter; ///< VTK filter to extract boundary elements with certain codes
    vtkCellPicker*            m_CellPicker;   ///< VTK CellPicker to pick cells for various user interactions
    vtkPointPicker*           m_PointPicker;  ///< VTK PointPicker to pick points for various user interactions
    int                       m_PickedObject; ///< 0=none, 1=node, 2=cell

    QString       m_CurrentFilename;      ///< The current file name of the grid.
    GridUndoStack m_UndoStack;            ///< the undo/redo history of the grid: snapshots before grid operations, RAM and disk tiers
    bool          m_UndoEnabled;          ///< the setting "undo: enabled"
    QLabel*       m_StatusLabel;          ///< Label for the information in the status bar
    QLabel*       m_StatusInfoLabel;
    QProgressBar* m_StatusProgressBar;
    QSet<int>     m_DisplayBoundaryCodes; ///< A QList with all active boundary codes.
    QSet<int>     m_AllBoundaryCodes;     ///< A QList with all boundary codes.
    bool          m_Busy;                 ///< flag to indicate that enGrid is busy with an operation

    stringbuf     m_CoutBuffer;
    streambuf    *m_OriginalCoutBuffer;

    QTimer        m_GarbageTimer;
    QTimer        m_LogTimer;
    bool          m_Log;

    QMap<int, BoundaryCondition>    m_bcmap;       ///< mapping between numerical and symbolic boundary codes
    QMap<QString, VolumeDefinition> m_VolMap;      ///< all volume definitions
    QMap<QString, PhysicalBoundaryCondition> m_PhysicalBoundaryConditionsMap;    ///< all physical boundary conditions definitions

    QMap<int, CadInterface*>   m_CadInterfaces;    ///< all CAD interfaces
    FeatureTree*               m_FeatureTree;      ///< feature entities of the background geometry (NULL until storeCadInterfaces)
    CadInterface*              m_UniCadInterface;  ///< universal CAD interface for all boundary conditions

    QMap<QAction*, Operation*> m_PluginOperations;
    QAction* m_EscAction;

    int m_SolverIndex;// deprecated
    SolverTools m_OpenFoamTools;

  // recent file list support
  private:
    QMap<QString,QDateTime> m_RecentFiles;
    QMenu* recentFileMenu() { return ui.menuOpen_recent; }
    void readRecentFiles();
    void writeRecentFiles();
    void addRecentFile(QString file_name, QDateTime date);
  private slots:
    void openRecent(QAction *action);

  public:
    void resetXmlDoc();

    /// enable/disable headless (batch) mode -- call before constructing the window
    static void setBatchMode(bool on) { m_BatchMode = on; }
    static bool batchMode() { return m_BatchMode; }

    /// load the XML case description (settings, boundary conditions) from an .egc/.xml file without touching the grid
    bool loadSettingsXml(QString file_name);

  private: // static attributes

    /**
     * Platform independant access to application settings.
     * For a UNIX system the user preferences will be stored in the file
     * folder ".config/enGits/enGrid.conf" in the user's home directory;
     * on Windows preferences will be stored in the registry.
     */
    static QSettings m_qset;

    /**
     * The current working directory of enGrid
     */
    static QString m_cwd;

    /**
     * Is the current case unsaved?
     */
    static bool m_UnSaved;

    /** a static this pointer (somewhat ugly, but there is only one MainWindow) */
    static GuiMainWindow* THIS;

    /** headless (batch) mode: no rendering, no output redirection, no auto-open */
    static bool m_BatchMode;

    vec3_t m_ClipBBoxCentre;
    vec3_t m_ClipNormal;
    double m_ClipAxisExtent;

    // clip preview: while the offset slider is touched (drag, wheel, keys, groove click) the volume actors are off and
    // only the transparent plane follows the slider; the clipped volume is built once, on release or, for the moves
    // without a press, when the slider has rested for the settle interval
    QTimer *m_ClipSettleTimer;
    bool    m_ClipDragging;   ///< between sliderPressed and sliderReleased
    bool    m_ClipPreview;    ///< the volume actors are off and the plane is shown

  private: // methods
    void    applyUndoSettings();          ///< the undo settings (constructor and settings dialog)
    QString caseXml();                    ///< the case's XML with the current boundary conditions (the part of a snapshot beside the grid)
    bool    restoreCaseXml(QString xml);  ///< the inverse: XML document, boundary conditions
    void    updateUndoActions();          ///< enable the actions and name the step
    void    afterUndoRedo();              ///< boundary codes, indices, actors after a restored grid
    void    updateActorsNow(bool forced); ///< the pipelines and one render; GUI thread only
    bool    undoSteps(int offset);        ///< offset < 0: that many undos, > 0: that many redos; the display is updated once at the end

    void        setupVtk();
    static void pickCallBack( vtkObject *caller, unsigned long int eid, void *clientdata, void *calldata );
    static void renderCallBack( vtkObject *caller, unsigned long int eid, void *clientdata, void *calldata );
    static void nodeKeyCallBack( vtkObject *caller, unsigned long int eid, void *clientdata, void *calldata );
    void        updateSurfaceActors( bool forced );
    void        updateVolumeActors( bool forced );
    void        updateSourceActors();   ///< the actors of the edge length sources: rebuilt when the sources text changed, shown by the display options
    void        applyQuickClip(vec3_t normal);
    void        setClipOrigin(vec3_t x);   ///< the point of the clipping plane on all five volume cell extractors
    void        setClipNormal(vec3_t n);   ///< the normal of the clipping plane on all five volume cell extractors
    void        enterClipPreview();        ///< volume actors off, the transparent plane on at the slider's position
    void        leaveClipPreview();        ///< plane off, the clipped volume built once and shown

  private slots:

    void setClipX( const QString &txt );
    void setClipY( const QString &txt );
    void setClipZ( const QString &txt );
    void setClipNX( const QString &txt );
    void setClipNY( const QString &txt );
    void setClipNZ( const QString &txt );

    void clipPosX();
    void clipNegX();
    void clipPosY();
    void clipNegY();
    void clipPosZ();
    void clipNegZ();
    void setClipOffsetFromSlider(int sliderValue);
    void setClipOffsetFromText(const QString &txt);
    void clipSliderPressed();    ///< start of a drag: preview on
    void clipSliderReleased();   ///< end of a drag: preview off, one complete update
    void clipSettleTimerFired(); ///< a move without a press (wheel, keys, groove click) has rested: preview off

    void openBC();
    void saveBC();

    void openPhysicalBoundaryConditions();
    void savePhysicalBoundaryConditions();

    void openGrid(QString file_name);

    void pluginCalled();
    void onEsc();

  public: // methods
    GuiMainWindow();///< Default constructor.
    GuiMainWindow(QString file_name);///< Constructor which opens a file directly.

  private:
    /**
     * This function connects the menu and toolbar actions and
     * the VTK basics(i.e. renderer, actor, ...) will be set up.
     * Furthermore preferences will be read from qset.
     */
    void setupGuiMainWindow();
    bool m_open_last;

  public:
    /**
     * Preferences will be written back.
     */
    virtual ~GuiMainWindow();

    /**
     * Get the VTK render window
     * @return the VTK render window
     */
    vtkRenderWindow* getRenderWindow();

    /**
     * Get the VTK renderer
     * @return the VTK renderer
     */
    vtkRenderer* getRenderer();

    /**
     * Get the Qt-VTK interactor
     * @return the Qt-VTK interactor
     */
    QVTKInteractor* getInteractor();

    /**
     * Get a pointer to the current grid object
     * @return a pointer to the current vtkUnstructuredGrid object
     */
    vtkUnstructuredGrid* getGrid() { return m_Grid; }
    int     undoSnapshot(QString label);  ///< snapshot of the main grid before a grid operation (Operation calls it); the snapshot's number, 0 if none was taken
    void    undoDiscard(int seq);         ///< forget that snapshot again (the operation did nothing)
    void    undoClear();                  ///< a new case: the history goes
    QString undoSummary();                ///< steps and memory of the history, for the status bar

    void setBusy() { m_Busy = true; updateStatusBar(); updateUndoActions(); }    ///< an operation owns the grid: no undo/redo until it has finished
    void setIdle() { m_Busy = false; updateStatusBar(); updateUndoActions(); }

    /// Returns the path to the currently loaded file
    QString getFilePath();

    /// Returns the index of the solver to use. The index corresponds to the position in solvers.txt .
    void setSolverIndex(int x) {m_SolverIndex = x;}
    int getSolverIndex() {return m_SolverIndex;}

  public: // static methods

    /**
     * Get the current working directory.
     * @return the current working directory
     */
    static QString getCwd();

    /**
     * Set the current working directory
     * @param dir the current working directory
     */
    static void setCwd( QString dir );

    /**
     * Set m_UnSaved.
     * @param unsaved Do you want to be asked where to save when clicking on save next time?
     */
    static void setUnsaved( bool unsaved );

    /**
     * Get the currently picked cell.
     * @return the picked cell ID or -1 if no cell has been picked
     */
    vtkIdType getPickedCell();

    /**
     * Get the currently picked point.
     * @return the picked point ID or -1 if no point has been picked
     */
    vtkIdType getPickedPoint();

    vtkIdType getPickedObject() { return m_PickedObject; }

    /**
     * Access to the QSettings object
     */
    static QSettings* settings() { return &m_qset; }

    BoundaryCondition getBC(int bc) { return m_bcmap[bc]; }
    BoundaryCondition getBC(BoundaryCondition BC);
    VolumeDefinition  getVol( QString volname ) { return m_VolMap[volname]; }
    void clearBCs() { m_bcmap.clear(); }
    void setBC(int bc, BoundaryCondition BC) { BC.setCode(bc); m_bcmap[bc] = BC; }

    QList<VolumeDefinition> getAllVols();
    void setAllVols( QList<VolumeDefinition> vols );
    void createDefaultVol();

    QList<PhysicalBoundaryCondition> getAllPhysicalBoundaryConditions();
    void setAllPhysicalBoundaryConditions (QList<PhysicalBoundaryCondition> physical_boundary_conditions);
    void setAllPhysicalBoundaryConditions (QMap<QString, PhysicalBoundaryCondition> physical_boundary_conditions);
    bool physicalTypeDefined(QString name) { return m_PhysicalBoundaryConditionsMap.contains(name); }
    PhysicalBoundaryCondition getPhysicalBoundaryCondition(QString name) { return m_PhysicalBoundaryConditionsMap[name]; }

    static GuiMainWindow* pointer() { return THIS; }
    static void lock();
    static void unlock();
    static bool tryLock();
    void getAllBoundaryCodes(QVector<int> &bcs);
    QSet<int> getAllBoundaryCodes();
    QList<int> getDefinedBoundaryCodes() { return m_bcmap.keys(); }  ///< all boundary codes with a definition (name/type), present in the grid or not
    void getDisplayBoundaryCodes(QSet<int> &bcs);
    vtkPointPicker* getPointPicker() { return ( m_PointPicker );}
    vtkCellPicker*  getCellPicker()  { return ( m_CellPicker  );}
    vtkSphereSource* getPickSphere() { return ( m_PickSphere );}
    bool pickPoint( vtkIdType id_point );
    bool pickCell( vtkIdType id_cell );
    vtkIdType pickNearestNode(int x, int y, vtkRenderer *ren);
    vtkIdType pickNearestCell(int x, int y, vtkRenderer *ren);
    void infoPoint(vtkIdType id_node);
    void infoCell(vtkIdType id_cell);

    QString getFilename() { return( m_CurrentFilename ); }
    QString settingsDirectory() const { return m_SettingsDirectory; }   ///< directory of the last settings file loaded ("" if none)
    void setFilename(QString filename) { m_CurrentFilename = filename; }

    CadInterface* getCadInterface(int bc, bool allow_null = false);
    void setCadInterface(CadInterface* cad_interface, int bc) { m_CadInterfaces[bc] = cad_interface; }
    void setUniversalCadInterface(CadInterface* cad_interface);
    bool checkCadInterfaces();

    /// feature entities of the background geometry; NULL before storeCadInterfaces()
    FeatureTree* getFeatureTree() { return m_FeatureTree; }

    /**
     * The feature angle of the case in degrees: the one dihedral angle above which an edge of the geometry is a
     * feature -- for the feature tree, the CAD interface, the surface mesher and the shell layer alike. It is a
     * property of the geometry and lives in the case (section engrid/surface/feature_angle), not in the settings
     * file of the machine (Oliver 2026-10-16: the same case meshed differently on two machines, three readers had
     * three fallbacks). A case without it adopts the old machine setting if there is one, else 20 degrees, and
     * keeps it from then on.
     */
    double featureAngle();
    void   setFeatureAngle(double degrees);   ///< into the case; the feature tree and the CAD interface follow if it changed
    void   updateFeatureTree();               ///< rebuild the feature tree and the CAD interface if the case's angle is not theirs

    void resetProgress(QString info_text, int p_max);
    void setProgress(int p);

  public slots:

    void setUseVTKInteractor( int a_UseVTKInteractor );
    void setPickMode( bool a_UseVTKInteractor, bool a_CellPickerMode );

    /// install the picker which matches the current pick mode on the interactor and refresh
    void updatePickerMode();

    /// world size of a fixed number of pixels at x, so the pick marker is visible at any zoom
    double pickMarkerRadius(vec3_t x);

    /// resize the pick marker to its fixed pixel size for the camera as it is now
    void updatePickMarkerSize();

    void exit();                           ///< Exit the application
    void importSTL();                      ///< Import an STL file (ASCII or binary)
    void reportGeometryHealth();           ///< print the health report of the imported geometry (SurfaceHealthReport) on the console

    void importGmsh1Ascii();               ///< Import a Gmsh grid from an ASCII file -- using version 1.0 of the Gmsh file format
    void exportGmsh1Ascii();               ///< Export a grid from to an ASCII Gmsh file -- using version 1.0 of the Gmsh file format
    void importGmsh2Ascii();               ///< Import a Gmsh grid from an ASCII file -- using version 2.0 of the Gmsh file format
    void exportGmsh2Ascii();               ///< Export a grid from to an ASCII Gmsh file -- using version 2.0 of the Gmsh file format
    void exportNeutral();                  ///< Export a grid to neutral format for NETGEN
    void updateActors( bool force = false ); ///< Update the VTK output and render; from an operation's thread it is done in the GUI thread while the operation waits
    void operationFinished();                ///< the end of a background operation (queued from its thread): idle, boundary codes, one redraw
    void forceUpdateActors();              ///< Force an update of the VTK output
    void scaleToData();                    ///< Scale to data
    void zoomAll();                        ///< Move the camera in order to show everything on the screen
    void zoomOnPickedObject();
    void centreView();                     ///< Put the focal point onto the surface in the middle of the view, so the wheel keeps zooming in
    void deselectAll();
    void printGrid() {cout << "PrintGrid() called!" << endl; cout_grid( cout, m_Grid, true, true, true, true );}
    void info();

    void undo();
    void redo();
    void undoHistory();   ///< the dialog with every stored step (tier, size); a click jumps there

    void open();                           ///< Open an existing case
    void open( QString file_name, bool update_current_filename = true ); ///< Open case file_name
    void save();                           ///< Save the current case
    void saveAs();                         ///< Save the current case -- using a different file name
    QString saveAs( QString file_name, bool update_current_filename = true );   ///< Save the current case as file_name. Returns name under which file was saved (with missing .egc extension for example).

    void updateStatusBar();                ///< Update the status bar
    void selectBoundaryCodes();            ///< Select the boundary codes to be displayed/hidden
    void updateBoundaryCodes( bool all_on ); ///< Update the boundary code book keeping (e.g. after reading a mesh).
    void normalExtrusion();                ///< Normal extrusion of boundary elements (no validity check).
    void setAxesVisibility();              ///< Toggle the visibility of the axes annotation.
    void setViewingMode();                 ///< Toggle orthogonal viewing mode.
    void setMeshEdgeVisibility();          ///< Toggle the wireframe drawn on top of the surface and volume cells
    void viewNodeIDs();                    ///< Toggle node ID viewing mode.
    void viewCellIDs();                    ///< Toggle cell ID viewing mode.
    void changeSurfaceOrientation();       ///< Change the orientation of all surface elements
    void checkSurfaceOrientation();        ///< Check and, if required, change the orientation of all surface elements
    void improveAspectRatio();             ///< Eliminate edges in order to improve the aspect ratio of the cells
    void exportAsciiStl();                 ///< Write surface elements to an ASCII STL file.
    void exportBinaryStl();                ///< Write surface elements to a binary STL file.
    void exportAsciiPly();                 ///< Write surface elements to an ASCII PLY file.
    void exportBinaryPly();                ///< Write surface elements to a binary PLY file.
    void editBoundaryConditions();         ///< Edit boundary conditions (names and types)
    void configure();                      ///< Edit settings
    void about();                          ///< Display an about message
    void markOutputLine();                 ///< Mark the current position in the output window

    QString getXmlSection( QString name );                 ///< Get a section from the XML case description
    void    setXmlSection( QString name, QString contents ); ///< Set a section of the XML case description

    void storeViewSettings();    ///< the camera, the hidden boundary codes, the display options and the clipping plane into the case section engrid/view (saved with the case)
    void restoreViewSettings();  ///< apply the case section engrid/view to the window (nothing happens when the case has none)

    void viewRight();
    void viewLeft();
    void viewTop();
    void viewBottom();
    void viewFront();
    void viewBack();

    void appendOutput( QString txt ) { ui.textEditOutput->append( txt ); }
    void clearOutput() { ui.textEditOutput->clear(); }
    void updateOutput();
    void periodicUpdate();

    void storeCadInterfaces(bool nosave = false);
    void resetCadInterfaces();

    void logOn() { m_CoutBuffer.str(""); m_Log = true; }
    void logOff() { m_Log = false; }

    // SLOTS for all standard operations should be defined below;
    // entries should look like this:
    // void callOperationName() { EG_STDSLOT(OperationName); };
    // The actual class name in this case, however, would be GuiOperationName.
    //
    // the following line can be used as a template:
    // void call() { EG_STDSLOT(); };
    // IMPORTANT: Using EG_STDSLOT sets lock_gui to true, while EG_STDINTERSLOT does not (default is lock_gui = false)
    // This is important to determine whether an operation should try to lock the main mutex or not.
    // If lock_gui is true, the operation will try to lock the main mutex. If it fails (mutex locked by other operation), the operation is stopped.
    // SUMMARY:
    // EG_STDSLOT = background operation (There can not be more than one background operation!)
    // EG_STDINTERSLOT = foreground operation
    // Note: In practice, EG_STDINTERSLOT locks everything, while EG_STDSLOT prevents other operations, but doesn't lock the text output or prevent minimizing the window.

    void callCreateSurfaceMesh() { EG_STDINTERSLOT( GuiCreateSurfaceMesh ); }
    void callCreateVolumeMesh() { EG_STDSLOT( VolumeMesher ); }   ///< the one volume mesh operation: the prism layer and the tetrahedral fill, or the layer alone ("stop after prism layer" in the mesh parameters)
    void callDivideBoundaryLayer() { EG_STDSLOT( GuiDivideBoundaryLayer ); }
    void callSetBoundaryCode()  { EG_STDINTERSLOT( GuiSetBoundaryCode ); }
    void callDeleteBadAspectTris() { EG_STDINTERSLOT( GuiDeleteBadAspectTris ); }
    void callDeletePickedCell() { EG_STDSLOT( DeletePickedCell ); }
    void callMergeNodes();
    void callInsertNewCell();
    void callDeletePickedPoint();
    void callBoxSelect() { EG_STDINTERSLOT( BoxSelect ); }
    void callCheckSurfaceIntegrity() { EG_STDINTERSLOT( CheckSurfaceIntegrity ); }
    void callPick_cell_point() { EG_STDINTERSLOT( GuiPick ); }
    void callTransform() { EG_STDINTERSLOT( GuiTransform ); }
    void callUpdateSurfProj() { EG_STDINTERSLOT( UpdateSurfProj ); }
    void callImportOpenFoamCase() { EG_STDREADERSLOT(FoamReader); }
    void callMirrorMesh() { EG_STDSLOT(GuiMirrorMesh); }
    void callFillPlane() { EG_STDSLOT( GuiFillPlane ); }
    /// the repair runs in its own thread like the surface mesher (the dialog first, in the GUI thread): the status line
    /// says busy, the view follows at operationFinished
    void callRepairSurface() { GuiRepairSurface *oper = new GuiRepairSurface(); oper->setLockGui(); (*oper)(); oper->del(); }   ///< the repair stage of the batch (--repair) from the GUI: SurfaceRepair with the case's surface settings

    void callFixSTL();

    void callFoamWriter()                 { EG_STDINTERSLOT( FoamWriter ); }
    void callExportDnm()                  { EG_STDINTERSLOT( DnmWriter ); }       ///< DrNUM's native mesh file (.dnm), dual or primal, no converter
    void callCreateDualMesh()             { EG_STDSLOT( CreateDualMesh ); }       ///< the one-go dual in place of the volume grid (polyhedra)
    void callCgnsWriter()                 { EG_STDINTERSLOT( CgnsWriter ); }
    void callVtkReader()                  { EG_STDREADERSLOT( VtkReader ); }
    void callBlenderReader()              { EG_STDREADERSLOT( BlenderReader ); }
    void callObjReader()                  { EG_STDREADERSLOT( ObjReader ); }       ///< Wavefront OBJ: objects as patches, *_thin objects with a rule per component
    void callBlenderWriter()              { EG_STDREADERSLOT( BlenderWriter ); }
    void callPolyDataReader()             { EG_STDREADERSLOT( PolyDataReader ); }
    void callReducedPolyDataReader()      { EG_STDREADERSLOT( ReducedPolyDataReader ); }
    void callSeligAirfoilReader()         { EG_STDREADERSLOT( SeligAirfoilReader ); }
    void callMultiSolidAsciiStlReader()   { EG_STDREADERSLOT( MultiSolidAsciiStlReader ); }

    void callExportSu2()                  { EG_STDREADERSLOT( Su2Writer ); }
    void callExportDolfyn()               { EG_STDREADERSLOT( DolfynWriter ); }

    void callExportDrNum()                { EG_STDREADERSLOT( DrNumWriter ); }

    void callSurfaceMesher()              { EG_STDSLOT(GuiSurfaceMesher); }
    void callReduceSurfaceTriangulation() { EG_STDSLOT(ReduceSurfaceTriangulation); }
    void callEliminateSmallBranches()     { EG_STDSLOT(EliminateSmallBranches); }
    void callSmoothAndSwapSurface()       { EG_STDSLOT(SmoothAndSwapSurface); }
    void callCheckForOverlap()            { EG_STDSLOT(CheckForOverlap); }

    void callFixCADGeometry()             { EG_STDSLOT(FixCadGeometry); }
    void callFlowConditions()             { EG_STDSLOT(GuiFlowConditions); }

};

#endif
