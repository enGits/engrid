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
#ifndef guicreatesurfacemesh_H
#define guicreatesurfacemesh_H

#include "ui_guicreatesurfacemesh.h"
#include "dialogoperation.h"
#include "vertexmeshdensity.h"
#include "surfaceoperation.h"
#include "edgelengthsourcemanager.h"
#include "shelllayer.h"

#include <vtkPolyDataAlgorithm.h>

class GuiCreateSurfaceMesh : public DialogOperation<Ui::GuiCreateSurfaceMesh, SurfaceOperation>
{
  EG_NOT_UNDOABLE   // writes the surface settings only; the mesher is GuiSurfaceMesher

  Q_OBJECT;

private slots:
  void updateLayerFieldStates();   ///< a field which only makes sense with a box ticked is enabled with that box
  void expertDefaults();           ///< the expert settings of the layer back to the measured defaults

  void SelectAll_BC();
  void ClearAll_BC();
  void SelectAll_BLayer();
  void ClearAll_BLayer();

protected: // methods

  virtual void operate();

private:

  int Nbc;
  EdgeLengthSourceManager m_ELSManager;
  int m_NumRows;
  int m_NumCols;
  QVector<QVector<QString> > m_Table;
  void setTextFromTable();
  void getTableFromText();
  void expertToFields(const ShellLayer::Parameters &p);   ///< the expert settings of the layer into the fields behind "expert settings"
  void fieldsToExpert(ShellLayer::Parameters &p) const;   ///< .. and back
  static bool expertDiffers(const ShellLayer::Parameters &p);   ///< any expert setting off its measured default (the group is shown open then)

public:

  GuiCreateSurfaceMesh();

  virtual void done(int result);   ///< remembers the window size (QSettings) for the next call of the dialog, then QDialog::done

  QString current_filename;

public slots:

  int  readSettings();
  int  writeSettings();
  void read()      { m_ELSManager.read(); }
  void write()     { m_ELSManager.write(); }
  void edit()      { m_ELSManager.edit(); }
  void remove()    { m_ELSManager.remove(); }
  void addSphere() { m_ELSManager.addSphere(); }
  void addCone()   { m_ELSManager.addCone(); }
  void addBox()    { m_ELSManager.addBox(); }
  void addPipe()   { m_ELSManager.addPipe(); }
  void addGeometry() { m_ELSManager.addGeometry(); }


};

#endif
