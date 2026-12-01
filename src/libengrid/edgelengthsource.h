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

#ifndef EDGELENGTHSOURCE_H
#define EDGELENGTHSOURCE_H

class EdgeLengthSource;
template <class UI> class GuiEdgeLengthSourceDlg;
template <class UI> class GuiEdgeLengthSource;

#include "egvtkobject.h"
#include <vtkSmartPointer.h>
#include <vtkPolyData.h>


class EdgeLengthSource : public EgVtkObject
{

protected: // attributes

  QString m_Name;


public:

  virtual ~EdgeLengthSource() {}   // deleted through the base pointer by EdgeLengthSourceManager (2026-10-23/26)
  virtual bool    read(QString) { return false; }
  virtual QString write() { return QString(); }
  virtual void    config() {}
  virtual double  edgeLength(vec3_t x) = 0;

  /// the shape of the source for the 3D view (NULL: nothing to draw)
  virtual vtkSmartPointer<vtkPolyData> displaySurface() { return vtkSmartPointer<vtkPolyData>(); }

  /// a closed frustum from x1 (radius r1) to x2 (radius r2) with n segments: the shape of the cone and the pipe sources
  static vtkSmartPointer<vtkPolyData> frustum(vec3_t x1, vec3_t x2, double r1, double r2, int n = 48);

  void setName(QString name) { m_Name = name; }
  QString name() { return m_Name; }

};

// ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

template <class UI>
class GuiEdgeLengthSourceDlg : public QDialog
{

  friend class GuiEdgeLengthSource<UI>;

protected: // attributes

  UI m_UI; ///< The user interface definition from QtDesigner


public: // methods

  GuiEdgeLengthSourceDlg();

};

// . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . .

template <class UI>
GuiEdgeLengthSourceDlg<UI>::GuiEdgeLengthSourceDlg()
{
  m_UI.setupUi(this);
}


// ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

template <class UI>
class GuiEdgeLengthSource : public EdgeLengthSource
{

protected: // attributes

  GuiEdgeLengthSourceDlg<UI> *m_Dlg;


protected: // methods

  UI& ui() { return m_Dlg->m_UI; }


public:

  GuiEdgeLengthSource();
  virtual void config();
  virtual void setDlgFields() = 0;
  virtual void readDlgFields() = 0;

};

// . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . .


template <class UI>
GuiEdgeLengthSource<UI>::GuiEdgeLengthSource()
{
  m_Name = "unnamed";
}

template <class UI>
void GuiEdgeLengthSource<UI>::config()
{
  m_Dlg = new GuiEdgeLengthSourceDlg<UI>;
  setDlgFields();
  if (m_Dlg->exec()) {
    readDlgFields();
  }
  delete m_Dlg;
}


#endif // EDGELENGTHSOURCE_H
