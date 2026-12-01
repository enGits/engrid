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
#ifndef GUIFLOWCONDITIONS_H
#define GUIFLOWCONDITIONS_H

#include "dialogoperation.h"
#include "flowconditions.h"
#include "ui_guiflowconditions.h"

#include <QCheckBox>
#include <QLineEdit>

/**
 * The flow conditions dialog (menu "Flow conditions / y+"): the flight state from any two given quantities, the
 * wall quantities and the first cell height per reference length, stored in the case section engrid/flow on OK
 * (FlowConditions::write()) and read from it when the dialog opens. "write layer rules" puts one y0 rule per
 * patch named in the table into the layer rules of the mesh parameters.
 */
class GuiFlowConditions : public DialogOperation<Ui::GuiFlowConditions, Operation>
{
  EG_NOT_UNDOABLE   // writes the flow settings only

  Q_OBJECT

protected: // attributes

  FlowConditions m_Flow;
  bool           m_Filling;   ///< the fields are being written from m_Flow: their signals are ignored
  QCheckBox     *m_Given[FlowConditions::NumQuantities];
  QLineEdit     *m_Value[FlowConditions::NumQuantities];

protected: // methods

  virtual void before();
  virtual void operate();

  void toFlow();     ///< the fields and the table into m_Flow
  void fromFlow();   ///< m_Flow into the fields, the state text and the table (inputs and derived values)
  void compute();      ///< toFlow, then solveAndShow
  void solveAndShow(); ///< solve m_Flow, fromFlow, the status line (the row buttons change m_Flow themselves and must not read the table again)

protected slots:

  void changed();
  void addRow();
  void removeRow();
  void writeLayerRules();

public: // methods

  GuiFlowConditions();

};

#endif // GUIFLOWCONDITIONS_H
