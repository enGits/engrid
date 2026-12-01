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
#include <QRegularExpression>
#include "guiflowconditions.h"
#include "guimainwindow.h"

#include <QLabel>
#include <QHeaderView>
#include <QTableWidgetItem>
#include <cmath>
#include <iostream>

GuiFlowConditions::GuiFlowConditions()
{
  m_Filling = false;
  const char *labels[FlowConditions::NumQuantities] = { "altitude", "temperature", "pressure", "Mach number", "velocity", "Reynolds number", "dynamic pressure" };
  const char *units[FlowConditions::NumQuantities]  = { "m", "K", "Pa", "", "m/s", "of the first reference length", "Pa" };
  for (int q = 0; q < FlowConditions::NumQuantities; ++q) {
    m_Given[q] = new QCheckBox(labels[q]);
    m_Given[q]->setToolTip("ticked: an input; two inputs fix the flight state (typed temperature and pressure count as one), the rest follows");
    m_Value[q] = new QLineEdit;
    m_Ui.gridFlight->addWidget(m_Given[q], q, 0);
    m_Ui.gridFlight->addWidget(m_Value[q], q, 1);
    m_Ui.gridFlight->addWidget(new QLabel(units[q]), q, 2);
    connect(m_Given[q], SIGNAL(toggled(bool)),     this, SLOT(changed()));
    connect(m_Value[q], SIGNAL(editingFinished()), this, SLOT(changed()));
  }
  QLineEdit *edits[] = { m_Ui.lineEditYPlus, m_Ui.lineEditY0Check, m_Ui.lineEditWallTemperature, m_Ui.lineEditTransition,
                         m_Ui.lineEditGrowth, m_Ui.lineEditTu, m_Ui.lineEditViscosityRatio };
  for (size_t i = 0; i < sizeof(edits)/sizeof(edits[0]); ++i) {
    connect(edits[i], SIGNAL(editingFinished()), this, SLOT(changed()));
  }
  connect(m_Ui.checkBoxAdiabatic, SIGNAL(toggled(bool)), this, SLOT(changed()));
  QStringList headers;
  headers << "name" << "length [m]" << "regime" << "patches"
          << "Re" << "found" << "T wall [K]" << "cf" << "u_tau [m/s]" << "y0 [m]" << "y+ of check" << "delta [m]" << "layers" << "last layer [m]";
  m_Ui.tableReferences->setColumnCount(headers.size());
  m_Ui.tableReferences->setHorizontalHeaderLabels(headers);
  m_Ui.tableReferences->horizontalHeader()->setStretchLastSection(true);
  m_Ui.tableReferences->setToolTip("name, length, regime (auto, laminar, turbulent) and patches (boundary names, separated by spaces) are typed; the rest follows");
  connect(m_Ui.tableReferences,    SIGNAL(itemChanged(QTableWidgetItem*)), this, SLOT(changed()));
  connect(m_Ui.pushButtonAddRow,     SIGNAL(clicked()), this, SLOT(addRow()));
  connect(m_Ui.pushButtonRemoveRow,  SIGNAL(clicked()), this, SLOT(removeRow()));
  connect(m_Ui.pushButtonLayerRules, SIGNAL(clicked()), this, SLOT(writeLayerRules()));
}

void GuiFlowConditions::before()
{
  QString text = GuiMainWindow::pointer()->getXmlSection("engrid/flow");
  if (!text.trimmed().isEmpty()) {
    QString error;
    if (!m_Flow.read(text, error)) {
      std::cout << "warning: " << qPrintable(error) << std::endl;
    }
  }
  if (m_Flow.references.isEmpty()) {
    FlowConditions::Reference ref;
    ref.name = "body";
    m_Flow.references.append(ref);
  }
  fromFlow();
  compute();
}

void GuiFlowConditions::operate()
{
  compute();
  GuiMainWindow::pointer()->setXmlSection("engrid/flow", m_Flow.write());
}

void GuiFlowConditions::toFlow()
{
  for (int q = 0; q < FlowConditions::NumQuantities; ++q) {
    m_Flow.given[q] = m_Given[q]->isChecked();
    if (m_Flow.given[q]) {
      m_Flow.value[q] = m_Value[q]->text().toDouble();
    }
  }
  m_Flow.yplus                  = m_Ui.lineEditYPlus->text().toDouble();
  m_Flow.y0_check               = m_Ui.lineEditY0Check->text().toDouble();
  m_Flow.adiabatic              = m_Ui.checkBoxAdiabatic->isChecked();
  m_Flow.wall_temperature_input = m_Ui.lineEditWallTemperature->text().toDouble();
  m_Flow.transition_reynolds    = m_Ui.lineEditTransition->text().toDouble();
  m_Flow.growth                 = m_Ui.lineEditGrowth->text().toDouble();
  m_Flow.turbulence_intensity   = m_Ui.lineEditTu->text().toDouble();
  m_Flow.viscosity_ratio        = m_Ui.lineEditViscosityRatio->text().toDouble();
  QTableWidget *t = m_Ui.tableReferences;
  QList<FlowConditions::Reference> refs;
  for (int row = 0; row < t->rowCount(); ++row) {
    FlowConditions::Reference ref;
    if (row < m_Flow.references.size()) {
      ref = m_Flow.references[row];   // the derived values stay until solve() replaces them
    }
    auto text = [&](int col) { QTableWidgetItem *item = t->item(row, col); return item ? item->text().trimmed() : QString(); };
    ref.name = text(0).replace(QRegularExpression("\\s+"), "_");
    if (ref.name.isEmpty()) {
      ref.name = QString("ref%1").arg(row + 1);
    }
    ref.length  = text(1).toDouble();
    ref.regime  = (text(2) == "laminar" || text(2) == "turbulent") ? text(2) : "auto";
    ref.patches = text(3).split(QRegularExpression("[,\\s]+"), Qt::SkipEmptyParts).join(" ");
    refs.append(ref);
  }
  m_Flow.references = refs;
}

void GuiFlowConditions::fromFlow()
{
  m_Filling = true;
  for (int q = 0; q < FlowConditions::NumQuantities; ++q) {
    m_Given[q]->setChecked(m_Flow.given[q]);
    m_Value[q]->setText(std::isnan(m_Flow.value[q]) ? QString("") : FlowConditions::number(m_Flow.value[q]));
    m_Value[q]->setReadOnly(!m_Flow.given[q]);
  }
  m_Ui.lineEditYPlus->setText(FlowConditions::number(m_Flow.yplus));
  m_Ui.lineEditY0Check->setText(FlowConditions::number(m_Flow.y0_check));
  m_Ui.checkBoxAdiabatic->setChecked(m_Flow.adiabatic);
  m_Ui.lineEditWallTemperature->setText(FlowConditions::number(m_Flow.wall_temperature_input));
  m_Ui.lineEditWallTemperature->setEnabled(!m_Flow.adiabatic);
  m_Ui.lineEditTransition->setText(FlowConditions::number(m_Flow.transition_reynolds));
  m_Ui.lineEditGrowth->setText(FlowConditions::number(m_Flow.growth));
  m_Ui.lineEditTu->setText(FlowConditions::number(m_Flow.turbulence_intensity));
  m_Ui.lineEditViscosityRatio->setText(FlowConditions::number(m_Flow.viscosity_ratio));
  QString state;
  if (m_Flow.solved) {
    state += "density            " + FlowConditions::number(m_Flow.density) + " kg/m3\n";
    state += "dynamic viscosity  " + FlowConditions::number(m_Flow.viscosity) + " Pa s\n";
    state += "kinematic visc.    " + FlowConditions::number(m_Flow.kinematic_viscosity) + " m2/s\n";
    state += "speed of sound     " + FlowConditions::number(m_Flow.speed_of_sound) + " m/s\n";
    state += "total temperature  " + FlowConditions::number(m_Flow.total_temperature) + " K\n";
    state += "total pressure     " + FlowConditions::number(m_Flow.total_pressure) + " Pa\n";
    state += "pitot pressure     " + FlowConditions::number(m_Flow.pitot_pressure) + " Pa\n";
    if (m_Flow.k > 0) {
      state += "k                  " + FlowConditions::number(m_Flow.k) + " m2/s2\n";
      state += "omega              " + FlowConditions::number(m_Flow.omega) + " 1/s\n";
      state += "epsilon            " + FlowConditions::number(m_Flow.epsilon) + " m2/s3\n";
    }
    state += m_Flow.standard_atmosphere ? "standard atmosphere" : "typed temperature and pressure";
  }
  m_Ui.textState->setPlainText(state);
  QTableWidget *t = m_Ui.tableReferences;
  t->setRowCount(m_Flow.references.size());
  for (int row = 0; row < m_Flow.references.size(); ++row) {
    const FlowConditions::Reference &ref = m_Flow.references[row];
    QStringList cells;
    cells << ref.name << FlowConditions::number(ref.length) << ref.regime << ref.patches;
    if (m_Flow.solved) {
      cells << FlowConditions::number(ref.reynolds) << (ref.laminar ? "laminar" : "turbulent") << FlowConditions::number(ref.wall_temperature)
            << FlowConditions::number(ref.cf) << FlowConditions::number(ref.u_tau) << FlowConditions::number(ref.y0)
            << (m_Flow.y0_check > 0 ? FlowConditions::number(ref.yplus_of_y0) : QString("-"))
            << FlowConditions::number(ref.delta) << (ref.layers > 0 ? FlowConditions::number(ref.layers) : QString("-"))
            << (ref.layers > 0 ? FlowConditions::number(ref.last_layer) : QString("-"));
    } else {
      for (int col = 4; col < t->columnCount(); ++col) cells << "";
    }
    for (int col = 0; col < cells.size(); ++col) {
      QTableWidgetItem *item = new QTableWidgetItem(cells[col]);
      if (col >= 4) {
        item->setFlags(item->flags() & ~Qt::ItemIsEditable);
      }
      t->setItem(row, col, item);
    }
  }
  t->resizeColumnsToContents();
  m_Filling = false;
}

void GuiFlowConditions::compute()
{
  if (m_Filling) {
    return;
  }
  toFlow();
  solveAndShow();
}

void GuiFlowConditions::solveAndShow()
{
  bool ok = m_Flow.solve();
  fromFlow();
  m_Ui.labelStatus->setText(ok ? QString("") : m_Flow.message);
}

void GuiFlowConditions::changed()
{
  compute();
}

void GuiFlowConditions::addRow()
{
  if (m_Filling) {
    return;
  }
  toFlow();
  FlowConditions::Reference ref;
  ref.name = QString("ref%1").arg(m_Flow.references.size() + 1);
  m_Flow.references.append(ref);
  solveAndShow();   // not compute(): its toFlow() would read the table, which does not hold the new row yet
}

void GuiFlowConditions::removeRow()
{
  int row = m_Ui.tableReferences->currentRow();
  if (m_Filling || row < 0) {
    return;
  }
  toFlow();
  if (row < m_Flow.references.size()) {
    m_Flow.references.removeAt(row);
  }
  solveAndShow();   // not compute(): its toFlow() would read the removed row back from the table
}

void GuiFlowConditions::writeLayerRules()
{
  compute();
  if (!m_Flow.solved) {
    return;
  }
  QString rules = m_Flow.layerRules(GuiMainWindow::pointer()->getXmlSection("engrid/shelllayer/rules"));
  GuiMainWindow::pointer()->setXmlSection("engrid/shelllayer/rules", rules);
  GuiMainWindow::pointer()->setXmlSection("engrid/flow", m_Flow.write());
  m_Ui.labelStatus->setText("layer rules written (mesh parameters, boundary layer tab):\n" + rules);
}
