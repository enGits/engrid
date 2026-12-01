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
#include "guicreatesurfacemesh.h"
#include "layerrules.h"

#include "volumemesher.h"

#include <QCheckBox>

#include "swaptriangles.h"
#include "surfacemesher.h"
#include "vertexdelegate.h"
#include "laplacesmoother.h"
#include "guimainwindow.h"
#include "containertricks.h"
#include "updatedesiredmeshdensity.h"
#include "utilities.h"

#include <vtkSmoothPolyDataFilter.h>
#include <vtkWindowedSincPolyDataFilter.h>
#include <vtkLongArray.h>
#include <vtkEgNormalExtrusion.h>
#include <vtkIdList.h>
#include <vtkCell.h>
#include <vtkCellLocator.h>
#include <vtkFloatArray.h>
#include <vtkCellArray.h>

#include <QtGui>
#include <QTextStream>

#include <iostream>
#include <fstream>
#include <cmath>

#include <cstdio>

GuiCreateSurfaceMesh::GuiCreateSurfaceMesh()
{
  EG_TYPENAME;

  populateBoundaryCodes(m_Ui.listWidget);
  populateBoundaryCodes(m_Ui.m_ListWidgetPrismaticLayers);
  m_Ui.lineEditMaximalEdgeLength->setText("1000");

  //Load settings
  readSettings();

  // the window size of the last call: the dialog is made anew every time it is opened
  {
    QSettings *qset = GuiMainWindow::settings();
    if (qset->contains("GuiCreateSurfaceMesh/size")) {
      QSize last_size = qset->value("GuiCreateSurfaceMesh/size").toSize();
      if (last_size.isValid()) {
        resize(last_size);
      }
    }
  }


  Nbc = m_Ui.listWidget-> count ();

  current_filename= GuiMainWindow::pointer()->getFilename();

  {
    QString buffer = GuiMainWindow::pointer()->getXmlSection("engrid/surface/table");
    QTextStream in(&buffer, QIODevice::ReadOnly);

    m_NumRows = 0;
    m_NumCols = 0;
    in >> m_NumRows >> m_NumCols;

    if (m_NumRows == 0) {
      m_NumCols = Nbc + 3;
    }

    int row, column;
    QString str;

    m_Table.clear();
    m_Table.fill(QVector<QString>(m_NumCols), m_NumRows);

    for (int i = 0; i < m_NumRows; ++i) {
      for (int j = 0; j < m_NumCols; ++j) {
        in >> row >> column >> str;
        if (str == "{{{empty}}}") {
          str = "";
        }
        m_Table[row][column] = str;
      }
    }
  }
  setTextFromTable();

  connect(m_Ui.pushButton_SelectAll_BC,   SIGNAL(clicked()), this, SLOT(SelectAll_BC()));
  connect(m_Ui.pushButton_ClearAll_BC,    SIGNAL(clicked()), this, SLOT(ClearAll_BC()));
  connect(m_Ui.pushButton_SelectAll_BC_2, SIGNAL(clicked()), this, SLOT(SelectAll_BLayer()));
  connect(m_Ui.pushButton_ClearAll_BC_2,  SIGNAL(clicked()), this, SLOT(ClearAll_BLayer()));
  foreach (QCheckBox *box, QList<QCheckBox*>() << m_Ui.checkBoxBand << m_Ui.checkBoxShellPatch << m_Ui.checkBoxDualSpacing) {
    connect(box, SIGNAL(toggled(bool)), this, SLOT(updateLayerFieldStates()));
  }
  connect(m_Ui.groupBoxExpert, SIGNAL(toggled(bool)), this, SLOT(updateLayerFieldStates()));
  connect(m_Ui.pushButtonExpertDefaults, SIGNAL(clicked()), this, SLOT(expertDefaults()));
  updateLayerFieldStates();

  m_ELSManager.setListWidget(m_Ui.listWidgetSources);
  m_ELSManager.read();
  m_ELSManager.populateListWidget();

  connect(m_Ui.pushButtonAddSphere,    SIGNAL(clicked()), this, SLOT(addSphere()));
  connect(m_Ui.pushButtonAddCone,      SIGNAL(clicked()), this, SLOT(addCone()));
  connect(m_Ui.pushButtonAddBox,       SIGNAL(clicked()), this, SLOT(addBox()));
  connect(m_Ui.pushButtonAddPipe,      SIGNAL(clicked()), this, SLOT(addPipe()));
  connect(m_Ui.pushButtonAddGeometry,  SIGNAL(clicked()), this, SLOT(addGeometry()));
  connect(m_Ui.pushButtonEditSource,   SIGNAL(clicked()), this, SLOT(edit()));
  connect(m_Ui.pushButtonDeleteSource, SIGNAL(clicked()), this, SLOT(remove()));

}



///////////////////////////////////////////

void GuiCreateSurfaceMesh::done(int result)
{
  GuiMainWindow::settings()->setValue("GuiCreateSurfaceMesh/size", size());
  QDialog::done(result);
}

int GuiCreateSurfaceMesh::readSettings()
{
  // the feature angle is a setting of the case, not of the settings section: shown whether that section exists yet
  // or not (after an import it does not, and the field kept its designer default of 20 while the case held 45 --
  // OK then wrote the 20 into the case, Oliver 2026-10-22); featureAngle() migrates the machine's old value when
  // the case has none
  m_Ui.lineEditFeatureAngle->setText(QString::number(GuiMainWindow::pointer()->featureAngle()));
  // Surface settings
  QString buffer = GuiMainWindow::pointer()->getXmlSection("engrid/surface/settings");
  if (!buffer.isEmpty()) {
    QTextStream in(&buffer, QIODevice::ReadOnly);
    QString first_token;
    in >> first_token;
    bool new_format = (first_token == "v2");

    QString max_edge, min_edge, growth;
    double nodes_per_quarter_circle;
    double feat2d, feat3d;

    if (new_format) {
      in >> max_edge >> min_edge >> growth >> nodes_per_quarter_circle;
    } else {
      // old format: first_token is max_edge
      max_edge = first_token;
      in >> min_edge >> growth >> nodes_per_quarter_circle;
    }
    m_Ui.lineEditMaximalEdgeLength->setText(max_edge);
    m_Ui.lineEditMinimalEdgeLength->setText(min_edge);
    m_Ui.lineEditGrowthFactor->setText(growth);
    m_Ui.doubleSpinBoxCurvature->setValue(nodes_per_quarter_circle);

    int num_bcs;
    in >> num_bcs;
    if (new_format) {
      // New format: each line is "bc_code state"
      QMap<int, int> bc_state_map;
      for (int i = 0; i < num_bcs; ++i) {
        int code, state;
        in >> code >> state;
        bc_state_map[code] = state;
      }
      for (int i = 0; i < m_Ui.listWidget->count(); ++i) {
        int bc = m_Ui.listWidget->item(i)->text().split(" ")[0].toInt();
        if (bc_state_map.contains(bc)) {
          m_Ui.listWidget->item(i)->setCheckState(bc_state_map[bc] ? Qt::Checked : Qt::Unchecked);
        }
      }
    } else {
      // Old format: states in order, only restore if count matches
      if (num_bcs == m_Ui.listWidget->count()) {
        for (int i = 0; i < m_Ui.listWidget->count(); ++i) {
          int check_state;
          in >> check_state;
          m_Ui.listWidget->item(i)->setCheckState(check_state ? Qt::Checked : Qt::Unchecked);
        }
      }
    }
    in >> feat2d;
    in >> feat3d;
    m_Ui.doubleSpinBox2DFeature->setValue(feat2d);
    m_Ui.m_DoubleSpinBox3DFeature->setValue(feat3d);
    // optional trailing fields; a case written before they existed keeps the defaults of the dialog
    {
      QString token;
      bool ok;
      in >> token;
      double tol = token.toDouble(&ok);
      if (ok) m_Ui.m_DoubleSpinBoxSwapSurfaceTolerance->setValue(tol);
      in >> token;
      double hyst = token.toDouble(&ok);
      if (ok) m_Ui.m_DoubleSpinBoxSwapSurfaceHysteresis->setValue(hyst);
    }
  }

  m_ELSManager.read();

  // Boundary layer settings
  buffer = GuiMainWindow::pointer()->getXmlSection("engrid/blayer/settings");
  if (!buffer.isEmpty()) {
    QTextStream in(&buffer, QIODevice::ReadOnly);
    QString first_token;
    in >> first_token;
    bool new_format = (first_token == "v2");

    int num_bcs;
    if (new_format) {
      in >> num_bcs;
    } else {
      num_bcs = first_token.toInt();
    }

    if (new_format) {
      // New format: each line is "bc_code state"
      QMap<int, int> bc_state_map;
      for (int i = 0; i < num_bcs; ++i) {
        int code, state;
        in >> code >> state;
        bc_state_map[code] = state;
      }
      for (int i = 0; i < m_Ui.m_ListWidgetPrismaticLayers->count(); ++i) {
        int bc = m_Ui.m_ListWidgetPrismaticLayers->item(i)->text().split(" ")[0].toInt();
        if (bc_state_map.contains(bc)) {
          m_Ui.m_ListWidgetPrismaticLayers->item(i)->setCheckState(bc_state_map[bc] ? Qt::Checked : Qt::Unchecked);
        }
      }
    } else {
      // Old format: states in order
      if (num_bcs == m_Ui.m_ListWidgetPrismaticLayers->count()) {
        for (int i = 0; i < m_Ui.m_ListWidgetPrismaticLayers->count(); ++i) {
          int check_state;
          in >> check_state;
          m_Ui.m_ListWidgetPrismaticLayers->item(i)->setCheckState(check_state ? Qt::Checked : Qt::Unchecked);
        }
      }
    }

    // the numbers of the classical marching layer which follow are kept in the section as they are (writeSettings)
  }

  // the shell layer and its division (engrid/shelllayer/settings; the dialogs' last stored values if the case has none)
  {
    ShellLayer::Parameters       p;
    DivideShellLayer::Parameters division;
    bool                         stop_after_layer = false;
    VolumeMesher::readShellSettings(p, division, &stop_after_layer);
    m_Ui.checkBoxStopAfterLayer->setChecked(stop_after_layer);
    m_Ui.lineEditVoxel->setText(QString::number(p.shell.voxel));
    m_Ui.checkBoxBand->setChecked(p.shell.bandLo > 0 || p.shell.bandHi > 0);
    m_Ui.lineEditBandLo->setText(QString::number(p.shell.bandLo > 0 ? p.shell.bandLo : 0.8));
    m_Ui.lineEditBandHi->setText(QString::number(p.shell.bandHi > 0 ? p.shell.bandHi : 1.2));
    m_Ui.spinBoxSmooth->setValue(p.shell.smooth);
    m_Ui.lineEditAdaptivity->setText(QString::number(p.shell.adaptivity));
    m_Ui.lineEditMaxSlope->setText(QString::number(p.shell.maxSlope));
    m_Ui.spinBoxMeshSmooth->setValue(p.shell.meshSmooth);
    m_Ui.lineEditMeshRelax->setText(QString::number(p.shell.meshRelax));
    m_Ui.checkBoxExactDistance->setChecked(p.shell.exactSnap);
    m_Ui.checkBoxShellPatch->setChecked(!p.shellName.isEmpty());
    m_Ui.lineEditShellName->setText(p.shellName.isEmpty() ? "layer_shell" : p.shellName);
    m_Ui.spinBoxTopSmooth->setValue(p.topSmooth);
    m_Ui.spinBoxTopRings->setValue(p.topRings);
    expertToFields(p);
    m_Ui.groupBoxExpert->setChecked(expertDiffers(p));   // shown open when a value is off its measured default
    m_Ui.lineEditY0->setText(QString::number(division.y0));
    m_Ui.lineEditS->setText(QString::number(division.s));
    m_Ui.spinBoxN->setValue(division.N);
    m_Ui.checkBoxDualSpacing->setChecked(division.dualSpacing);
    m_Ui.lineEditLastLayer->setText(QString::number(division.lastLayer));
    m_Ui.lineEditMaxHeight->setText(QString::number(division.maxHeight));
  }
  m_Ui.textEditLayerRules->setText(GuiMainWindow::pointer()->getXmlSection("engrid/shelllayer/rules"));
  updateLayerFieldStates();

  return(0);
}

int GuiCreateSurfaceMesh::writeSettings()
{
  // Surface settings — new format v2 with BC codes
  QString buffer = "";
  {
    QTextStream out(&buffer, QIODevice::WriteOnly);
    out << "v2\n";
    out << m_Ui.lineEditMaximalEdgeLength->text() << "\n";
    out << m_Ui.lineEditMinimalEdgeLength->text() << "\n";
    out << m_Ui.lineEditGrowthFactor->text() << "\n";
    out << m_Ui.doubleSpinBoxCurvature->value() << "\n";
    out << m_Ui.listWidget->count() << "\n";
    for (int i = 0; i < m_Ui.listWidget->count(); ++i) {
      int bc = m_Ui.listWidget->item(i)->text().split(" ")[0].toInt();
      int state = (m_Ui.listWidget->item(i)->checkState() == Qt::Checked) ? 1 : 0;
      out << bc << " " << state << "\n";
    }
    out << m_Ui.doubleSpinBox2DFeature->value() << "\n";
    out << m_Ui.m_DoubleSpinBox3DFeature->value() << "\n";
    out << m_Ui.m_DoubleSpinBoxSwapSurfaceTolerance->value() << "\n";
    out << m_Ui.m_DoubleSpinBoxSwapSurfaceHysteresis->value() << "\n";
  }
  GuiMainWindow::pointer()->setXmlSection("engrid/surface/settings", buffer);
  GuiMainWindow::pointer()->setFeatureAngle(m_Ui.lineEditFeatureAngle->text().toDouble());

  // Boundary layer settings — new format v2
  //
  // engrid/blayer/settings: the wall patches of the layer, followed by the numbers of the classical marching
  // layer. Those are no longer edited here (the batch driver's --layer classical still reads them): an existing
  // section keeps them, a new one gets the former dialog defaults.
  //
  {
    QString old = GuiMainWindow::pointer()->getXmlSection("engrid/blayer/settings").replace("\n", " ").simplified();
    QString rest;
    if (!old.isEmpty()) {
      QStringList tokens = old.split(" ");
      int skip = 0;
      if (tokens[0] == "v2") {
        int num_bcs = tokens.size() > 1 ? tokens[1].toInt() : 0;
        skip = 2 + 2*num_bcs;
      } else {
        skip = 1 + tokens[0].toInt();
      }
      if (skip < tokens.size()) {
        rest = QStringList(tokens.mid(skip)).join("\n");
      }
    }
    if (rest.isEmpty()) {
      rest = "20\n1.2\n0.001\n10\n10\n10\n0\n0.5\n2\n45\n0.3\n45\n1\n5\n3\n0\n0\n0\n60\n0.5\n2\n50\n20\n0.5";
    }
    buffer = "";
    QTextStream out(&buffer, QIODevice::WriteOnly);
    out << "v2\n";
    out << m_Ui.m_ListWidgetPrismaticLayers->count() << "\n";
    for (int i = 0; i < m_Ui.m_ListWidgetPrismaticLayers->count(); ++i) {
      int bc = m_Ui.m_ListWidgetPrismaticLayers->item(i)->text().split(" ")[0].toInt();
      int state = (m_Ui.m_ListWidgetPrismaticLayers->item(i)->checkState() == Qt::Checked) ? 1 : 0;
      out << bc << " " << state << "\n";
    }
    out << rest << "\n";
  }
  GuiMainWindow::pointer()->setXmlSection("engrid/blayer/settings", buffer);

  // the shell layer, its division and the stop flag, into the case
  {
    ShellLayer::Parameters p;
    // the thickness is the recipe's: the mesher writes the height field and sets offset 1 x layer_height
    p.shell.offset     = 1.0;
    p.shell.variable   = true;
    p.heightArray      = "layer_height";
    p.shell.voxel      = m_Ui.lineEditVoxel->text().toDouble();
    if (m_Ui.checkBoxBand->isChecked()) {
      p.shell.bandLo = m_Ui.lineEditBandLo->text().toDouble();
      p.shell.bandHi = m_Ui.lineEditBandHi->text().toDouble();
    }
    p.shell.smooth     = m_Ui.spinBoxSmooth->value();
    p.shell.adaptivity = m_Ui.lineEditAdaptivity->text().toDouble();
    p.shell.maxSlope   = m_Ui.lineEditMaxSlope->text().toDouble();
    p.shell.meshSmooth = m_Ui.spinBoxMeshSmooth->value();
    p.shell.meshRelax  = m_Ui.lineEditMeshRelax->text().toDouble();
    p.shell.exactSnap  = m_Ui.checkBoxExactDistance->isChecked();
    p.topSmooth        = m_Ui.spinBoxTopSmooth->value();
    p.topRings         = m_Ui.spinBoxTopRings->value();
    fieldsToExpert(p);
    p.shellName        = m_Ui.checkBoxShellPatch->isChecked() ? m_Ui.lineEditShellName->text().trimmed() : QString("");
    DivideShellLayer::Parameters division;
    division.y0         = m_Ui.lineEditY0->text().toDouble();
    division.s          = m_Ui.lineEditS->text().toDouble();
    division.N          = m_Ui.spinBoxN->value();
    division.dualSpacing = m_Ui.checkBoxDualSpacing->isChecked();
    division.lastLayer  = m_Ui.lineEditLastLayer->text().toDouble();
    division.maxHeight  = m_Ui.lineEditMaxHeight->text().toDouble();
    VolumeMesher::writeShellSettings(p, division, m_Ui.checkBoxStopAfterLayer->isChecked());
  }
  // the layer rules: the spacing per patch (LayerRules, evaluated by the mesher on the wall nodes); stored as typed,
  // then checked so that a typo is reported here and not by the mesher
  GuiMainWindow::pointer()->setXmlSection("engrid/shelllayer/rules", m_Ui.textEditLayerRules->toPlainText());
  {
    QList<LayerRules::Rule> rules;
    QString error;
    if (!LayerRules::parse(m_Ui.textEditLayerRules->toPlainText(), LayerRules::boundaryNames(), rules, error)) {
      EG_ERR_RETURN("layer rules: " + error);
    }
  }

  m_ELSManager.write();

  GuiMainWindow::pointer()->setXmlSection("engrid/surface/rules", m_Ui.textEdit->toPlainText());

  return(0);
}

///////////////////////////////////////////

void GuiCreateSurfaceMesh::expertDefaults()
{
  expertToFields(ShellLayer::Parameters());
}

void GuiCreateSurfaceMesh::expertToFields(const ShellLayer::Parameters &p)
{
  m_Ui.spinBoxTopPasses->setValue(p.topPasses);
  m_Ui.lineEditTopPyramid->setText(QString::number(p.topPyramidMin));
  m_Ui.lineEditTopMinAngle->setText(QString::number(p.topMinAngle));
  m_Ui.lineEditTopKnifeAngle->setText(QString::number(p.topKnifeAngle));
  m_Ui.spinBoxVectorRelax->setValue(p.vectorRelax);
  m_Ui.lineEditVectorMargin->setText(QString::number(p.vectorMargin));
  m_Ui.lineEditVectorKnifeAngle->setText(QString::number(p.vectorKnifeAngle));
  m_Ui.lineEditSplitMargin->setText(QString::number(p.splitMargin));
  m_Ui.lineEditRayLimit->setText(QString::number(p.rayLimit));
  m_Ui.lineEditGapFraction->setText(QString::number(p.gapFraction));
  m_Ui.lineEditGapAngle->setText(QString::number(p.gapMeetingAngle));
  m_Ui.lineEditAreaRatio->setText(QString::number(p.maxAreaRatio));
  m_Ui.lineEditAngle->setText(QString::number(p.maxAngle));
  m_Ui.lineEditHeightRatio->setText(QString::number(p.minHeightRatio));
  m_Ui.checkBoxKeep->setChecked(p.keepFailed);
}

void GuiCreateSurfaceMesh::fieldsToExpert(ShellLayer::Parameters &p) const
{
  p.topPasses        = m_Ui.spinBoxTopPasses->value();
  p.topPyramidMin    = m_Ui.lineEditTopPyramid->text().toDouble();
  p.topMinAngle      = m_Ui.lineEditTopMinAngle->text().toDouble();
  p.topKnifeAngle    = m_Ui.lineEditTopKnifeAngle->text().toDouble();
  p.vectorRelax      = m_Ui.spinBoxVectorRelax->value();
  p.vectorMargin     = m_Ui.lineEditVectorMargin->text().toDouble();
  p.vectorKnifeAngle = m_Ui.lineEditVectorKnifeAngle->text().toDouble();
  p.splitMargin      = m_Ui.lineEditSplitMargin->text().toDouble();
  p.rayLimit         = m_Ui.lineEditRayLimit->text().toDouble();
  p.gapFraction      = m_Ui.lineEditGapFraction->text().toDouble();
  p.gapMeetingAngle  = m_Ui.lineEditGapAngle->text().toDouble();
  p.maxAreaRatio     = m_Ui.lineEditAreaRatio->text().toDouble();
  p.maxAngle         = m_Ui.lineEditAngle->text().toDouble();
  p.minHeightRatio   = m_Ui.lineEditHeightRatio->text().toDouble();
  p.keepFailed       = m_Ui.checkBoxKeep->isChecked();
}

bool GuiCreateSurfaceMesh::expertDiffers(const ShellLayer::Parameters &p)
{
  ShellLayer::Parameters d;
  return p.topPasses != d.topPasses || p.topPyramidMin != d.topPyramidMin || p.topMinAngle != d.topMinAngle
      || p.topKnifeAngle != d.topKnifeAngle || p.vectorRelax != d.vectorRelax || p.vectorMargin != d.vectorMargin
      || p.vectorKnifeAngle != d.vectorKnifeAngle || p.splitMargin != d.splitMargin || p.rayLimit != d.rayLimit
      || p.gapFraction != d.gapFraction || p.gapMeetingAngle != d.gapMeetingAngle || p.maxAreaRatio != d.maxAreaRatio
      || p.maxAngle != d.maxAngle || p.minHeightRatio != d.minHeightRatio || p.keepFailed != d.keepFailed;
}

void GuiCreateSurfaceMesh::updateLayerFieldStates()
{
  m_Ui.labelFor_lineEditY0->setText(m_Ui.checkBoxDualSpacing->isChecked() ? "y0 (wall cell of the dual)" : "y0 (first layer)");
  m_Ui.lineEditBandLo->setEnabled(m_Ui.checkBoxBand->isChecked());
  m_Ui.lineEditBandHi->setEnabled(m_Ui.checkBoxBand->isChecked());
  m_Ui.lineEditShellName->setEnabled(m_Ui.checkBoxShellPatch->isChecked());
  m_Ui.widgetExpert->setVisible(m_Ui.groupBoxExpert->isChecked());   // the expert settings of the layer are shown only when their box is ticked
}

void GuiCreateSurfaceMesh::SelectAll_BC()
{
  for (int i = 0; i < m_Ui.listWidget->count(); ++i) {
    m_Ui.listWidget->item(i)->setCheckState(Qt::Checked);
  }
}

void GuiCreateSurfaceMesh::ClearAll_BC()
{
  for (int i = 0; i < m_Ui.listWidget->count(); ++i) {
    m_Ui.listWidget->item(i)->setCheckState(Qt::Unchecked);
  }
}

void GuiCreateSurfaceMesh::SelectAll_BLayer()
{
  for (int i = 0; i < m_Ui.m_ListWidgetPrismaticLayers->count(); ++i) {
    m_Ui.m_ListWidgetPrismaticLayers->item(i)->setCheckState(Qt::Checked);
  }
}

void GuiCreateSurfaceMesh::ClearAll_BLayer()
{
  for (int i = 0; i < m_Ui.m_ListWidgetPrismaticLayers->count(); ++i) {
    m_Ui.m_ListWidgetPrismaticLayers->item(i)->setCheckState(Qt::Unchecked);
  }
}

void GuiCreateSurfaceMesh::setTextFromTable()
{
  // no trimming: the rules section is stored exactly as the user typed it
  m_Ui.textEdit->setText(GuiMainWindow::pointer()->getXmlSection("engrid/surface/rules"));
  return;

  QString text = "";
  QSet<QString> values;
  for (int i = 0; i < m_NumRows; ++i) {
    values.insert(m_Table[i][m_NumCols-1]);
  }
  foreach (QString value, values) {
    int Ni = 0;
    for (int i = 0; i < m_NumRows; ++i) {
      if (m_Table[i][m_NumCols-1] == value) {
        ++Ni;
      }
    }
    int ni = 0;
    for (int i = 0; i < m_NumRows; ++i) {
      if (m_Table[i][m_NumCols-1] == value) {
        int Nj = 0;
        for (int j = 0; j < m_NumCols-3; ++j) {
          if (m_Table[i][j] == "2") {
            ++Nj;
          }
        }
        int nj = 0;
        for (int j = 0; j < m_NumCols-3; ++j) {
          if (m_Table[i][j] == "2") {
            QString bc = m_Ui.listWidget->item(j)->text().split(":")[1].trimmed();
            text += bc;
            ++nj;
            if (nj < Nj) {
              text += " <AND> ";
            }
          }
        }
        ++ni;
        if (ni < Ni) {
          text += " <OR>\n";
        }
      }
    }
    text += " = " + value + ";\n\n";
  }
  m_Ui.textEdit->setText(text);
}

void GuiCreateSurfaceMesh::getTableFromText()
{
  // the table is the dialog's derived form of the rules, kept for cases without a rules text; the mesher reads the
  // rules themselves (SurfaceOperation::readVMD), with the same parser
  QMap<QString, int> name2bc;
  QMap<int, int>     col_of_bc;
  for (int i = 0; i < m_Ui.listWidget->count(); ++i) {
    QStringList item = m_Ui.listWidget->item(i)->text().split(":");   // "CODE : NAME" (Operation::populateBoundaryCodes)
    int bc = item[0].trimmed().toInt();
    name2bc[item[1].trimmed()] = bc;
    col_of_bc[bc] = i;
  }
  m_NumCols = m_Ui.listWidget->count() + 3;
  QVector<VertexMeshDensity> rows;
  QString error;
  if (!VertexMeshDensity::parseRules(m_Ui.textEdit->toPlainText(), name2bc, rows, error)) {
    EG_ERR_RETURN("surface mesh rules: " + error);
  }
  m_Table.clear();
  foreach (const VertexMeshDensity &row, rows) {
    m_Table.append(QVector<QString>(m_NumCols, "1"));
    int r = m_Table.count() - 1;
    for (QMap<int,int>::const_iterator it = row.BCmap.constBegin(); it != row.BCmap.constEnd(); ++it) {
      m_Table[r][col_of_bc[it.key()]] = QString::number(it.value());
    }
    m_Table[r][m_NumCols - 3] = row.feature ? "feature" : "any";
    m_Table[r][m_NumCols - 2] = "";
    m_Table[r][m_NumCols - 1] = QString::number(row.density);
  }
  m_NumRows = m_Table.size();
}

void GuiCreateSurfaceMesh::operate()
{
  writeSettings();
  getTableFromText();
  QString buffer = "";
  {
    QTextStream out(&buffer, QIODevice::WriteOnly);
    out << "\n";
    out << m_NumRows << " " << m_NumCols << "\n";
    for (int row = 0; row < m_NumRows; ++row) {
      for (int column = 0; column < m_NumCols; ++column) {
        QString str = m_Table[row][column];
        if (str.isEmpty()) {
          str = "{{{empty}}}";
        }
        out << row << " " << column << " " << str << "\n";
      }
    }
  }
  GuiMainWindow::pointer()->setXmlSection("engrid/surface/table", buffer);
}
