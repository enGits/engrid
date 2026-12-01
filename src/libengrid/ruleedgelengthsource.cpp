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
#include "ruleedgelengthsource.h"
#include "guimainwindow.h"
#include "featuretree.h"
#include "vertexmeshdensity.h"

RuleEdgeLengthSource::RuleEdgeLengthSource(QString rule, vtkUnstructuredGrid *grid, const QVector<bool> *feature_nodes)
{
  readGrowthFactor();
  QVector<int> bcs;
  GuiMainWindow::pointer()->getAllBoundaryCodes(bcs);
  // names of defined boundaries that are currently not in the grid (e.g. walls replaced by the
  // layer interface during the volume fill) stay valid in a rule and simply select no nodes
  foreach (int bc, GuiMainWindow::pointer()->getDefinedBoundaryCodes()) {
    if (!bcs.contains(bc)) {
      bcs.append(bc);
    }
  }
  QMap<QString, int> name2bc;
  foreach (int bc, bcs) {
    name2bc[GuiMainWindow::pointer()->getBC(bc).getName()] = bc;
  }
  QVector<VertexMeshDensity> rows;
  QString error;
  if (!VertexMeshDensity::parseRules(rule.trimmed(), name2bc, rows, error)) {
    EG_ERR_RETURN("surface mesh rules: " + error);
  }
  m_EdgeLength = EG_LARGE_REAL;   // one rule, one length: the rows share it
  bool need_feature = false;
  foreach (const VertexMeshDensity &row, rows) {
    m_EdgeLength = row.density;
    if (row.feature) {
      need_feature = true;
    }
  }
  FeatureTree *tree = NULL;
  if (need_feature && !feature_nodes) {
    tree = GuiMainWindow::pointer()->getFeatureTree();
  }
  MeshPartition part(grid, true);
  for (vtkIdType id_node = 0; id_node < grid->GetNumberOfPoints(); ++id_node) {
    bool on_feature = false;
    if (feature_nodes) {
      on_feature = (*feature_nodes)[id_node];
    } else if (tree) {
      on_feature = tree->entityType(FeatureTree::nodeEntity(grid, id_node)) != FeatureTree::NoEntity;
    }
    bool use_node = false;
    foreach (const VertexMeshDensity &row, rows) {
      if (row.feature && !on_feature) {
        continue;
      }
      bool found = true;
      for (QMap<int,int>::const_iterator it = row.BCmap.constBegin(); it != row.BCmap.constEnd(); ++it) {
        bool present = false;
        for (int i = 0; i < part.n2bcGSize(id_node); ++i) {
          if (part.n2bcG(id_node, i) == it.key()) {
            present = true;
            break;
          }
        }
        if ((it.value() == 2 && !present) || (it.value() == 0 && present)) {   // 2 required, 0 forbidden, 1 any
          found = false;
          break;
        }
      }
      if (found) {
        use_node = true;
        break;
      }
    }
    if (use_node) {
      vec3_t x;
      grid->GetPoint(id_node, x.data());
      m_Points.append(x);
    }
  }
  m_PointFinder.setPoints(m_Points);
}

void RuleEdgeLengthSource::readGrowthFactor()
{
  QString buffer = GuiMainWindow::pointer()->getXmlSection("engrid/surface/settings");
  if(!buffer.isEmpty()) {
    QTextStream in(&buffer, QIODevice::ReadOnly);
    // settings format v2 (2026) has a leading "v2" token in front of: max. edge length, min. edge length, growth factor
    QString str;
    in >> str;
    if (str == "v2") {
      in >> str;
    }
    in >> str;
    in >> str;
    m_GrowthFactor = str.toDouble();
    if (m_GrowthFactor <= 1.0) {
      EG_ERR_RETURN("surface rules: the growth factor of the surface settings must be larger than one");
    }
  } else {
    m_GrowthFactor = 2.0;
  }
}

double RuleEdgeLengthSource::edgeLength(vec3_t x)
{
  QVector<int> close_points;
  m_PointFinder.getClosePoints(x, close_points);
  if (close_points.size() == 0) {
    return EG_LARGE_REAL;
  }
  double d = EG_LARGE_REAL;
  foreach (int i, close_points) {
    vec3_t xp = m_Points[i];
    d = min(d, (x - xp).abs());
  }
  double n = logarithm(m_GrowthFactor, 1.0 - (1.0 - m_GrowthFactor)*d/m_EdgeLength) - 1.0;
  return m_EdgeLength*pow(m_GrowthFactor, n);
}

