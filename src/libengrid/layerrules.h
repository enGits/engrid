// +---------------------------------------------------------------------+
// +                                                                     +
// + This file is part of enGrid.                                        +
// +                                                                     +
// + Copyright 2008-2014 enGits GmbH                                     +
// +                                                                     +
// + enGrid is free software: you can redistribute it and/or modify      +
// + it under the terms of the GNU General Public License as published by+
// + the Free Software Foundation, either version 3 of the License, or   +
// + (at your option) any later version.                                 +
// +                                                                     +
// + enGrid is distributed in the hope that it will be useful,           +
// + but WITHOUT ANY WARRANTY; without even the implied warranty of      +
// + MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the       +
// + GNU General Public License for more details.                         +
// +                                                                     +
// + You should have received a copy of the GNU General Public License   +
// + along with enGrid. If not, see <http://www.gnu.org/licenses/>.      +
// +                                                                     +
// +---------------------------------------------------------------------+
#ifndef LAYERRULES_H
#define LAYERRULES_H

#include "divideshelllayer.h"

#include <QList>
#include <QMap>
#include <QSet>
#include <QString>
#include <QVector>

/**
 * The rules of the boundary layer tab: the spacing per patch, with the grammar of the surface mesher's rules.
 *
 *   NAME [<AND> NAME ..] [<OR> ..] = SETTING [, SETTING ..];
 *   SETTING: y0 VALUE | s VALUE | n VALUE | last_layer VALUE | max_height VALUE   (a bare VALUE alone is y0 VALUE)
 *
 * A wall node matches a rule when its patches contain every name of one <AND> group. Where matching rules set the
 * same setting, the finest value wins: the smallest y0, s, last_layer and max_height, the largest n. A setting no
 * matching rule sets is the tab's field. The mesher evaluates the rules on the wall nodes (VolumeMesher::layerFields)
 * and writes the point fields layer_y0, layer_s and layer_n the division reads per column; the layer height per
 * node follows from them (last_layer, max_height).
 */
class LayerRules
{

public: // data types

  struct Rule
  {
    QList<QList<int> > groups;        ///< the <OR> parts, each the boundary codes of one <AND> group
    QString            text;          ///< the rule as typed
    bool   hasY0 = false, hasS = false, hasN = false, hasLastLayer = false, hasMaxHeight = false;
    double y0 = 0, s = 0, lastLayer = 0, maxHeight = 0;
    int    n = 0;
  };

public: // methods

  /// the names of the case's boundary codes (the grid's and the defined ones), for the rules
  static QMap<QString,int> boundaryNames();

  /// the text of the rules section parsed; false with a message on an error (an unknown name or setting, a value out of range)
  static bool parse(const QString &text, const QMap<QString,int> &name2bc, QList<Rule> &rules, QString &error);

  /// true if a node with these boundary codes matches the rule
  static bool matches(const Rule &rule, const QSet<int> &node_bcs);

  /// the settings of a node: p with every setting of the matching rules applied (the finest value); matched[r] counts the node for every rule it matches
  static void apply(const QList<Rule> &rules, const QSet<int> &node_bcs, DivideShellLayer::Parameters &p, QVector<int> *matched = NULL);

  /// the grammar in one line, for messages and tooltips
  static QString grammar() { return "NAME [<AND> NAME ..] [<OR> ..] = y0 VALUE [, s VALUE] [, n VALUE] [, last_layer VALUE] [, max_height VALUE];"; }

};

#endif
