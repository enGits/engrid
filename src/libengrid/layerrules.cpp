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
#include "layerrules.h"
#include "guimainwindow.h"

#include <QRegularExpression>
#include <QStringList>

#include <algorithm>

QMap<QString,int> LayerRules::boundaryNames()
{
  QVector<int> bcs;
  GuiMainWindow::pointer()->getAllBoundaryCodes(bcs);
  // a defined name not in the grid at the moment (a wall replaced by the layer top during the fill) stays valid
  foreach (int bc, GuiMainWindow::pointer()->getDefinedBoundaryCodes()) {
    if (!bcs.contains(bc)) bcs.append(bc);
  }
  QMap<QString,int> name2bc;
  foreach (int bc, bcs) name2bc[GuiMainWindow::pointer()->getBC(bc).getName()] = bc;
  return name2bc;
}

bool LayerRules::parse(const QString &text, const QMap<QString,int> &name2bc, QList<Rule> &rules, QString &error)
{
  rules.clear();
  error = "";
  const QString settings = "y0, s, n, last_layer, max_height";
  foreach (QString rule_txt, text.split(";", Qt::SkipEmptyParts)) {
    rule_txt = rule_txt.trimmed();
    if (rule_txt.isEmpty()) continue;
    const QString in_rule = " in the rule \"" + rule_txt + "\"";
    QStringList sides = rule_txt.split("=");
    if (sides.size() != 2) {
      error = "the rule \"" + rule_txt + "\" needs exactly one '=' (" + grammar() + ")";
      return false;
    }
    Rule r;
    r.text = rule_txt;
    foreach (QString part, sides[0].split("<OR>")) {
      part = part.trimmed();
      if (part.contains("<FEATURE>")) {
        error = "<FEATURE> is a token of the surface rules; a layer rule names the patches the layer grows from" + in_rule;
        return false;
      }
      if (part.isEmpty()) {
        error = "a part" + in_rule + " names no patch";
        return false;
      }
      QList<int> group;
      foreach (QString name, part.split("<AND>")) {
        name = name.trimmed();
        if (!name2bc.contains(name)) {
          error = "unknown boundary name \"" + name + "\"" + in_rule;
          return false;
        }
        group.append(name2bc[name]);
      }
      r.groups.append(group);
    }
    // the settings: "KEY VALUE" pairs separated by commas or blanks; a single bare number is y0
    QStringList tokens = sides[1].split(QRegularExpression("[\\s,]+"), Qt::SkipEmptyParts);
    if (tokens.isEmpty()) {
      error = "the rule \"" + rule_txt + "\" sets nothing (" + settings + ")";
      return false;
    }
    for (int i = 0; i < tokens.size(); ++i) {
      QString key = tokens[i].toLower();
      bool is_number = false;
      double value = tokens[i].toDouble(&is_number);
      if (is_number) {
        if (i != 0 || tokens.size() != 1) {
          error = "the value \"" + tokens[i] + "\"" + in_rule + " belongs to no setting (" + settings + "; a number alone is y0)";
          return false;
        }
        key = "y0";
      } else {
        if (key == "n") key = "n";
        if (key != "y0" && key != "s" && key != "n" && key != "last_layer" && key != "max_height") {
          error = "unknown setting \"" + tokens[i] + "\"" + in_rule + " (" + settings + ")";
          return false;
        }
        if (i + 1 >= tokens.size()) {
          error = "the setting " + key + in_rule + " has no value";
          return false;
        }
        bool ok = false;
        value = tokens[++i].toDouble(&ok);
        if (!ok) {
          error = "the value \"" + tokens[i] + "\" of " + key + in_rule + " is not a number";
          return false;
        }
      }
      bool &has = (key == "y0") ? r.hasY0 : (key == "s") ? r.hasS : (key == "n") ? r.hasN : (key == "last_layer") ? r.hasLastLayer : r.hasMaxHeight;
      if (has) {
        error = key + " is set twice" + in_rule;
        return false;
      }
      has = true;
      if (key == "y0") {
        if (value <= 0) { error = "y0" + in_rule + " must be positive"; return false; }
        r.y0 = value;
      } else if (key == "s") {
        if (value < 1) { error = "s" + in_rule + " must be at least 1"; return false; }
        r.s = value;
      } else if (key == "n") {
        if (value != int(value) || (value != 0 && value < 2)) { error = "n" + in_rule + " must be 0 (as many layers as the column takes) or a whole number of at least 2 (nodes per column)"; return false; }
        r.n = int(value);
      } else if (key == "last_layer") {
        if (value <= 0) { error = "last_layer" + in_rule + " must be positive"; return false; }
        r.lastLayer = value;
      } else {
        if (value < 0) { error = "max_height" + in_rule + " must be 0 (no ceiling) or positive"; return false; }
        r.maxHeight = value;
      }
    }
    rules.append(r);
  }
  return true;
}

bool LayerRules::matches(const Rule &rule, const QSet<int> &node_bcs)
{
  foreach (const QList<int> &group, rule.groups) {
    bool all = true;
    foreach (int bc, group) {
      if (!node_bcs.contains(bc)) { all = false; break; }
    }
    if (all) return true;
  }
  return false;
}

void LayerRules::apply(const QList<Rule> &rules, const QSet<int> &node_bcs, DivideShellLayer::Parameters &p, QVector<int> *matched)
{
  bool first_y0 = true, first_s = true, first_n = true, first_last = true, first_max = true;
  for (int i = 0; i < rules.size(); ++i) {
    const Rule &r = rules[i];
    if (!matches(r, node_bcs)) continue;
    if (matched) ++(*matched)[i];
    if (r.hasY0)        { p.y0        = first_y0   ? r.y0        : std::min(p.y0, r.y0);               first_y0   = false; }
    if (r.hasS)         { p.s         = first_s    ? r.s         : std::min(p.s, r.s);                 first_s    = false; }
    if (r.hasN)         { p.N         = first_n    ? r.n         : std::max(p.N, r.n);                 first_n    = false; }
    if (r.hasLastLayer) { p.lastLayer = first_last ? r.lastLayer : std::min(p.lastLayer, r.lastLayer); first_last = false; }
    if (r.hasMaxHeight) { p.maxHeight = first_max  ? r.maxHeight : std::min(p.maxHeight, r.maxHeight); first_max  = false; }
  }
}
