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
#include "vertexmeshdensity.h"
#include "egvtkobject.h"
#include <iostream>
using namespace std;

VertexMeshDensity::VertexMeshDensity()
{
  type = EG_SIMPLE_VERTEX;
  feature = false;
  density = 0;
  CurrentNode = 0;
}

//this=user defined
//VMD=VMD of current node
//This operator is NOT SYMMETRICAL. But it can be used with indexOf.
bool VertexMeshDensity::operator==(const VertexMeshDensity & VMD) const
{
  if(this->nodeset.size()>0) //node ID mode
  {
    if(this->nodeset.contains(VMD.CurrentNode) ) return(true);//node ID given, we're done
    else return(false);
  }
  else //node properties mode
  {
    if(this->type!=VMD.type && this->type!=-1) return(false);
    if(this->feature && !VMD.feature) return(false);
    
    QMapIterator<int, int> i(this->BCmap);
    while (i.hasNext()) {
      i.next();
      int index=i.key();
      if((this->BCmap)[index]!=VMD.BCmap[index] && (this->BCmap)[index]!=1) return(false);
    }
    
    return(true);
  }
}

int VertexMeshDensity::findSmallestVMD( QVector <VertexMeshDensity> vector)
{
  int ret = -1;
  double Lmin = 0;
  bool first = true;
  for(int i=0;i<vector.size();i++){
    if(vector[i]==*this) {
      if(first) {
        ret = i;
        Lmin = vector[i].density;
        first = false;
      }
      else if(vector[i].density < Lmin) {
        ret = i;
        Lmin = vector[i].density;
      }
    }
  }
  return(ret);
}

//converts string to nodeset
void VertexMeshDensity::setNodes(QString str)
{
  nodeset.clear();//empty by default
//   cout<<"str.size="<<str.size()<<endl;
  if(str.size()>0)
  {
    QStringList L = str.split(",");
    foreach(QString elt,L) nodeset.insert(elt.toInt());
  }
}

bool VertexMeshDensity::parseRules(const QString &text, const QMap<QString,int> &name2bc, QVector<VertexMeshDensity> &rows, QString &error)
{
  rows.clear();
  error = "";
  QStringList rules = text.split(";", Qt::SkipEmptyParts);
  foreach (QString rule, rules) {
    rule = rule.trimmed();
    if (rule.isEmpty()) {
      continue;
    }
    QStringList sides = rule.split("=");
    if (sides.size() != 2) {
      error = "the rule \"" + rule + "\" needs exactly one '='";
      return false;
    }
    bool ok;
    double length = sides[1].trimmed().toDouble(&ok);
    if (!ok || length <= 0) {
      error = "the edge length of the rule \"" + rule + "\" is not a positive number";
      return false;
    }
    QString lhs = sides[0].trimmed();
    bool feature = false;
    if (lhs.startsWith(featureToken())) {
      feature = true;
      lhs = lhs.mid(featureToken().length()).trimmed();
    }
    if (lhs.contains(featureToken())) {
      error = featureToken() + " stands once, in front of the rule \"" + rule + "\", and covers all its parts "
              "(the feature nodes of one patch together with every node of another take two rules)";
      return false;
    }
    foreach (QString part, lhs.split("<OR>")) {
      part = part.trimmed();
      VertexMeshDensity row;
      row.type    = -1;   // any node type
      row.density = length;
      row.feature = feature;
      // NAME [<AND> NAME ...] [<NOT> NAME ...]: the required patches first, then one patch after every <NOT>
      QStringList segments = part.split(notToken());
      QString required = segments[0].trimmed();
      if (required.endsWith("*")) {
        //
        // A prefix rule, "fins-c1* = 0.075": one row per boundary name starting with the prefix. It is what a rule
        // written for an object survives by when the object is split into patches later (the components of a thin
        // object, a split at the feature edges). It stands alone in its part: no <AND>, no <NOT>.
        //
        if (segments.size() > 1 || required.contains("<AND>")) {
          error = "the prefix rule \"" + required + "\" cannot be combined with " + notToken() + " or <AND> in the rule \"" + rule + "\"";
          return false;
        }
        QString prefix = required.left(required.length() - 1).trimmed();
        int num_matches = 0;
        foreach (QString name, name2bc.keys()) {
          if (name.startsWith(prefix)) {
            VertexMeshDensity match = row;
            match.BCmap[name2bc[name]] = 2;
            rows.append(match);
            ++num_matches;
          }
        }
        if (num_matches == 0) {
          error = "no boundary name starts with \"" + prefix + "\" in the rule \"" + rule + "\"";
          return false;
        }
        continue;
      }
      if (!required.isEmpty()) {
        foreach (QString name, required.split("<AND>")) {
          name = name.trimmed();
          if (!name2bc.contains(name)) {
            error = "unknown boundary name \"" + name + "\" in the rule \"" + rule + "\"";
            return false;
          }
          row.BCmap[name2bc[name]] = 2;   // required
        }
      }
      for (int i = 1; i < segments.size(); ++i) {
        QString name = segments[i].trimmed();
        if (name.isEmpty() || name.contains("<AND>")) {
          error = "one patch name follows every " + notToken() + " in the rule \"" + rule + "\"";
          return false;
        }
        if (!name2bc.contains(name)) {
          error = "unknown boundary name \"" + name + "\" in the rule \"" + rule + "\"";
          return false;
        }
        if (row.BCmap.value(name2bc[name], 1) == 2) {
          error = "\"" + name + "\" is required and forbidden in one part of the rule \"" + rule + "\"";
          return false;
        }
        row.BCmap[name2bc[name]] = 0;   // forbidden
      }
      if (row.BCmap.isEmpty() && !row.feature) {
        error = "a part of the rule \"" + rule + "\" names no patch";
        return false;
      }
      rows.append(row);
    }
  }
  return true;
}

ostream& operator<<(ostream &out, VertexMeshDensity A)
{
  out<<" BCmap="<<A.BCmap;
  out<<" type="<<(int)A.type;
  out<<" feature="<<A.feature;
  out<<" nodeset="<<A.nodeset;
  out<<" density="<<A.density;
  return(out);
}

ostream& operator<<(ostream &out, QVector<VertexMeshDensity> VMDvector)
{
  int N=VMDvector.size();
  out<<"Size="<<N;
  if(N>0) out<<endl;
  for(int i=0;i<N;i++)
  {
    out<<VMDvector[i];
    if(i!=N-1) out<<endl;
  }
  return(out);
}
