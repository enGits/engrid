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
#ifndef error_H
#define error_H

class Error;

#include <QString>

class Error 
{
  
public: // types

  enum error_t { ExitProgram, ExitOperation, CancelOperation };
  
public: // methods
  
  Error();
  void setType(error_t a_type);
  void setText(QString a_text);
  void display();
  QString getText() const { return text; }

  /// batch mode: display() rethrows instead of opening a message box
  static void setBatchMode(bool on);
  static bool batchMode();
  
private: // attributes

  static bool s_BatchMode;
    
  error_t type;
  QString text;
  
};

#endif
