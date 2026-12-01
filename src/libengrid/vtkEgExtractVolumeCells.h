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
#ifndef __vtkEgExtractVolumeCells_h
#define __vtkEgExtractVolumeCells_h

class vtkEgExtractVolumeCells;

#include "vtkEgGridFilter.h"

#include <vector>

class vtkEgExtractVolumeCells : public vtkEgGridFilter
{
  
protected: // attributes
  
  bool    m_Clip;
  bool    m_ExtrTetras;
  bool    m_ExtrHexes;
  bool    m_ExtrWedges;
  bool    m_ExtrPyramids;
  bool    m_ExtrPolys;
  vec3_t  m_X;
  vec3_t  m_N;

  // the clip test cached per cell: the smallest projection of the cell's points onto the normal, valid for the
  // grid state (MTime, cell count) and the normal it was computed for; a tick of the clip slider is then one
  // comparison per cell instead of a point gather
  std::vector<double> m_ProjMin;
  vtkMTimeType        m_ProjMTime;
  vtkIdType           m_ProjNumCells;
  vec3_t              m_ProjN;

public: // methods

  static vtkEgExtractVolumeCells* New();
  void SetX(vec3_t x);
  void Setx(double x);
  void Sety(double y);
  void Setz(double z);
  void SetN(vec3_t n);
  void Setnx(double nx);
  void Setny(double ny);
  void Setnz(double nz);
  void SetClippingOn();
  void SetClippingOff();
  void SetAllOn();
  void SetAllOff();
  void SetTetrasOn();
  void SetTetrasOff();
  void SetPyramidsOn();
  void SetPyramidsOff();
  void SetWedgesOn();
  void SetWedgesOff();
  void SetHexesOn();
  void SetHexesOff();
  void SetPolysOn();
  void SetPolysOff();

protected: // methods
  
  vtkEgExtractVolumeCells();
  ~vtkEgExtractVolumeCells() {}
  virtual void ExecuteEg();
  
private: // methods
  
  vtkEgExtractVolumeCells (const vtkEgExtractVolumeCells&);
  void operator= (const vtkEgExtractVolumeCells&);
  
};

#endif
