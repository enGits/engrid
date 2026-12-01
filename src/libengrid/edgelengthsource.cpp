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
#include "edgelengthsource.h"
#include "geometrytools.h"

#include <cmath>
#include <vector>

#include <vtkPoints.h>
#include <vtkCellArray.h>

vtkSmartPointer<vtkPolyData> EdgeLengthSource::frustum(vec3_t x1, vec3_t x2, double r1, double r2, int n)
{
  vec3_t axis = x2 - x1;
  if (axis.abs() < 1e-30) {
    return vtkSmartPointer<vtkPolyData>();
  }
  axis.normalise();
  vec3_t u = GeometryTools::orthogonalVector(axis);
  u.normalise();
  vec3_t v = axis.cross(u);
  vtkSmartPointer<vtkPoints>    points = vtkSmartPointer<vtkPoints>::New();
  vtkSmartPointer<vtkCellArray> polys  = vtkSmartPointer<vtkCellArray>::New();
  for (int i = 0; i < n; ++i) {
    double phi = 2*M_PI*i/n;
    vec3_t d = cos(phi)*u + sin(phi)*v;
    vec3_t p1 = x1 + r1*d;
    vec3_t p2 = x2 + r2*d;
    points->InsertNextPoint(p1.data());   // 2*i
    points->InsertNextPoint(p2.data());   // 2*i + 1
  }
  for (int i = 0; i < n; ++i) {
    int j = (i + 1) % n;
    vtkIdType quad[4] = { 2*i, 2*j, 2*j + 1, 2*i + 1 };
    polys->InsertNextCell(4, quad);
  }
  std::vector<vtkIdType> cap1(n), cap2(n);
  for (int i = 0; i < n; ++i) {
    cap1[i] = 2*(n - 1 - i);   // the first cap faces -axis
    cap2[i] = 2*i + 1;
  }
  polys->InsertNextCell(n, cap1.data());
  polys->InsertNextCell(n, cap2.data());
  vtkSmartPointer<vtkPolyData> surface = vtkSmartPointer<vtkPolyData>::New();
  surface->SetPoints(points);
  surface->SetPolys(polys);
  return surface;
}
