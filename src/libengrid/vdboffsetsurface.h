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
#ifndef VDBOFFSETSURFACE_H
#define VDBOFFSETSURFACE_H

#include "egvtkobject.h"

#include <vtkPolyData.h>
#include <vtkDataArray.h>
#include <vtkSmartPointer.h>

#include <vector>

/**
 * @brief Offset surface of a closed triangulated surface from its signed distance function (OpenVDB level set).
 *
 * The surface is voxelised into a narrow-band level set, moved outward (or inward) by the requested distance --
 * a constant, or a field given per node of the input surface (a variable offset is a front propagation: every
 * voxel moves by the offset of its nearest surface point, in CFL steps with renormalisation) -- optionally
 * smoothed by mean-curvature flow, and clamped voxel by voxel between two further offsets, the band, so that it
 * can neither collapse onto the wall nor balloon away from it. The zero level set is then triangulated.
 *
 * The class knows nothing about the grid it is used from: it takes a vtkPolyData of triangles and returns one.
 * Callers add the result to the grid as a patch, use it as the top of a prism region or as a far-field surface.
 * Without OpenVDB in the build, available() is false and run() throws.
 */
class VdbOffsetSurface : public EgVtkObject
{

public: // data types

  struct Parameters
  {
    double offset       = 0.0;    ///< the offset; positive = outside the closed surface, negative = inside; with a height field the factor of it
    bool   variable     = false;  ///< the offset is offset * height(node) with the height field given per node
    double voxel        = 0.0;    ///< voxel size of the level set; 0 = a quarter of the smallest offset
    double bandLo       = 0.0;    ///< lower bound of the result as a factor of the offset (0 = none)
    double bandHi       = 0.0;    ///< upper bound of the result as a factor of the offset (0 = none)
    int    smooth       = 0;      ///< mean-curvature smoothing iterations of the offset level set
    double adaptivity   = 0.0;    ///< adaptivity of the triangulation (0 = uniform, up to 1)
    double maxSlope     = 0.5;    ///< largest growth of the offset per unit surface distance a variable offset may have (< 1)
    int    minComponent = 100;    ///< connected components with fewer triangles are dropped (fragments at creases)
    int    meshSmooth   = 0;      ///< Gauss-Seidel Laplacian sweeps on the triangulated result, every move clamped into the band by the exact distance
    double meshRelax    = 0.5;    ///< relaxation of those sweeps: new = (1 - w) old + w mean of the neighbours
    bool   exactSnap    = true;   ///< a vertex closer to the input than requested is moved out to the exact distance before the triangulation is smoothed (not after a smoothing of the level set)
    double frontSmooth  = 0.0;    ///< recorded fronts: Gaussian filter of width frontSmooth x (front distance / voxel) voxels (rounds the creases)
    bool   direct       = false;  ///< no propagation: the surface |d| = h(nearest point) of the unsigned distance band (the piece may be open; exact for a uniform offset, a step across a medial surface between different offsets -- for local pieces of small offsets)
    bool   liveOutput   = false;  ///< print the stage lines to stdout as they come (the report collects them in any case)
    int    orientation  = 0;      ///< the side of the offset relative to the input's winding: +1 the winding normals point to it, -1 they point away, 0 = decided by a vote against the level set (not available in the direct mode)
  };


private: // attributes

  vtkSmartPointer<vtkPolyData>  m_Surface;   ///< the closed input surface (triangles)
  vtkSmartPointer<vtkDataArray> m_Height;    ///< optional height per input node
  vtkSmartPointer<vtkPolyData>  m_Output;
  Parameters                    m_Params;
  QString                       m_Report;
  std::vector<double>                          m_Fractions;  ///< fractions of the offset at which the front is recorded
  std::vector<vtkSmartPointer<vtkPolyData> >   m_Fronts;     ///< the recorded fronts, triangulated and oriented like the shell


public: // methods

  VdbOffsetSurface();

  static bool available();

  void setSurface(vtkPolyData *surface, vtkDataArray *height = NULL);
  void setParameters(const Parameters &params) { m_Params = params; }
  const Parameters& getParameters() const { return m_Params; }

  /// build the offset surface; throws an Error with the reason on failure
  void run();

  vtkPolyData* getOutput() { return m_Output; }
  QString      getReport() const { return m_Report; }

  /// fractions (0 < f <= 1, ascending) of the offset at which the moving front is recorded (the layer surfaces)
  void         setFractions(const std::vector<double> &fractions) { m_Fractions = fractions; }
  int          numFronts() const { return int(m_Fronts.size()); }
  vtkPolyData* getFront(int i) { return m_Fronts[i]; }

};

#endif // VDBOFFSETSURFACE_H
