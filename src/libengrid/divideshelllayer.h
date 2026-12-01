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
#ifndef DIVIDESHELLLAYER_H
#define DIVIDESHELLLAYER_H

#include "operation.h"

#include <QString>
#include <QStringList>
#include <vector>

/**
 * @brief Divides the one-prism-high layer of ShellLayer into N - 1 layers along its columns.
 *
 * Every wedge of the grid is a column: its base node is a wall node, its top node lies on the shell. Along each
 * column the interfaces follow the spacing recipe (Oliver's y_spacing.py, 2026-10-09), which prescribes the faces
 * of the centroid dual and places the nodes by reflection:
 *
 *   dual faces  y_d[0] = y0,  y_d[1] = (1 + c) y0,  y_d[i] = y_d[i-1] + s (y_d[i-1] - y_d[i-2])
 *   nodes       y_n[0] = 0,   y_n[i+1] = 2 y_d[i] - y_n[i]           (i = 0 .. N - 2)
 *
 * N nodes per column, N - 1 primal layers; the dual cells are y0, c y0, then exactly geometric with the ratio s.
 * c = 2 is the recipe (the smallest second cell any centroid dual allows, the primal wobbles by a constant
 * 2 y0 (s - 1) / (s + 1)); c = 1 + s is the geometric primal with t_1 = 2 y0 (no wobble, a 10 % bigger second
 * cell at s = 1.2). The total height H(y0, s, N) = y_n[N-1].
 *
 * The count per column: N = 0 (variable) lays the recipe out as it is and the column takes as many layers as fit,
 * the last up to three scaled onto the shell; N >= 2 (uniform) gives the column N - 1 layers with s re-fitted to
 * the column length (bisection, monotone), and a column shorter than the smallest s allows keeps its count with
 * y0 scaled down ("squeezed"): the wall cell gives way, the count does not. y0, s and N per column come from the
 * point fields y0Array, sArray and nArray (written by the mesher from the layer rules) and fall back to the
 * parameters where a field is missing, so the counts may differ from patch to patch.
 *
 * The stack over a wall triangle closes columns of different counts with pyramids and tetrahedra (the step cells,
 * tagged cell_layer_step); every column is held so that its top level holds a prism.
 */
class DivideShellLayer : public Operation
{

public: // data types

  struct Parameters
  {
    double  y0         = 0.001;       ///< the first cell at the wall: the dual's wall cell with the dual spacing (the first prism layer is 2 y0), the first prism layer with the direct spacing (default; the field y0Array per node)
    double  s          = 1.2;         ///< growth ratio: of the dual cells from the second on (dual spacing) or of the prism layers (direct spacing)
    int     N          = 0;           ///< 0 = as many layers as the column takes (the recipe exact, the count per column, neighbouring columns of different counts closed with pyramids and tets); N > 0 = the uniform count of N - 1 layers in every column, s re-fitted per column
    bool    dualSpacing = true;       ///< true = the dual spacing of y_spacing.py (the dual cells y0, y0 s, y0 s^2, ..; the prism layers by reflection, alternating 2 y0, 2 (s - 1) y0, ..), false = the direct spacing (first layer y0, every next layer x s)
    QString y0Array    = "layer_y0";  ///< point field with y0 per wall node; the parameter y0 where it is missing
    QString sArray     = "layer_s";   ///< point field with s per wall node; the parameter s where it is missing
    QString nArray     = "layer_n";   ///< point field with N per wall node (0 = as many layers as the column takes, N >= 2 = N - 1 layers); the parameter N where it is missing
    double  lastLayer  = 0.5;         ///< mesher only: the shell is asked for the height at which the recipe's cell size reaches this x the desired surface edge length (the isotropic top of the stack)
    int     maxLayers  = 100;         ///< the variable count's cap per column
    double  maxHeight  = 1.0;         ///< mesher only: the layer height is at most this x the desired edge length (0 = no cap); the shell layer fails beyond about 1 x on ConcaveConvex and the knife (2026-10-22)
  };


private: // attributes

  Parameters m_Params;
  QString    m_Report;
  int        m_NumLayersMax;


private: // methods

  /// uniform count: interface heights 0 = y_0 < y_1 < .. < y_{N-1} = H of one column, s re-fitted from s, y0 squeezed if even the smallest s does not fit
  std::vector<double> levels(double H, double y0, double s, int N, double &s_col, double &y0_col) const;
  /// variable count: the recipe as it is up to the shell, the count from H, the last (up to) three layers scaled by one factor onto the shell; a column shorter than the first layer is one layer with y0 squeezed
  std::vector<double> levelsVariable(double H, double y0, double s, double &y0_col, double &last_scale, int n_forced = 0) const;


protected: // methods

  virtual void operate();


public: // methods

  DivideShellLayer();

  void setParameters(const Parameters &params) { m_Params = params; }

  QString getReport() const { return m_Report; }
  int     getNumLayersMax() const { return m_NumLayersMax; }

  /// the nodes y_n[0 .. N-1] of the dual spacing (y_spacing.py) or of the direct spacing
  static std::vector<double> recipe(double y0, double s, int N, bool dual);
  /// the total height H(y0, s, N) = y_n[N-1]
  static double height(double y0, double s, int N, bool dual) { return recipe(y0, s, N, dual).back(); }
  /// the height of the recipe's stack at which its cell size (the layer; the dual cell with the dual spacing) first reaches `size`, and the count of layers in it (max_layers at most)
  static double heightToSize(double y0, double s, bool dual, double size, int max_layers, int *n_layers = NULL);

  /// `engrid --divide-layer CASE.egc [options]`: returns the exit code
  static int     runCommandLine(const QStringList &args);
  static QString usageText();

};

#endif // DIVIDESHELLLAYER_H
