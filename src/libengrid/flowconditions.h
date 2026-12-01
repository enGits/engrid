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
#ifndef FLOWCONDITIONS_H
#define FLOWCONDITIONS_H

#include <QString>
#include <QList>

/**
 * The flow conditions of a case and what the mesh needs from them: the first cell height for a target y+ per
 * reference length, the boundary layer thickness, the far-field state for the solver set-up.
 *
 * The flight state on the standard atmosphere has two degrees of freedom (altitude and speed), so any two
 * independent quantities of altitude, Mach number, velocity, Reynolds number (of the first reference length) and
 * dynamic pressure determine the rest; typed static temperature and pressure replace the altitude (three given
 * then). Velocity and Mach together fix only the temperature and are refused. The solver is solve(); the text of
 * the case section engrid/flow is write() / read(), "key = value [input]" lines a script reads with one regex.
 * The wall quantities follow Eckert's reference temperature (adiabatic wall unless a wall temperature is given),
 * the skin friction White's turbulent flat plate correlation or Blasius below the transition Reynolds number.
 * Formulas and limits: docs/reference/flow-conditions.md.
 */
class FlowConditions
{

public: // data types

  enum Quantity { Altitude = 0, Temperature, Pressure, Mach, Velocity, Reynolds, DynamicPressure, NumQuantities };

  struct Reference
  {
    QString name;      ///< an identifier (no spaces): the key of the row in the section
    double  length;    ///< the reference length [m]
    QString regime;    ///< auto | laminar | turbulent (auto: by the transition Reynolds number)
    QString patches;   ///< boundary names the row stands for (separated by spaces or commas), for the layer rules
    // derived
    bool    laminar;
    double  reynolds, wall_temperature, cf, tau_w, u_tau, y0, yplus_of_y0, delta, layers, last_layer;
    Reference();
  };

public: // attributes (inputs)

  double value[NumQuantities];   ///< the quantities; a given one is an input, the others are computed by solve()
  bool   given[NumQuantities];
  double yplus;                  ///< the target y+ the first cell height is computed for
  double y0_check;               ///< a first cell height whose y+ is reported per row (0 = none)
  bool   adiabatic;              ///< the wall temperature is the adiabatic one (else wall_temperature_input)
  double wall_temperature_input;
  double transition_reynolds;    ///< a reference length with a smaller free-stream Reynolds number is laminar (regime auto)
  double growth;                 ///< the layer's growth ratio, for the number of layers to the boundary layer thickness (0 = none)
  double turbulence_intensity;   ///< a fraction, for k (0 = none)
  double viscosity_ratio;        ///< mu_t / mu, for omega and epsilon (0 = none)
  QList<Reference> references;

public: // attributes (derived by solve())

  double density, viscosity, kinematic_viscosity, speed_of_sound;
  double total_temperature, total_pressure, pitot_pressure;
  double k, omega, epsilon;
  bool   standard_atmosphere;    ///< the state comes from the altitude (else typed temperature and pressure)
  bool   solved;
  QString message;               ///< what is wrong with the inputs when solve() returns false

public: // methods

  FlowConditions();

  bool    solve();                                      ///< everything from the inputs; false with message
  QString write() const;                                ///< the section text (inputs marked, derived values included)
  bool    read(const QString &text, QString &error, bool all_inputs = false);   ///< the section text (inputs marked "input") or, with all_inputs, a command line's lines (every quantity an input; "derived" unticks one); derived keys are ignored
  QString layerRules(const QString &existing) const;    ///< the layer rules text with "PATCH = y0 VALUE;" per patch of the rows (the smallest y0 where rows share a patch), other rules kept

  static void    isa(double altitude, double &T, double &p);   ///< the 1976 standard atmosphere at the geometric altitude [m], up to 86 km
  static double  sutherland(double T);                         ///< the dynamic viscosity of air [Pa s]
  static QString quantityKey(int q);                           ///< the key of a quantity in the section
  static QString number(double v);                             ///< the number format of the section

  static const double gamma;   ///< 1.4
  static const double R;       ///< 287.05287 J/(kg K)

private: // methods

  double machFrom(int q, double v, double T, double p, double L) const;     ///< the Mach number a speed quantity stands for at a state
  double quantityAt(int q, double M, double T, double p, double L) const;   ///< a speed quantity at a state and Mach number
  void   derive(double T, double p, double M);                              ///< everything from the state and the Mach number
};

#endif // FLOWCONDITIONS_H
