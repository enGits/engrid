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
#include "flowconditions.h"

#include <QStringList>
#include <QMap>
#include <QRegularExpression>
#include <cmath>
#include <algorithm>

const double FlowConditions::gamma = 1.4;
const double FlowConditions::R     = 287.05287;

namespace {
  const double g0      = 9.80665;
  const double r_earth = 6356766.0;   ///< the radius of the 1976 standard atmosphere's geopotential conversion
  const double Pr      = 0.72;
  const double T0      = 288.15;
  const double p0      = 101325.0;
  // the seven layers up to 86 km: geopotential base altitudes [m] and lapse rates [K/m]
  const double base_h[8] = { 0, 11000, 20000, 32000, 47000, 51000, 71000, 84852 };
  const double lapse[7]  = { -0.0065, 0, 0.001, 0.0028, 0, -0.0028, -0.002 };
}

FlowConditions::Reference::Reference()
{
  length  = 1;
  regime  = "auto";
  laminar = false;
  reynolds = wall_temperature = cf = tau_w = u_tau = y0 = yplus_of_y0 = delta = layers = last_layer = 0;
}

FlowConditions::FlowConditions()
{
  for (int q = 0; q < NumQuantities; ++q) {
    value[q] = 0;
    given[q] = false;
  }
  value[Altitude] = 0;   given[Altitude] = true;
  value[Mach]     = 0.3; given[Mach]     = true;
  yplus                  = 1;
  y0_check               = 0;
  adiabatic              = true;
  wall_temperature_input = 300;
  transition_reynolds    = 5e5;
  growth                 = 1.2;
  turbulence_intensity   = 0;
  viscosity_ratio        = 0;
  density = viscosity = kinematic_viscosity = speed_of_sound = 0;
  total_temperature = total_pressure = pitot_pressure = 0;
  k = omega = epsilon = 0;
  standard_atmosphere = true;
  solved = false;
}

void FlowConditions::isa(double altitude, double &T, double &p)
{
  double H = r_earth*altitude/(r_earth + altitude);   // geometric -> geopotential
  H = std::min(H, base_h[7]);
  double Tb = T0;
  double pb = p0;
  for (int i = 0; i < 7; ++i) {
    double top = base_h[i + 1];
    double dh  = std::min(H, top) - base_h[i];
    double T1  = Tb + lapse[i]*dh;
    double p1;
    if (lapse[i] != 0) {
      p1 = pb*pow(T1/Tb, -g0/(R*lapse[i]));
    } else {
      p1 = pb*exp(-g0*dh/(R*Tb));
    }
    if (H <= top) {
      T = T1;
      p = p1;
      return;
    }
    Tb = T1;
    pb = p1;
  }
  T = Tb;
  p = pb;
}

double FlowConditions::sutherland(double T)
{
  return 1.458e-6*pow(T, 1.5)/(T + 110.4);
}

QString FlowConditions::quantityKey(int q)
{
  switch (q) {
    case Altitude:        return "altitude";
    case Temperature:     return "temperature";
    case Pressure:        return "pressure";
    case Mach:            return "mach";
    case Velocity:        return "velocity";
    case Reynolds:        return "reynolds";
    case DynamicPressure: return "dynamic_pressure";
  }
  return "";
}

QString FlowConditions::number(double v)
{
  return QString::number(v, 'g', 6);
}

double FlowConditions::machFrom(int q, double v, double T, double p, double L) const
{
  double rho = p/(R*T);
  double a   = sqrt(gamma*R*T);
  double mu  = sutherland(T);
  switch (q) {
    case Mach:            return v;
    case Velocity:        return v/a;
    case Reynolds:        return v*mu/(rho*L)/a;
    case DynamicPressure: return sqrt(2*v/rho)/a;
  }
  return 0;
}

double FlowConditions::quantityAt(int q, double M, double T, double p, double L) const
{
  double rho = p/(R*T);
  double a   = sqrt(gamma*R*T);
  double mu  = sutherland(T);
  double U   = M*a;
  switch (q) {
    case Mach:            return M;
    case Velocity:        return U;
    case Reynolds:        return rho*U*L/mu;
    case DynamicPressure: return 0.5*rho*U*U;
  }
  return 0;
}

bool FlowConditions::solve()
{
  message.clear();
  solved = false;
  double L = references.isEmpty() ? 0 : references[0].length;
  for (int i = 0; i < references.size(); ++i) {
    if (!(references[i].length > 0)) {
      message = "the reference length \"" + references[i].name + "\" must be positive";
      return false;
    }
  }
  QList<int> speed;
  for (int q = Mach; q <= DynamicPressure; ++q) {
    if (given[q]) {
      if (!(value[q] > 0)) {
        message = "the " + quantityKey(q) + " must be positive";
        return false;
      }
      speed << q;
    }
  }
  if (given[Reynolds] && L <= 0) {
    message = "the Reynolds number needs a first reference length";
    return false;
  }
  if (!(yplus > 0)) {
    message = "the target y+ must be positive";
    return false;
  }
  if (!adiabatic && !(wall_temperature_input > 0)) {
    message = "the wall temperature must be positive (or tick adiabatic)";
    return false;
  }
  if (given[Altitude] && (given[Temperature] || given[Pressure])) {
    message = "the altitude fixes temperature and pressure: untick them, or untick the altitude";
    return false;
  }
  if (!given[Altitude] && (given[Temperature] != given[Pressure])) {
    message = "temperature and pressure are given together (or the altitude instead of them)";
    return false;
  }
  double T = 0, p = 0, M = 0;
  if (given[Altitude] || given[Temperature]) {
    if (speed.size() != 1) {
      if (speed.isEmpty()) {
        message = "give one of Mach number, velocity, Reynolds number or dynamic pressure";
      } else {
        message = QString("give only one of Mach number, velocity, Reynolds number and dynamic pressure together with the ")
                  + (given[Altitude] ? "altitude" : "temperature and pressure");
      }
      return false;
    }
    if (given[Altitude]) {
      isa(value[Altitude], T, p);
    } else {
      T = value[Temperature];
      p = value[Pressure];
    }
    if (!(T > 0) || !(p > 0)) {
      message = "temperature and pressure must be positive";
      return false;
    }
    M = machFrom(speed[0], value[speed[0]], T, p, L);
    standard_atmosphere = given[Altitude];
  } else {
    if (speed.size() != 2) {
      message = "without the altitude (or temperature and pressure) give two of Mach number, velocity, Reynolds number and dynamic pressure";
      return false;
    }
    if (given[Mach] && given[Velocity]) {
      message = "velocity and Mach number fix only the temperature (a = U / M), not the altitude: give the altitude or the pressure instead of one of them";
      return false;
    }
    int q1 = speed[0];
    int q2 = speed[1];
    auto residual = [&](double h) {
      double Th, ph;
      isa(h, Th, ph);
      double Mh = machFrom(q1, value[q1], Th, ph, L);
      return quantityAt(q2, Mh, Th, ph, L)/value[q2] - 1.0;
    };
    double lo = -2000, hi = 86000;
    double flo = residual(lo), fhi = residual(hi);
    if (flo*fhi > 0) {
      message = "no altitude of the standard atmosphere up to 86 km gives " + quantityKey(q1) + " " + number(value[q1])
                + " together with " + quantityKey(q2) + " " + number(value[q2]);
      return false;
    }
    for (int iter = 0; iter < 200 && hi - lo > 1e-3; ++iter) {
      double mid = 0.5*(lo + hi);
      double fm  = residual(mid);
      if (fm*flo > 0) {
        lo  = mid;
        flo = fm;
      } else {
        hi  = mid;
        fhi = fm;
      }
    }
    value[Altitude] = 0.5*(lo + hi);
    isa(value[Altitude], T, p);
    M = machFrom(q1, value[q1], T, p, L);
    standard_atmosphere = true;
  }
  if (!(M > 0)) {
    message = "the Mach number must be positive";
    return false;
  }
  if (!standard_atmosphere) {
    value[Altitude] = std::nan("");
  }
  derive(T, p, M);
  solved = true;
  return true;
}

void FlowConditions::derive(double T, double p, double M)
{
  value[Temperature] = T;
  value[Pressure]    = p;
  value[Mach]        = M;
  density             = p/(R*T);
  viscosity           = sutherland(T);
  kinematic_viscosity = viscosity/density;
  speed_of_sound      = sqrt(gamma*R*T);
  double U = M*speed_of_sound;
  value[Velocity]        = U;
  value[Reynolds]        = references.isEmpty() ? 0 : density*U*references[0].length/viscosity;
  value[DynamicPressure] = 0.5*density*U*U;
  double gm = 0.5*(gamma - 1);
  total_temperature = T*(1 + gm*M*M);
  total_pressure    = p*pow(total_temperature/T, gamma/(gamma - 1));
  if (M <= 1) {
    pitot_pressure = total_pressure;
  } else {   // Rayleigh: the total pressure behind the normal shock
    pitot_pressure = p*pow((gamma + 1)*(gamma + 1)*M*M/(4*gamma*M*M - 2*(gamma - 1)), gamma/(gamma - 1))*(1 - gamma + 2*gamma*M*M)/(gamma + 1);
  }
  if (turbulence_intensity > 0 && viscosity_ratio > 0) {
    k       = 1.5*pow(turbulence_intensity*U, 2);
    omega   = density*k/(viscosity*viscosity_ratio);
    epsilon = 0.09*density*k*k/(viscosity*viscosity_ratio);
  } else {
    k = omega = epsilon = 0;
  }
  for (int i = 0; i < references.size(); ++i) {
    Reference &ref = references[i];
    double L = ref.length;
    ref.reynolds = density*U*L/viscosity;
    ref.laminar  = (ref.regime == "laminar") || (ref.regime != "turbulent" && ref.reynolds < transition_reynolds);
    double r   = ref.laminar ? sqrt(Pr) : cbrt(Pr);   // recovery factor
    double Taw = T*(1 + r*gm*M*M);
    double Tw  = adiabatic ? Taw : wall_temperature_input;
    double Ts  = T + 0.5*(Tw - T) + 0.22*(Taw - T);   // Eckert's reference temperature
    double rho_s = p/(R*Ts), mu_s = sutherland(Ts);
    double Re_s  = rho_s*U*L/mu_s;
    if (ref.laminar || log(0.06*Re_s) < 0.5) {
      ref.cf = 0.664/sqrt(Re_s);
    } else {
      ref.cf = 0.455/pow(log(0.06*Re_s), 2);
    }
    ref.tau_w = 0.5*rho_s*U*U*ref.cf;
    double rho_w = p/(R*Tw), mu_w = sutherland(Tw);
    ref.wall_temperature = Tw;
    ref.u_tau       = sqrt(ref.tau_w/rho_w);
    ref.y0          = yplus*mu_w/(rho_w*ref.u_tau);
    ref.yplus_of_y0 = y0_check > 0 ? y0_check*rho_w*ref.u_tau/mu_w : 0;
    ref.delta       = ref.laminar ? 5*L/sqrt(ref.reynolds) : 0.37*L/pow(ref.reynolds, 0.2);
    if (growth > 1 && ref.y0 > 0) {
      ref.layers     = ceil(log(1 + ref.delta*(growth - 1)/ref.y0)/log(growth));
      ref.last_layer = ref.y0*pow(growth, ref.layers - 1);
    } else {
      ref.layers     = 0;
      ref.last_layer = 0;
    }
  }
}

QString FlowConditions::write() const
{
  QString txt = "# flow conditions (enGrid), SI units; \"input\" marks the given quantities, the others follow from them\n";
  auto line = [&](QString key, QString val, bool input, QString unit) {
    txt += key + " = " + val + (input ? " input" : "");
    if (!unit.isEmpty()) {
      txt += "   # " + unit;
    }
    txt += "\n";
  };
  const char *units[NumQuantities] = { "m", "K", "Pa", "", "m/s", "first reference length", "Pa" };
  for (int q = 0; q < NumQuantities; ++q) {
    line(quantityKey(q), number(value[q]), given[q], units[q]);
  }
  line("density",             number(density),             false, "kg/m3");
  line("dynamic_viscosity",   number(viscosity),           false, "Pa s");
  line("kinematic_viscosity", number(kinematic_viscosity), false, "m2/s");
  line("speed_of_sound",      number(speed_of_sound),      false, "m/s");
  line("total_temperature",   number(total_temperature),   false, "K");
  line("total_pressure",      number(total_pressure),      false, "Pa, isentropic");
  line("pitot_pressure",      number(pitot_pressure),      false, "Pa, behind the normal shock when supersonic");
  line("yplus",               number(yplus),               true,  "target of y0");
  line("y0_check",            number(y0_check),            true,  "m, a first cell height whose y+ is reported (0 = none)");
  line("wall",                adiabatic ? QString("adiabatic") : number(wall_temperature_input), true, "adiabatic or the wall temperature in K");
  line("transition_reynolds", number(transition_reynolds), true,  "laminar below (regime auto)");
  line("growth",              number(growth),              true,  "layer growth ratio, for the layer count");
  line("turbulence_intensity", number(turbulence_intensity), true, "fraction (0 = no k, omega, epsilon)");
  line("viscosity_ratio",     number(viscosity_ratio),     true,  "mu_t / mu");
  line("k",                   number(k),                   false, "m2/s2");
  line("omega",               number(omega),               false, "1/s");
  line("epsilon",             number(epsilon),             false, "m2/s3");
  foreach (const Reference &ref, references) {
    QString pre = "reference." + ref.name + ".";
    line(pre + "length",           number(ref.length),           true,  "m");
    line(pre + "regime",           ref.regime,                   true,  "auto, laminar or turbulent");
    line(pre + "patches",          ref.patches.isEmpty() ? QString("-") : ref.patches, true, "boundary names for the layer rules");
    line(pre + "reynolds",         number(ref.reynolds),         false, "");
    line(pre + "laminar",          ref.laminar ? "1" : "0",      false, "");
    line(pre + "wall_temperature", number(ref.wall_temperature), false, "K");
    line(pre + "cf",               number(ref.cf),               false, "local skin friction at the reference length");
    line(pre + "tau_wall",         number(ref.tau_w),            false, "Pa");
    line(pre + "u_tau",            number(ref.u_tau),            false, "m/s");
    line(pre + "y0",               number(ref.y0),               false, "m, first cell height for yplus");
    line(pre + "yplus_of_y0",      number(ref.yplus_of_y0),      false, "y+ of y0_check");
    line(pre + "delta",            number(ref.delta),            false, "m, boundary layer thickness at the reference length");
    line(pre + "layers",           number(ref.layers),           false, "layers from y0 with the growth ratio to delta");
    line(pre + "last_layer",       number(ref.last_layer),       false, "m, thickness of the last of them");
  }
  return txt;
}

bool FlowConditions::read(const QString &text, QString &error, bool all_inputs)
{
  error.clear();
  QStringList lines;
  foreach (QString raw, text.split('\n')) {   // a comment runs to the end of its line and may hold ';'
    int hash = raw.indexOf('#');
    if (hash >= 0) {
      raw = raw.left(hash);
    }
    lines << raw.split(';');   // a command line separates its assignments with ';'
  }
  foreach (QString line, lines) {
    line = line.trimmed();
    if (line.isEmpty()) {
      continue;
    }
    int eq = line.indexOf('=');
    if (eq < 0) {
      error = "flow conditions: the line \"" + line + "\" has no '='";
      return false;
    }
    QString key = line.left(eq).trimmed();
    QStringList tokens = line.mid(eq + 1).trimmed().split(QRegularExpression("\\s+"), Qt::SkipEmptyParts);
    if (tokens.isEmpty()) {
      error = "flow conditions: no value for \"" + key + "\"";
      return false;
    }
    QString val   = tokens[0];
    bool    input = all_inputs || tokens.contains("input");
    bool    ok    = true;
    auto num = [&](double &target) {
      double v = val.toDouble(&ok);
      if (!ok) {
        error = "flow conditions: \"" + val + "\" is not a number (" + key + ")";
      } else {
        target = v;
      }
    };
    auto notInput = [&]() {
      QStringList keys;
      for (int q = 0; q < NumQuantities; ++q) {
        keys << quantityKey(q);
      }
      keys << "yplus" << "y0_check" << "wall" << "transition_reynolds" << "growth" << "turbulence_intensity" << "viscosity_ratio"
           << "reference.NAME.length|regime|patches";
      return "flow conditions: \"" + key + "\" is not an input (" + keys.join(", ") + ")";
    };
    bool handled = false;
    for (int q = 0; q < NumQuantities && !handled; ++q) {
      if (key == quantityKey(q)) {
        handled = true;
        if (val == "derived" || val == "-" || val == "nan") {
          given[q] = false;
        } else {
          num(value[q]);
          given[q] = input;
        }
      }
    }
    if (handled) {
      // nothing more
    } else if (key == "yplus") {
      num(yplus);
    } else if (key == "y0_check") {
      num(y0_check);
    } else if (key == "wall") {
      if (val == "adiabatic") {
        adiabatic = true;
      } else {
        num(wall_temperature_input);
        adiabatic = false;
      }
    } else if (key == "transition_reynolds") {
      num(transition_reynolds);
    } else if (key == "growth") {
      num(growth);
    } else if (key == "turbulence_intensity") {
      num(turbulence_intensity);
    } else if (key == "viscosity_ratio") {
      num(viscosity_ratio);
    } else if (key.startsWith("reference.")) {
      QStringList parts = key.split('.');
      if (parts.size() != 3) {
        error = "flow conditions: a reference key is reference.NAME.length|regime|patches (" + key + ")";
        return false;
      }
      int row = -1;
      for (int i = 0; i < references.size(); ++i) {
        if (references[i].name == parts[1]) {
          row = i;
        }
      }
      if (parts[2] == "length" || parts[2] == "regime" || parts[2] == "patches") {
        if (row < 0) {
          Reference ref;
          ref.name = parts[1];
          references.append(ref);
          row = references.size() - 1;
        }
        if (parts[2] == "length") {
          num(references[row].length);
        } else if (parts[2] == "regime") {
          references[row].regime = (val == "laminar" || val == "turbulent") ? val : "auto";
        } else {
          QStringList names = tokens;
          names.removeAll("input");
          if (names.size() == 1 && names[0] == "-") {
            names.clear();
          }
          references[row].patches = names.join(" ");
        }
      } else if (all_inputs) {
        error = notInput();   // a derived reference value: ignored in a stored section, an error on the command line
        return false;
      }
    } else if (all_inputs) {
      error = notInput();     // a derived or unknown key: ignored in a stored section, an error on the command line
      return false;
    }
    if (!ok) {
      return false;
    }
  }
  return true;
}

QString FlowConditions::layerRules(const QString &existing) const
{
  QMap<QString,double> y0_of;
  QStringList order;
  foreach (const Reference &ref, references) {
    foreach (QString name, ref.patches.split(QRegularExpression("[,\\s]+"), Qt::SkipEmptyParts)) {
      if (!y0_of.contains(name)) {
        order << name;
        y0_of[name] = ref.y0;
      } else {
        y0_of[name] = std::min(y0_of[name], ref.y0);
      }
    }
  }
  QStringList kept;
  foreach (QString rule, existing.split(';', Qt::SkipEmptyParts)) {
    rule = rule.trimmed();
    if (rule.isEmpty()) {
      continue;
    }
    QStringList sides = rule.split('=');
    if (sides.size() == 2) {
      QString lhs = sides[0].trimmed();
      QString rhs = sides[1].trimmed();
      bool pure_y0 = !rhs.contains(',') && (rhs.startsWith("y0") || (!rhs.isEmpty() && (rhs[0].isDigit() || rhs[0] == '.')));
      if (y0_of.contains(lhs) && pure_y0) {
        continue;   // replaced below
      }
    }
    kept << rule + ";";
  }
  foreach (QString name, order) {
    kept << name + " = y0 " + number(y0_of[name]) + ";";
  }
  return kept.join("\n");
}
