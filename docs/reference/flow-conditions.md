# Flow conditions

Menu *Flow conditions / y+* (it replaces the y+ calculator), batch option `--flow`. The dialog turns a flight
condition into what the mesh needs: the first cell height for a target y+ per reference length, the boundary
layer thickness, and the far-field state a solver set-up needs. Everything is stored in the case section
`engrid/flow` as `key = value [input]` lines, so a script reads it with one regex.

## The flight state

On the standard atmosphere the state has two degrees of freedom, altitude and speed. Tick the two quantities you
know; the others follow:

| given | how the rest follows |
|---|---|
| altitude + one of Mach, velocity, Reynolds number, dynamic pressure | ISA gives T, p, density, viscosity, speed of sound; the speed quantity gives the Mach number in closed form |
| Mach + Reynolds, Mach + dynamic pressure, velocity + Reynolds, velocity + dynamic pressure, Reynolds + dynamic pressure | the altitude is found by bisection between −2 km and 86 km (each of these is monotone in the altitude) |
| temperature + pressure + one speed quantity | a typed state (wind tunnel, non-standard day): no altitude |
| velocity + Mach | refused: they fix only the temperature, which repeats at several altitudes |

The Reynolds number of the flight condition belongs to the **first reference length** of the table.

- ISA 1976: geometric altitude converted to geopotential (r = 6356766 m); seven layers with bases 0, 11, 20, 32,
  47, 51, 71 km and lapse rates −6.5, 0, +1, +2.8, 0, −2.8, −2 K/km; T₀ 288.15 K, p₀ 101325 Pa; R = 287.05287
  J/(kg K), γ = 1.4. Checks: 11 km geopotential = 216.65 K / 22632 Pa.
- μ by Sutherland: 1.458·10⁻⁶ T^1.5 / (T + 110.4). Total temperature T (1 + 0.2 M²), isentropic total pressure,
  and the pitot pressure behind the normal shock (Rayleigh) when supersonic.
- Turbulence, when an intensity Tu and a viscosity ratio are given: k = 1.5 (Tu U)², ω = ρ k / (μ · μ_t/μ),
  ε = 0.09 ρ k² / (μ · μ_t/μ).

## Per reference length

Each row of the table has a name, a length, a regime (auto, laminar, turbulent) and the patches it stands for.
With the free-stream Reynolds number Re_L = ρ U L / μ:

- regime auto: laminar below the transition Reynolds number (default 5·10⁵);
- adiabatic wall temperature T_aw = T (1 + r · 0.2 M²), r = Pr^{1/3} turbulent, √Pr laminar (Pr 0.72); the wall
  temperature is T_aw, or the typed one when the wall is not adiabatic;
- Eckert's reference temperature T* = T + 0.5 (T_w − T) + 0.22 (T_aw − T): ρ*, μ*, Re* = ρ* U L / μ*;
  skin friction c_f = 0.455 / ln²(0.06 Re*) turbulent (White, local at x = L), 0.664 / √Re* laminar;
  τ_w = ½ ρ* U² c_f; u_τ = √(τ_w / ρ_w) with ρ_w, μ_w at the wall temperature;
- **y0 = y+ · μ_w / (ρ_w u_τ)**, the first cell height for the target y+; and the y+ a typed height gives;
- boundary layer thickness δ = 0.37 L / Re_L^0.2 turbulent, 5 L / √Re_L laminar; with the layer growth ratio s
  the number of layers from y0 to δ, n = ln(1 + δ (s − 1) / y0) / ln s, and the thickness of the last one.

The reference temperature method is the standard engineering estimate up to about Mach 5 (within some 10 % of
van Driest II). Internal flows are not covered (the old calculator's pipe law is gone).

## The section

```
altitude = 10000 input   # m
mach = 2 input
temperature = 223.252   # K
...
reference.fuselage.length = 1.2 input   # m
reference.fuselage.patches = W_fuselage input
reference.fuselage.y0 = 4.01e-06   # m, first cell height for yplus
```

Inputs carry the word `input`; `wall = adiabatic` or a temperature; `reference.NAME.length|regime|patches` define a
row, every other reference key is derived. A script: `re.match(r'(\S+)\s*=\s*(\S+)', line)`.

## Hand-over to the layer

*write layer rules* puts one rule `PATCH = y0 VALUE;` per patch named in the table into the layer rules of the
mesh parameters (boundary layer tab; the smallest y0 where rows share a patch). Pure y0 rules of those patches
are replaced, rules with further settings stay (the rules' own "finest value wins" settles the overlap).

## Batch

```
engrid --batch --flow "altitude = 10000; mach = 2; yplus = 1; reference.body.length = 1.2; reference.body.patches = wall"
engrid --batch --from-case CASE.egc --flow "mach = 2.5" --no-layer --no-tets --out DIR
engrid --batch GEOMETRY SETTINGS --flow @conditions.txt --out DIR
```

The lines are overlaid on the case's section (a quantity named on the command line is an input; `altitude =
derived` unticks one), solved, printed and stored in every case the run writes (`NAME_flow.egc` after
`--from-case`). Alone, without GEOMETRY or CASE, the conditions are printed only. A problem with the inputs is
a stage error (exit 2) with the solver's message. A command-line key which is no input (a derived value such as `density`,
a misspelt name) is an error which lists the inputs; a stored section's derived keys are read over. The target y+ and
a typed wall temperature must be positive.
