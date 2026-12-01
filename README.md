# MEFX · ME formulas on the Casio fx-CG50

One Python file, `calc/mefx.py`, that turns your fx-CG50 into a mechanical-engineering formula sheet you can actually compute with: beams, stress and fatigue, bearings, springs, heat transfer, fluids, quality/SPC and unit conversions. It runs on the calculator's MicroPython and is tested on a computer against textbook worked examples.

## Put it on the calculator

1. Plug the fx-CG50 into your Mac with USB and choose **USB Flash** (F1) on the calculator.
2. Copy `calc/mefx.py` to the calculator's drive (the root folder). The name must stay 8 characters or fewer.
3. Eject, open **MENU → Python**, highlight `mefx.py`, press **F1 (RUN)**.
4. Pick a number from each menu, type values at each `?` prompt, and press **EXE** after the answers.

Use consistent units (SI recommended). Every result is printed as `name=value`.

## What's inside

| Menu | Formulas | Source |
|---|---|---|
| Beams | cantilever / simply-supported, point and uniform loads: max deflection, max moment, bending stress; I for rectangle, circle, tube | Shigley Table A-9 |
| Stress/Fatigue | Mohr's circle principal stresses and angle, von Mises, distortion-energy FoS, shaft torsion, power→torque, Euler buckling, Marin endurance limit with surface factor, Goodman FoS | Shigley ch. 3, 4, 5, 6 |
| Bearings | catalog C10 needed for life + reliability (Weibull), L10 life in hours | Shigley eq. 11-1, 11-10 |
| Springs | rate k = d⁴G/8D³Na, spring index, max shear with Bergsträsser factor | Shigley ch. 10 |
| Heat transfer | wall and cylinder conduction, convection, radiation, adiabatic-tip fin (q and efficiency), lumped capacitance τ and T(t), LMTD | Incropera ch. 1, 3, 5, 11 |
| Fluids | Reynolds number, Colebrook friction factor (Haaland start, laminar 64/Re), Darcy head loss, Dittus-Boelter | Munson / Incropera ch. 8 |
| Quality/SPC | Cp, Cpk, PFMEA RPN, RSS and worst-case tolerance stack | Montgomery; AIAG FMEA |
| Units | in→mm, lbf→N, psi→kPa, ksi→MPa, ft·lbf→N·m, hp→kW, BTU/h→W, lbm→kg, °F→°C | |

## Example (computer run of the same menu)

```
== MEFX            > 2  (Stress/Fatigue)
== STRESS          > 1  (Mohr/vonMises)
sx? 80   sy? 0   txy? -50   Sy (0 skip)? 0
s1=104.03
s2=-24.031
tmax=64.031
thp deg=-25.67
svm=115.76
```

That's Shigley Example 3-4, matched to the book.

## Tests

```
uv run --no-project --with pytest pytest -q     # 14 passed
```

The tests check results against Shigley and Incropera examples and the Moody chart. They also check that the file stays inside what the calculator can run: no f-strings, no walrus operator, only `math`, and a file name of 8 characters or fewer.

## Limitations

- The fx-CG50 shell is about 21 characters wide, so long results wrap. Values print with 5 significant figures.
- The Marin endurance formula assumes MPa (Se′ = 0.5 Sut, capped at 700 MPa).
- The bearing Weibull parameters are Shigley's defaults for manufacturer catalogs (x0 = 0.02, θ = 4.459, b = 1.483).

## Your turn

1. **Easy:** add a *fixed–fixed beam with a centre load* case (y = FL³/192EI) to `m_beam`, with a test.
2. **Medium:** add a *thick-walled pressure vessel* option (Lamé equations) under Stress.
3. **Medium:** use `casioplot` (OS 3.50+) to draw the Mohr's circle on screen after the numbers.
4. **Hard:** add a *gear* menu: Lewis bending stress with the velocity factor, then the AGMA contact stress.

---
Built for Robert by FORGE, the Primus build agent. MIT licence.
