# Gradually Varied Flow Profile / পানির উপরিতলের প্রোফাইল

Browser tool for **non-uniform (gradually varied) flow** in rectangular and trapezoidal channels. It names the profile (M1 to A3), computes the water surface by the **direct step method**, checks it with an independent **RK4** integration, and finds where a **hydraulic jump** forms below a sluice gate. No install, SI units.

**Live:** https://heijahid.github.io/gvf-water-profile/

This builds on my [Open Channel Flow](https://github.com/Heijahid/open-channel-flow) tool, which covers uniform flow only.

## What it computes
- Normal depth yn (Manning) and critical depth yc, and the slope type: mild, steep, critical, horizontal or adverse.
- The profile type for a control depth: M1, M2, M3, S1, S2, S3, C1, C3, H2, H3, A2, A3.
- The water surface from a control depth to an end depth, with V, Fr, E and Sf at each station, plotted against the bed, yn and yc lines.
- The jump below a sluice gate on a mild slope: pre-jump depth, distance from the gate, Fr1, head loss and an approximate length. It also detects a drowned jump.

## Theory and formulas
**Governing equation** (prismatic channel, steady flow, x positive downstream):

dy/dx = (S0 − Sf) / (1 − Fr²), with Sf = n²Q² / (A² R^(4/3)) and Fr² = Q²T / (gA³)

**Profile type.** Compare y with yn and yc. Zone 1 is above both, zone 2 between them, zone 3 below both. Subcritical profiles are controlled from downstream, supercritical profiles from upstream.

**Direct step method.** Between two depths y1 and y2:

Δx = (E2 − E1) / (S0 − S̄f), where E = y + V²/2g and S̄f is the mean friction slope of the two ends.

The tool uses equal depth steps. Near normal depth the profile flattens, so steps there are long; use enough steps (400 is the default).

**RK4 check.** The tool also integrates dy/dx over the same length with the classical fourth-order Runge–Kutta method. Both methods should end at nearly the same depth.

**Hydraulic jump.** The momentum function M = Q²/(gA) + ȳA is equal on both sides of the jump (ȳA is the first moment of area about the water surface: by²/2 + zy³/3). For a rectangular channel this gives Bélanger's equation:

y2/y1 = (√(1 + 8Fr1²) − 1)/2, head loss ΔE = (y2 − y1)³/(4y1y2)

**Jump below a sluice gate.** On a long mild channel the flow downstream returns to yn. The jump forms where the rising M3 curve reaches y1*, the supercritical depth whose sequent depth is yn. If the gate releases a depth deeper than y1*, the jump moves up against the gate and is drowned. The jump length shown is the rough rule L ≈ 6·y2 for rectangular basins; treat it as an estimate only.

## Worked example (checked in `tests/test.js`)
Rectangular channel b = 5 m, n = 0.015, S0 = 0.0005, Q = 20 m³/s, g = 9.81 m/s².

- q = 4 m²/s, yc = (4²/9.81)^(1/3) = **1.177 m**
- Manning gives yn = **2.358 m**. yn > yc, so the slope is **mild**.
- A weir holds the depth at 4.0 m. 4.0 > yn > yc, so this is an **M1** (backwater) curve.

One direct step by hand, from 4.0 m to 3.9 m:

| y (m) | A (m²) | R (m) | V (m/s) | E (m) | Sf |
|---|---|---|---|---|---|
| 4.0 | 20.0 | 1.5385 | 1.000 | 4.05097 | 1.2669 × 10⁻⁴ |
| 3.9 | 19.5 | 1.5234 | 1.026 | 3.95362 | 1.3502 × 10⁻⁴ |

S̄f = 1.3085 × 10⁻⁴, Δx = (3.95362 − 4.05097)/(0.0005 − 0.00013085) = **−263.7 m**, so the depth falls to 3.9 m about 264 m upstream of the weir.

Going on to 1.01·yn = 2.382 m, the backwater reaches about **9.1 km** upstream (9,123 m with 400 steps; 9,124 m with 2,000 steps).

**Jump below a gate:** the gate releases 0.35 m. The depth whose sequent is yn = 2.358 m is y1* = **0.486 m**. The M3 curve rises from 0.35 m to 0.486 m over about **36.0 m**, so the jump starts about 36 m below the gate, with Fr1 = 3.77 and a head loss of 1.43 m.

## Use
Open the live page, or open `index.html` in a browser.

Run the tests (Node.js, no packages needed):
```
node tests/test.js
```
They check critical and normal depth against closed forms, all profile types, the hand step above, the direct step against Simpson's rule integration, RK4 against the direct step, Bélanger's equation, the trapezoidal momentum balance, and the gate case.

## Limits
- Prismatic channels only: constant section, slope and n. Natural rivers with changing sections need the standard step method, which this tool does not do.
- Steady flow, hydrostatic pressure, Manning friction, energy coefficient α = 1.
- The jump length is a rule of thumb, not a design value.
- This is a learning tool. Check results with your hydraulics textbook before using them.

## How this was made
I am a civil engineering student, not a programmer. This tool was built with the help of Claude, an AI assistant: the topic comes from my Level 3 open channel flow coursework, and the code and tests were written with Claude. The worked example above is checked against independent hand calculations in the tests.

## License
MIT
