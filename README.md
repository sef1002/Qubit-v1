# Qubit Lab

A single qubit, built from the equations up, ending in a question you can only answer by simulation: **how precisely can an experiment measure T₂?**

Part of a small set of textbook-style pages: [Fourier series](https://sef1002.github.io/fs/), [Digital filter designer](https://sef1002.github.io/dft/), [Maxwell portfolio](https://sef1002.github.io/em/).

## What it shows

- **Figure 1, one qubit under a drive.** The Bloch sphere (drag to rotate) with the state vector and the drive axis, next to the probability of finding |1⟩. Rabi rate, detuning, T₁ and T₂ are sliders. The undamped Rabi formula is drawn behind the full simulation.
- **Figure 2, a simulated experiment.** Ramsey or spin echo with real, finite-length pulses, shot noise, error bars, a least-squares fit and its residuals. Detuning noise makes Ramsey report T₂\* while the echo recovers T₂. Sample the fringes too coarsely and they alias (the Nyquist limit again).
- **Figure 3, how well can T₂ be measured?** A Monte Carlo study: 80 repeats of the whole experiment per point. Error falls as 1/√N with the number of shots, and depends strongly on how long the delays run.
- **Notes.** Seven short sections that derive everything: Bloch sphere, the equation of motion from the Hamiltonian, T₁ and T₂, Ramsey, echo, shot noise and fitting, and what the model leaves out.

## How it works

| File | Purpose |
|---|---|
| `index.html` | Page, controls and the written notes (MathJax from a CDN) |
| `style.css` | Textbook layout, light and dark |
| `qubit.js` | Physics, no DOM: Bloch equations, exact propagators, RK4, Ramsey/echo sequences, fitting, Monte Carlo |
| `script.js` | Controls and the figures (HiDPI canvas) |
| `test/qubit.test.js` | Checks for the maths |

- Bloch equations: dr/dt = Ω × r with relaxation. Units are µs and rad/µs.
- The sphere animates an RK4 solution; the exact solution (matrix exponential of the affine system) is used to check it, and to build the pulse sequences.
- Fitting is variable projection (for given T and fringe frequency the rest is linear least squares), then Nelder–Mead. Uncertainties come from the Jacobian.
- Quasi-static detuning noise is averaged over a Gaussian by quadrature.

## Run and test

Open `index.html`, or serve the folder:

```
python3 -m http.server
node test/qubit.test.js
```

The tests check: RK4 against the exact solution; the undamped result against the Rabi formula; conservation of the Bloch vector's length; T₁ and T₂ against their closed forms; finite-pulse Ramsey and echo against the textbook formulas; exact parameter recovery from noiseless data; 1/√N scaling of the Monte Carlo error; and that the fit's one-sigma bars cover the truth about 68% of the time.

## Limits

One idealised qubit; exponential (Markovian) decay; perfect readout apart from shot noise; no leakage or drive-amplitude error; Gaussian detuning noise; unweighted least squares.

## Author

Yousef Fayad
