<div align="center">

![River Advection Simulation](https://capsule-render.vercel.app/api?type=waving&color=0:52233F,45:E78DB9,85:F4A9D0,100:FCE4F3&height=230&section=header&text=River%20Advection%20Simulation&fontSize=36&fontColor=FFFFFF&animation=fadeIn&fontAlignY=35&desc=Numerical%20Modeling%20and%20Scientific%20Computing&descAlignY=58&descSize=16)

![Scientific computing](https://readme-typing-svg.demolab.com?font=Fira+Code&size=19&pause=1800&color=E78DB9&center=true&vCenter=true&width=700&lines=Where+physics+meets+computation;Mathematical+Modeling;Numerical+Simulation+with+Python)

![Python](https://img.shields.io/badge/Python-F4A9D0?style=for-the-badge&logo=python&logoColor=52233F)
![NumPy](https://img.shields.io/badge/NumPy-FCE4F3?style=for-the-badge&logo=numpy&logoColor=52233F)
![SciPy](https://img.shields.io/badge/SciPy-F4A9D0?style=for-the-badge&logo=scipy&logoColor=52233F)
![Matplotlib](https://img.shields.io/badge/Matplotlib-D4A574?style=for-the-badge)
![Pandas](https://img.shields.io/badge/Pandas-087F5B?style=for-the-badge&logo=pandas&logoColor=white)

[![Open in Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/Sescarraga/river-advection-simulation/blob/main/transporte_colab.ipynb)
[![Report](https://img.shields.io/badge/Technical_Report-E78DB9?style=for-the-badge)](Informe.pdf)
[![Poster](https://img.shields.io/badge/Scientific_Poster-087F5B?style=for-the-badge)](Poster.pdf)

</div>

## 🫧 Project Overview

How accurately can a simulation predict when a tracer pulse will peak at a downstream monitoring station?

We simulated a 1 km river with spatially varying flow velocity. At the 600 m station, our finest grid predicted the peak time within **0.19 seconds** of the reference solution, yet underestimated the peak concentration by **4.08%**.

## 🌊 Simulation Results

[![Case B. Tracer concentration along the river and at the 600 m monitoring station for two grid resolutions and the reference solution.](caso_B.png)](caso_B.pdf)

*Left — concentration along the river at 420 s. Right — readings over time at the 600 m station. Click the figure to open the PDF.*

The black curve shows the reference solution. Increasing the grid from 100 to 800 intervals brings the peak closer to the reference. The model neglects physical dispersion, so the smoothing illustrates numerical diffusion.

### ✧ Key Findings

| Metric | Result |
|---|---:|
| Grid resolutions tested | 7 |
| Finest grid | 3,200 intervals |
| Observed order in Case A | 0.971 |
| Reference peak time in Case B | 374.371 s |
| Numerical peak time in Case B | 374.557 s |
| Peak concentration in Case B | 0.9592 mg/L |
| Reference peak concentration | 1 mg/L |

## 🔮 Mathematical Model

The one-dimensional advection equation describes how the river carries the tracer downstream.

```math
\frac{\partial u}{\partial t}+a(x)\frac{\partial u}{\partial x}=0
```

| Variable | Description |
|---|---|
| *u(x, t)* | Tracer concentration (mg/L) |
| *a(x)* | Flow velocity (m/s) |
| *x* | Distance from the inlet (m) |
| *t* | Time (s) |
| *Q* | Volumetric flow rate (m³/s) |
| *A(x)* | Cross-sectional area (m²) |

At constant discharge, water flows more slowly through wider cross sections of greater area.

```math
Q=A(x)a(x),\qquad a(x)=\frac{Q}{A(x)}
```

Clean water enters the upstream boundary. The initial pulse is centered at 200 m.

```math
u(x,0)=\max\left(0,1-\left(\frac{x-200}{100}\right)^2\right)^4
```

[View river geometry and velocity profiles](geometria.pdf)

## 🪄 Numerical Method

For positive flow velocities, the first-order upwind scheme uses the upstream neighbor.

```math
u_j^{n+1}=u_j^n-\nu_j\left(u_j^n-u_{j-1}^n\right)
```

The local Courant number measures the fraction of a grid cell traveled in a single time step.

```math
\nu_j=\frac{a(x_j)\Delta t}{\Delta x}
```

The CFL condition keeps each update a weighted average of two neighboring values.

```math
0\leq\nu_j\leq1
```

## 🧪 Numerical Experiments

| Experiment | Question | Results |
|---|---|---|
| A · Affine velocity | Does the scheme converge at first order against an exact solution? | [CSV](caso_A.csv) · [Figure](caso_A.pdf) |
| B · Slow-flow region | How do grid resolution and numerical diffusion affect the peak? | [CSV](caso_B.csv) · [Figure](caso_B.pdf) |
| CFL sensitivity | How does the maximum error change at fixed spatial resolution? | [CSV](sensibilidad.csv) |

### Convergence in Case A

| Intervals | Spatial step (m) | Maximum error (mg/L) | Order |
|---:|---:|---:|---:|
| 50 | 20 | 0.47566 | — |
| 100 | 10 | 0.34037 | 0.483 |
| 200 | 5 | 0.21698 | 0.650 |
| 400 | 2.5 | 0.12460 | 0.800 |
| 800 | 1.25 | 0.06725 | 0.890 |
| 1600 | 0.625 | 0.03499 | 0.943 |
| 3200 | 0.3125 | 0.01785 | 0.971 |

For maximum errors on two successive grids, the observed order is

```math
p=\log_2\left(\frac{E_h}{E_{h/2}}\right)
```

The observed order approaches one as the spatial step decreases, consistent with first-order convergence.

## 🚀 Getting Started

Open the [notebook](transporte_colab.ipynb) in Colab or run the [Python script](transporte.py) from the repository root.

```bash
python -m pip install numpy scipy matplotlib
python transporte.py
```

The script writes new CSV tables and PDF figures to a local `resultados/` directory. The original results linked above are stored in the repository root.

## 🎓 Authors

**Santiago Escárraga Vallejo & Vanessa Osorio Agudelo**  
Numerical Analysis · Universidad Nacional de Colombia, Manizales · 2026-II

The notebook, report and poster are in Spanish.

[LinkedIn](https://www.linkedin.com/in/sescarraga) · [GitHub](https://github.com/Sescarraga) · [Kaggle](https://www.kaggle.com/sescarraga)

![Footer](https://capsule-render.vercel.app/api?type=waving&color=0:52233F,50:F4A9D0,100:FCE4F3&height=110&section=footer)
