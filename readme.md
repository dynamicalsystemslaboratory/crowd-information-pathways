# crowd-information-pathways

[![Julia](https://img.shields.io/badge/Julia-1.12-9558B2?style=flat&logo=julia)](https://julialang.org)
[![Paper](https://img.shields.io/badge/Paper-PNAS_In_Preparation-blue)](https://github.com/dynamicalsystemslaboratory/crowd-information-pathways)

This repository contains the data processing scripts, network analysis tools, and statistical analysis pipeline for the paper:

> **Simulated visual impairment reorganizes information pathways in a moving crowd**\
> Michael Napoli\*, Fabiana Sofia Ricci\*, John-Ross Rizzo, and Maurizio Porfiri\
> New York University\
> *M.N. and F.S.R. contributed equally to this work.

---

## Overview

Following a moving crowd requires individuals to collect, interpret, and act on rapidly changing behavioral information from the group. Visual impairment (VI) further complicates this process by reducing a pedestrian's capacity to form visual connections with other members of the crowd. This repository provides tools to analyze a within-participant virtual reality (VR) experiment in which $M=63$ participants physically followed the same crowd of $N=24$ virtual agents under normal vision (w/o VI) and simulated severe glaucoma-related VI (w/ VI). Participant trajectories are filtered to extract walking speed, and the visual connections between the participant and the crowd are organized into a directed visual network. By modeling information transmission as random walks on this network with omission probability $\alpha$, this codebase quantifies the potential sources of movement cues reaching the participant (absorption entropy) and the potential recipients of cues originating from crowd members (emission entropy).

---

## Repository Structure

```text
crowd-information-pathways/
├── args.jl                         # Shared packages, plot defaults, folder helpers & significance markers
├── proc.jl                         # Trajectory processing: outlier patching, low-pass, notch & Hill-function filter selection
├── prob.jl                         # Shannon entropy, Kullback-Leibler & Jensen-Shannon divergence
├── paths.jl                        # Simple path enumeration, path probabilities (Eq. 1), entropy & source/sink detection
├── visual.jl                       # Animation helpers for agent positions and headings
├── 1-process/                      # Raw experiment processing & filter calibration
│   ├── process-1-organize.ipynb    # Import raw recordings, patch outliers, align to crowd frame & save transformed data
│   ├── process-2-lowpass.ipynb     # Low-pass filter strength selection via signal-to-noise ratio
│   └── process-3-notched.ipynb     # Notch filter strength selection & reconstruction of filtered time series
├── 2-results/                      # Statistical analysis & figure generation
│   ├── results-figure3.ipynb       # Walking speed (H1) and position relative to the crowd centroid
│   ├── results-figure4.ipynb       # Visual degree, visual-neighbor degree, agent identity & bearing angle (H2)
│   ├── results-figure5.ipynb       # Participant absorption entropy across the omission probability (H3)
│   └── results-figure6.ipynb       # Average emission entropy across the virtual crowd (H3)
└── README.md                       # Repository documentation
```

---

## Computational Framework

* Kinematics: The $i$-th member of the crowd has instantaneous position $\mathbf{x}_i(t) = (x_i(t), y_i(t))$, velocity $\mathbf{v}_i(t) = (\dot{x}_i(t), \dot{y}_i(t))$, and speed $s_i(t) = \lVert \mathbf{v}_i(t) \rVert$. Participant variables are denoted by subscript $0$. Recordings are sampled at $90$ Hz, and time-averaged quantities, such as $\bar{s}_0 = \frac{1}{T}\sum_{k=1}^{T} s_0(t_k)$, are computed over the $T=1{,}351$ sampling times $\{t_k\}_{k=1}^{T} \subset [5, 20]$ s, after the initial transient. Speeds are extracted from velocity time series smoothed with Gaussian low-pass and notch filters, whose strengths are selected by fitting a Hill function to the signal-to-noise ratio.
* Visual Network: Let $A$ be the adjacency matrix describing visual connections between the $N+1$ crowd members (one participant and $N$ virtual agents), where $a_{i,j} = 1$ if individual $j$ (the information source) is visible from individual $i$ (the information sink). The crowd-only network $B$ is fixed across trials, and the participant is appended through the connectivity vector $\mathbf{a}_0 \in \{0,1\}^N$: $$A = \begin{bmatrix} 0 & \mathbf{a}_0^\intercal \\ \mathbf{0} & B \end{bmatrix}.$$ The out-degree (visual degree) of individual $i$ is $\kappa_i = \sum_{j=0}^{N} a_{i,j}$, and the average visual-neighbor degree of the participant is $\kappa_0^{(vn)} = \frac{1}{\kappa_0}\sum_{j=0}^{N} a_{0,j}\kappa_j$. The bearing angle from $i$ to $j$ is $\beta_{i,j}(t_k) = \psi_{i,j}(t_k) - \varphi_i(t_k)$, where $\varphi_i$ is the heading of $i$ and $\psi_{i,j}$ is the direction of $j$ as seen from $i$.
* Random Walks: Let $\ell_{i,j}^{(k)} \in \mathcal{L}_{i,j}$ denote the $k$-th simple path (of $|\mathcal{L}_{i,j}|$ total paths) extending from information sink $i$ to information source $j$. All simple paths are enumerated explicitly by depth-first search, and the probability that a random walk passes information along the $k$-th path is $$P_{i,j}^{(k)} = \alpha^{\mathbb{I}(\kappa_j > 0)} \prod_{q \in \ell_{i,j}^{(k)} \setminus \{j\}} \frac{1-\alpha}{\kappa_q - \delta\kappa_q},$$ where $\alpha$ is the omission probability, $\delta\kappa_q$ excludes nodes already visited in the walk, and $\mathbb{I}$ is the indicator function. The probability that information extends from $j$ to $i$ is $P_{i,j} = \sum_{k=1}^{|\mathcal{L}_{i,j}|} P_{i,j}^{(k)}$.
* Absorption and Emission Entropy: The absorption entropy of individual $i$ is the Shannon entropy of its source distribution, $$H_i^{(a)} = -\sum_{j=0}^{N} P_{i,j} \log_2 P_{i,j}.$$ Performing the same computation on the information network, $A^\intercal$, yields the emission entropy, $H_i^{(e)}$, and its average across the virtual crowd, $H^{(e)} = \frac{1}{N}\sum_{i=1}^{N} H_i^{(e)}$. The crowd-only reference, $H^{(e)}_{\text{crowd}}$, is computed on $B$ alone.
* Statistical Testing: Paired comparisons (simulated VI minus normal vision) use paired $t$-tests or Wilcoxon signed-rank tests, with Shapiro-Wilk tests for normality. $P$-values are adjusted with the Bonferroni method within families of related tests, set by the factor `m` at the top of each results notebook: visual-network measures ($m=4$), the absorption-entropy sweep ($m=101$), and emission entropy ($m=4$). Walking speed is a single test ($m=1$).

---

## Prerequisites and Installation

* Requirements: Julia `v1.12` or higher, with Jupyter and the IJulia kernel for running the notebooks.
* Julia packages: `Plots`, `Measures`, `LaTeXStrings`, `CSV`, `DataFrames`, `StatsBase`, `StatsPlots`, `HypothesisTests`, `MixedModels`, `CategoricalArrays`, `Distributions`, `DSP`, `DelimitedFiles`, `ProgressMeter`, `Optim`, `ThreadsX`, `Graphs`, and `LazySets`.
* External dependency: `proc.jl` includes `../four/power.jl`, which provides the `Fourier`, `ComplexFourier`, and `PowerSpectrum` routines used by the filters. This file must be placed in a sibling folder named `four/`.
* Data: Experiment data is not included in this repository. The notebooks expect it at `~/prog/crowd-network-data/experiments/`, with raw recordings in `raw/` and the visual adjacency matrices (extracted with the backbone filtering method described in the Supporting Information) in `network/visual/`. Update the `base` variable at the top of each notebook to point to your own data folder. Figures are saved to the `figurefolder` set in `args.jl`.
* Notation in code: the notebooks use `n` for the number of virtual agents ($N$ in the paper) and `N` for the number of retained trials ($M$ in the paper). Condition index `j = 1` is normal vision (w/o VI) and `j = 2` is simulated VI (w/ VI).
* Filter sweeps and path probability calculations are multi-threaded, so start Julia with several threads (e.g., `julia --threads=auto`).

---

## Reproducing Paper Results

* All folders and their contents are labeled with indices denoting the order of execution when reproducing results reported in the paper. More detailed discussion is below.

1. Experiment processing (`1-process/`)

    1. `process-1-organize.ipynb`: Import the raw recordings and visual adjacency matrices, patch outliers in the participant velocity, and rotate all trajectories into the crowd frame. Saves the transformed agent and participant data, the crowd-only network $B$, the participant connectivity vectors $\mathbf{a}_0$, and the discard pile of faulty recordings to the `transform/` data folder.
    2. `process-2-lowpass.ipynb`: Sweep the low-pass filter width and fit a Hill function to the signal-to-noise ratio of the heading, speed, and velocity time series. Saves the global and per-trial low-pass filter strengths.
    3. `process-3-notched.ipynb`: Using the low-pass filter strengths from step $2$, sweep the notch filter width on the differenced time series and select its strength in the same way. Saves the notch filter strengths and the final filtered participant time series.
    * The save blocks at the end of each notebook are wrapped in `if false`; set them to `true` to write new data.

2. Results and figures (`2-results/`)

    1. `results-figure3.ipynb`: Compare the time-averaged walking speed, $\bar{s}_0$, between viewing conditions (H1), and plot the participant's position relative to the crowd centroid.
        * Creates Figure 3 in the main text.
    2. `results-figure4.ipynb`: Compare the visual degree, $\kappa_0$, and the average visual-neighbor degree, $\kappa_0^{(vn)}$, between viewing conditions (H2). Also compare the empirical probability of a retained visual connection to each agent, $P(a_{0,i})$, and the average bearing angle, $\bar{\beta}_0$.
        * Creates Figure 4 in the main text.
    3. `results-figure5.ipynb`: Compute the participant absorption entropy, $H_0^{(a)}(\alpha)$, across $\alpha \in [0,1]$ ($101$ points) and test for differences between viewing conditions at each $\alpha$ (H3). Compares conditions at $\alpha=0$ and $\alpha=0.3$, and the connection strengths, $P_{0,i}$, at the peak of the trend.
        * Creates Figure 5 in the main text.
    4. `results-figure6.ipynb`: Compute the average emission entropy across the virtual crowd, $H^{(e)}(\alpha)$, across $\alpha \in [0,1]$, compare each viewing condition with the crowd-only reference, $H^{(e)}_{\text{crowd}}$, and compare conditions at $\alpha=0$ and at the peak, $\alpha=0.32$ (H3).
        * Creates Figure 6 in the main text.
