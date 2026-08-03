# Dynamical Analysis of Tipping Cascades in Networks

Code accompanying

> **Remote Tipping: Non-local Initiation and Propagation of Tipping Cascades**
> Ali Shahrabi, Fateme Nikpanjeh, M. Reza Rahimi Tabar, Ulrike Feudel

Every figure in the paper is produced by one script in [`figures/`](figures/), on top of a
single shared package, [`src/TippingCascade.wl`](src/TippingCascade.wl).

This work is a study of networks of bistable *tipping elements*. At moderate coupling (after a first critical coupling threshold) the network tips in a classical
domino cascade starting at the source. Above a second critical coupling it does something
else: the topologically **most distant** node tips first, *remote tipping*, and the cascade then runs *backwards*
towards the source.

Remote tipping separates the place where a warning appears from the place where it is expected.
The critical slowing down that precedes the first transition shows up at the remote node that
actually tips, not at the forced source node, whose own dominant timescale diverges — and whose
variance surges — only much later, when it tips last. Naively one would monitor the source node,
since it is the node whose control parameter is changing; that monitoring fails, because the
network has already tipped elsewhere. Since strong coupling and structural heterogeneity are
common features of critical infrastructure networks, of climate tipping elements coupled through
atmospheric and oceanic circulation, and of geophysical systems, this spatial decoupling of
indicator and transition is a generic vulnerability rather than an artefact of one model.

---

## Contents

* [Model, methods, and their implementation](#model-methods-and-their-implementation)
  * [Local dynamics of a tipping element](#local-dynamics-of-a-tipping-element)
  * [Coupled network](#coupled-network)
  * [Fixed points and linear stability](#fixed-points-and-linear-stability)
  * [Bifurcation branches](#bifurcation-branches)
  * [Critical coupling strengths](#critical-coupling-strengths)
  * [Quasi-static forcing protocol](#quasi-static-forcing-protocol)
  * [Stochastic dynamics and early-warning signals](#stochastic-dynamics-and-early-warning-signals)
  * [Network ensembles](#network-ensembles)
  * [Remote tipping probability and remoteness](#remote-tipping-probability-and-remoteness)
  * [Presentation helpers](#presentation-helpers)
* [Requirements](#requirements)
* [Repository layout](#repository-layout)
* [Which script makes which figure](#which-script-makes-which-figure)
* [Notes on reproducing specific panels](#notes-on-reproducing-specific-panels)
* [Are all the fixed points found?](#are-all-the-fixed-points-found)
* [The two expensive computations](#the-two-expensive-computations)
* [Citation](#citation)

---

## Model, methods, and their implementation

`src/TippingCascade.wl` is one Wolfram Language context with no external dependencies. It
carries the model, the solvers, the network ensembles and the measures; the figure scripts add
nothing but parameter choices and styling. The subsections below state each method as it is used
in the paper together with the functions that implement it.

### Local dynamics of a tipping element

Each node carries a real-valued state variable governed by the normal form of the cusp
catastrophe,

$$\frac{dx}{dt} = -a\,(x-x_0)^3 + b\,(x-x_0) + r ,$$

with control parameter $r$ and offset $x_0$ fixing the position of the fixed points. The element
is bistable for $|r| < r_c$ and monostable otherwise, with

$$r_c = 2\sqrt{(b/3)^3/a} .$$

Throughout, $a = 4$, $b = 1$, $x_0 = 1/2$, so that at $r = 0$ the stable equilibria sit at
$x = 0$ and $x = 1$, and $r_c \simeq 0.19245$. Starting on the lower branch and increasing $r$
quasi-statically, the element tips to the upper branch at the saddle-node bifurcation $r = r_c$
and returns only at $r = -r_c$, closing a hysteresis loop.

These four constants are exported as `$a`, `$b`, `$x0` and `$rc`; nothing in the package
hard-codes them.

### Coupled network

For $N$ interacting tipping elements on a directed network,

$$\frac{dx_i}{dt} = -a\,(x_i-x_0)^3 + b\,(x_i-x_0)
  + \underbrace{r_i + d \sum_{j \neq i} A_{ij}\,x_j}_{\tilde r_i(x_1,\dots,x_N)} ,$$

where $A_{ij} = 1$ if there is a directed link $j \to i$ and $A_{ij} = 0$ otherwise, $d > 0$ is
the coupling strength, and $\tilde r_i$ is the effective control parameter at node $i$. For
$r_i = 0$ the network has the fixed point $x_i^* = 0$ for all $i$. Negative $d$ does not induce
cascades and is not considered.

A single *source* node $s$ is forced: $r_i = r\,\delta_{is}$. A node counts as **tipped** once
$x_i > x_0$ at equilibrium. The set of tipped nodes is $t_p$, and a tipping event is *remote*
when $s \notin t_p$.

* `TippingStateVariables[n]` — the state symbols shared by all of the following.
* `TippingEquations[A, source, d, r]` — the equilibrium conditions $dx_i/dt = 0$.
* `TippingODEs[x, t, A, source, d, r]` — the same right-hand side as a system of ODEs in
  `x[1][t], …, x[n][t]`, with `TippingInitialConditions` for its initial data.

**Index convention.** In the coupling sum above, node $i$ sums over its *in*-neighbours. The
Wolfram function `AdjacencyMatrix[g]` uses the opposite index order — `[[i,j]] == 1` iff the edge
is $i \to j$ — so the coupling term is written throughout as `d Sum_j A[[j,i]] x_j`, that is
`d (Transpose[A] . x)[[i]]`, where `A` is a Wolfram adjacency matrix. Reversing this reverses
every network while leaving the figures superficially plausible, so it is worth a second look
before modifying `rhsList`.

### Fixed points and linear stability

The right-hand side is cubic in every state variable, so $d\mathbf{x}/dt = \mathbf{0}$ is a
square polynomial system of $N$ equations of degree three, solved with `NSolve` and reduced to
its real roots (see [Are all the fixed points found?](#are-all-the-fixed-points-found) below).
Local stability follows from the Jacobian

$$J_{ij} = \left[-3a\,(x_i^*-x_0)^2 + b\right]\delta_{ij} + d\,A_{ij} ,$$

a fixed point being stable when $\mathrm{Re}(\lambda_k) < 0$ for all eigenvalues
$\lambda_k$. The dissipative recovery time is set by the dominant eigenvalue,
$t_{\mathrm{diss}} \sim 1/|\mathrm{Re}(\lambda_{\max})|$, and critical slowing down appears
as $\lambda_{\max} \to 0$ on approach to a saddle-node bifurcation.

* `TippingJacobian[A, source, d, r]` — the matrix above, in the same state variables.
* `TippingFixedPoints[A, source, d, r]` — every real fixed point, grouped into `"Stable"`,
  `"Saddle"` and `"Repelling"`, each with its eigenvalues and, on request, its eigenvectors.
* `CountFixedPoints[A, source, d, r]` — `{allReal, stable, unstable}`; the number of coexisting
  stable states is the quantity shaded in the stability maps.
* `FirstStableState[A, source, d, r]` — the row $\{r, x_1^*, \dots, x_N^*, \lambda_{\max}\}$ for
  the branch continued from the all-untipped state; this is what the state lines and the
  eigenvalue curves follow.
* `DominantEigenvectorWeights[A, source, d, r]` — the squared components $e_i^2$ of the
  normalised eigenvector of $\lambda_{\max}$, summing to one, which resolve *which* node carries
  the slowest timescale at a given $r$.

Two implementation points matter for reproducibility. First, `FirstStableState` and
`DominantEigenvectorWeights` deliberately do not call `TippingFixedPoints`: they scan the
solutions of `NSolve` in order and diagonalise only until the first stable one appears. At weak
coupling the network is nearly decoupled and really does possess tens of thousands of real fixed
points, close to the algebraic maximum $3^N$, so classifying all of them costs minutes per
parameter value. Second, the ordering of `NSolve`'s output depends on how the polynomial system
is written; the term order of the right-hand side and the exact integer coefficients of `A` are
therefore kept fixed, because a mathematically identical rewrite can permute the solution list
and silently change which branch is followed.

### Bifurcation branches

Fixing $d$ and sweeping the source parameter yields the steady states $x_i^*(r)$ that distinguish
a classical cascade, in which all nodes tip together near $r_c$, from a reverse cascade, in which
the nodes tip one after another in reverse topological order as $r$ grows.

* `NodeBranches[A, source, nodes, rValues, d]` — the fixed points over `rValues`, split into
  continuous stable and unstable branches per node and ready for `ListLinePlot`. Several nodes
  cost no more than one, because the system is solved once per $r$.
* `SourceTargetBranches[A, source, target, rValues, d]` — the two-node case, returned
  positionally.

### Critical coupling strengths

For two elements with unidirectional coupling $x_1 \to x_2$ the thresholds are analytic. When the
source tips, its state jumps from $x_A \simeq 0.21$ to $x_B \simeq 1.08$, and the effective
parameter of the target jumps accordingly, giving

$$d_{c1} = \frac{r_c}{x_B} \simeq 0.18 , \qquad d_{c2} = \frac{r_c}{x_A} \simeq 0.91 .$$

Hence three regimes: no cascade for $d < d_{c1}$; a domino cascade for $d_{c1} < d < d_{c2}$, the
source tipping first; and remote tipping for $d > d_{c2}$, where $\tilde r_2 = d\,x_1$ exceeds
$r_c$ while node 1 is still on its lower branch. The same three regimes persist on larger
networks with topology-dependent values — for the ten-node network of Figs. 2–4,
$d_{c1} \simeq 0.18$ and $d_{c2} \simeq 0.6$.

### Quasi-static forcing protocol

Tipping events are located by raising the source parameter in increments of
$\Delta r = 0.005$ and re-equilibrating after every increment, from the all-untipped state
$x_i = 0$; a node has tipped once $x_i > 0.5$.

* `IntegrateToEquilibrium[x, t, A, source, d, r, x0Vector]` integrates with `NDSolve` and returns
  `{finalState, timeReached}`. Equilibrium is declared when $\max_i |dx_i/dt|$ has stayed below
  `"Tolerance"` (default $10^{-3}$) for an uninterrupted interval `"HoldTime"` (default 35 time
  units), enforced by `WhenEvent` with an accumulator. The sustained-interval requirement is not
  cosmetic: at $N = 100$ the trajectory passes through transient plateaux where the derivative is
  briefly small although the system is nowhere near a fixed point, and a bare "stop the first
  time the derivative is small" test then records tipping events that have not happened. It is
  the only criterion offered.
* `FirstTippingEvent[x, t, A, source, d, x0Vector]` performs the sweep — steps of `"DeltaR"`,
  each continued from the previous equilibrium — and stops at the first parameter value where any
  node exceeds `"TippingThreshold"`, returning $r$ together with `{source, tippedNodes}`. This is
  the elementary measurement behind the ensemble statistics.

### Stochastic dynamics and early-warning signals

To study fluctuations, the deterministic system is extended to Langevin form,

$$dx_i = \left[f(x_i) + d\sum_j A_{ij}x_j + r_s(t)\,\delta_{is}\right]dt + \sigma\,dW_i ,$$

with independent Wiener processes $dW_i$ and $\sigma = 0.001$, integrated by the Euler–Maruyama
scheme with $\Delta t = 0.01$ under the linear ramp $r_s(t) = 0.004\,t$ capped at $0.26$. The
temporal variance of each node is computed in a sliding window of 500 steps and averaged over 10
independent realisations.

* `SimulateEulerMaruyama[A, source, d, noise]` — a compiled kernel for the scheme above. The
  noise matrix is supplied by the caller, so a realisation is reproducible from its seed.
* `SlidingVariance[series, window]` — the variance in a centred window, reported at the index of
  the window centre, as `{{index, variance}, …}`.

In the domino regime the variance of the source rises first and anticipates the cascade. In the
reverse-cascade regime the remote node has already tipped long before the variance of the source
surges, which is the sense in which monitoring the forced node fails.

### Network ensembles

Generality is assessed on ensembles of $N = 100$ nodes with mean total degree
$\langle k \rangle \in \{1, 1.5, 2, 2.5, 3, 3.5, 4\}$, 100 independent realisations per parameter
set, and the source drawn uniformly from the root nodes (in-degree zero) so that realisations are
comparable.

* `AcyclicDirectedERGraphs[n, k, count]` — an undirected Erdős–Rényi graph at the wiring
  probability corresponding to $\langle k \rangle$, with every edge oriented from the lower to the
  higher vertex index, which excludes all cycles and hence all feedback loops.
* `DirectedERGraphs[n, k, count]` — each ordered pair wired independently with
  $p = \langle k \rangle/(N-1)$; cycles are present.
* `DirectedWattsStrogatzGraphs[n, p, k, count]` — a directed ring lattice rewired with
  probability $\beta$ (0.1 in the paper): small-world, still fairly homogeneous.
* `DirectedBAGraph[n, c, k]`, `DirectedBAGraphs[n, c, k, count]` — directed preferential
  attachment from a complete seed of `c` vertices, with edges added or removed until the mean
  total degree matches $\langle k \rangle$: broad degree distribution, hubs.
* `SelectRootSource[A]` — draws the source from the root nodes, or reports 0 if the graph has
  none.

### Remote tipping probability and remoteness

Two complementary statistics are taken over each ensemble. The probability of remote tipping,

$$P = \Pr\left[s \notin t_p\right] ,$$

measures how often the first tipping event misses the source. It rises from zero with $d$ and
saturates above the upper threshold, and the transition moves to weaker coupling as connectivity
grows; heterogeneous BA networks tip remotely at the lowest coupling, followed by WS and ER.

How *far* the event lands is the remoteness

$$R = \frac{\displaystyle\min_{v \in t_p} L(s,v)}{L_{\max}} \in [0,1] ,$$

where $L(s,v)$ is the longest-path length from the source to a tipped node and $L_{\max}$ the
longest-path distance to the furthest reachable node in that realisation. Longest paths, rather
than shortest ones, preserve the causal structure of a directed acyclic graph.

* `RemoteTippingProbability[tippingData]` — $P$ with its uncertainty (`MeanAround`) at each
  parameter value, from the output of the first-tipping sweep.
* `LongestPathDistances[A, s]` — $L(s,v)$ for every node in the out-component of $s$; acyclic
  graphs.
* `CyclicLongestPathDistances[A, s]` — the same on the condensation, each strongly connected
  component collapsed to one node, for graphs with cycles.
* `MaxReachableDistance[A, s]` — $L_{\max}$.
* `Remoteness[tippedNodes, outComponent, distances]` — $R$ for one event; it returns 1 when no
  tipped node lies in the out-component of the source.

### Presentation helpers

`$cm` for `ImageSize`; `TeXLabel["x^*_{i}", 12]` for the mathematical axis labels, which
typesets them with built-in Wolfram typesetting and needs no LaTeX installation; `BreakInset` for
axis-break markers; and the shared palettes `$NodeColors`, `$StateLineColors`,
`$StateCountColors` (ordered for `ContourShading` of the stability maps) and `$SnapshotColors`.

---

## Requirements

* **Wolfram Engine 13 or later**
* `wolframscript` on your `PATH`.

Two Wolfram *resource functions* are downloaded on first use (an internet connection is needed
once): `FindLongestPath` and `CondenseGraph`, both only for the remoteness measure of Fig. 5.

Run a script from inside `figures/`:

```
cd figures
wolframscript -file Fig2_TenNode_ReverseCascade.wls
```

Each script resolves its own location, reads from `../data/`, and writes PDFs to `../output/`.

---

## Repository layout

```
src/TippingCascade.wl     the model, the solvers, the network generators, the measures
figures/*.wls             one script per figure; each writes its panels separately
output/                   generated figures
data/                     inputs and cached intermediates
```

---

## Which script makes which figure

| Figure | Script |
|---|---|
| **Fig. 1** a–c | `Fig1_TwoNode_CuspPatterns.wls` |
| **Fig. 2** a–g | `Fig2_TenNode_ReverseCascade.wls` |
| **Fig. 3a** | `Fig3a_StabilityMap.wls` |
| **Fig. 3b–d** | `Fig3bcd_StateLines_CriticalSlowingDown.wls` |
| **Fig. 4** a–d | `Fig4_EarlyWarningSignals.wls` |
| **Fig. 5**, step 1 — network ensembles | `Fig5_step1_NetworkEnsembles.wls` |
| **Fig. 5**, step 2 — first-tipping sweep | `Fig5_step2_FirstTippingSweep.wls` |
| **Fig. 5** a–c | `Fig5_step3_TopologyScaling.wls` |
| **Fig. S3** | `FigS3_TwoNode_StabilityMap.wls` |
| Companion — ten-node cusp patterns | `Fig1_Companion_TenNode_CuspPatterns.wls` |
| Companion — dominant eigenvector weights | `Fig3_extra_DominantEigenvectorBars.wls` |

---

## Notes on reproducing specific panels

**The refined $r_1$ grid of Fig. 3.** $\lambda_{\max}$ returns towards zero only in a very narrow
neighbourhood of each fold, so a uniform grid coarse enough to be cheap misses the seven peaks
of Fig. 3d entirely. The script therefore uses a uniform base grid plus a cluster of extra
points around each of the seven known critical values of $r_1$. A plain fine uniform grid works
fine too — set `useRefinedGrid = False`; panels (b) and (c) are indistinguishable, and in (d) the
peaks are simply clipped short of zero.

**Fig. 1c was made with $d = 2.7$, not $d = 1.4$.** The published caption says $d = 1.4$; the
published panel is $d = 2.7$, and that is what the script reproduces. The figure itself settles
it: node 2 tips at $r_1 \approx 0.113$, where the lower branch of node 1 sits at
$x_1 \approx 0.0697$, and the remote-tipping condition $d\,x_1 = r_c$ gives
$d = 0.19245/0.0697 \approx 2.76$. With $d = 1.4$ the transition would fall near
$r_1 \approx 0.155$. Change `dRemote` in the script to see it.

**Axis ranges in the two stability maps.** In the published Fig. 3a and Fig. S3 the vertical axis
carries relabelled ticks: the data was clipped and the bottom tick renamed, so the printed $d$
values understate the true coupling at the lower end of the axis, and one guide line sits at a
coupling that was not the one used elsewhere in the figure. These scripts plot the full computed
range with honest tick labels instead, and draw the guide lines at the coupling actually used.

**Legends.** The published figures build every legend by hand out of `Graphics` primitives placed
at tuned `Scaled` coordinates. That construction does not survive head-less rendering reliably,
so these scripts use the built-in `LineLegend` / `SwatchLegend` / `PointLegend` instead; the
original hand-built code is kept verbatim in a comment next to each one, if the published styling
is wanted back. The same applies to the axis-break markers of Fig. S3, which are available
through `BreakInset` but switched off by default (`useAxisBreaks`).

---

## Are all the fixed points found?

Yes, and for a specific reason worth stating.

The right-hand side is a **cubic polynomial** in every state variable, so the equilibrium
condition $d\mathbf{x}/dt = \mathbf{0}$ is a square polynomial system of $N$ equations of degree
three, with at most $3^N$ solutions in $\mathbb{C}^N$. `NSolve` treats such a system by
**numerical algebraic elimination**, not by local iteration from a starting guess: it returns the
complete solution set, and the code simply retains the real roots. The number of coexisting
stable states reported in the stability maps is therefore exhaustive and does not depend on any
initial condition. (At weak coupling the network is nearly decoupled and really does have tens of
thousands of real fixed points, close to the algebraic maximum — which is why the weak-coupling
sweep is the slowest of the cheap ones.)

**If this code is adapted to different local dynamics, that guarantee is the first thing that may
be lost.** For non-polynomial $f(x)$ — exponential, trigonometric, piecewise — `NSolve` can
return only part of the solution set. A different strategy (`FindRoot` from many seeds, homotopy
continuation, interval methods) and an explicit completeness argument are then required.

---

## The two expensive computations

**Fig. 3a — the ten-node stability map.** A $1001 \times 1001$ grid in $(r_1, d)$; each grid point
is a complete solution of a ten-dimensional cubic polynomial system, 0.2–0.5 s each. That is
1,002,001 solves, of the order of a day of wall-clock time on many cores. Set
`generateData = True` in `Fig3a_StabilityMap.wls` to redo it — and reduce `gridPoints` to about
120 first, which gives a perfectly readable map in twenty minutes.

**Fig. 5 — the first-tipping sweep over network ensembles.** 4 topologies × up to 7 mean degrees
× 100 networks of 100 nodes × 101 coupling strengths, each requiring a quasi-static sweep in $r$
with a full re-equilibration of a 100-dimensional stiff system at every step. Roughly a
CPU-week. `Fig5_step2_FirstTippingSweep.wls` is the complete, runnable script; trim its `jobs`
list before starting.

---

## Citation

Any use of the code or the material in this repository should cite the paper:

> A. Shahrabi, F. Nikpanjeh, M. R. Rahimi Tabar, and U. Feudel,
> *Remote Tipping: Non-local Initiation and Propagation of Tipping Cascades*, ... (...).

```bibtex
@article{RemoteTipping,
  author  = {Shahrabi, Ali and Nikpanjeh, Fateme and Rahimi Tabar, M. Reza and Feudel, Ulrike},
  title   = {Remote Tipping: Non-local Initiation and Propagation of Tipping Cascades},
  journal = {...},
  volume  = {...},
  pages   = {...},
  year    = {...},
  doi     = {...}
}
```
