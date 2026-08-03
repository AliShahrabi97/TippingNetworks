(* ::Package:: *)

(* ::Title:: *)
(*TippingCascade`*)

(* ==================================================================
   TippingCascade.wl
   ------------------------------------------------------------------
   Shared code for

     "Remote Tipping: Non-local Initiation and Propagation of
      Tipping Cascades"
     A. Shahrabi, F. Nikpanjeh, M. R. Rahimi Tabar, U. Feudel

   Every figure script in ../figures loads this package; nothing else
   is required beyond a stock Wolfram Engine (no MaTeX, no LaTeX, no
   Mathematica front end).

   ------------------------------------------------------------------
   MODEL
   ------------------------------------------------------------------
   Each node carries the normal form of the cusp catastrophe, coupled
   linearly along a directed network:

       dx_i/dt = -a (x_i - x0)^3 + b (x_i - x0) + r_i
                 + d Sum_j A_ij x_j

   with a = 4, b = 1, x0 = 1/2, so that an isolated node is bistable
   for |r| < r_c with

       r_c = 2 Sqrt[(b/3)^3 / a] ~= 0.19245

   and has stable states near x = 0 and x = 1 at r = 0.

   Only the source node s is forced: r_i = r for i == s and 0 otherwise.

   ------------------------------------------------------------------
   ADJACENCY CONVENTION  (read this before touching the equations)
   ------------------------------------------------------------------
   The paper writes A_ij = 1 iff there is a directed link j -> i, i.e.
   the coupling sum for node i runs over its IN-neighbours.

   Mathematica's AdjacencyMatrix[g] uses the opposite index order:
   AdjacencyMatrix[g][[i, j]] == 1 iff there is an edge i -> j.

   Therefore, everywhere in this package, the coupling term for node i
   is written as

       d Sum_j  A[[j, i]] x_j        ( == d (Transpose[A] . x)[[i]] )

   where A is a Mathematica AdjacencyMatrix.  The draft notebooks wrote
   this three different ways -- A[[j,i]], Transpose[A][[i,j]], and a
   shifted form  d Sum_j A[[j,i]] (x_j - x0) + d Sum_j A[[j,i]] Sqrt[b/a]
   (identical because Sqrt[b/a] == Sqrt[1/4] == x0) -- all of which are
   the same expression.  They are unified here.

   ------------------------------------------------------------------
   COMPLETENESS OF THE NUMERICAL FIXED POINTS
   ------------------------------------------------------------------
   The right-hand side is a cubic polynomial in every state variable,
   so the equilibrium condition is a square polynomial system of n
   equations of degree three (at most 3^n solutions in C^n).  NSolve
   handles such a system by numerical algebraic elimination, NOT by
   local iteration from a starting guess: the full solution set is
   returned and we simply retain the real roots.  Consequently, the
   "number of stable fixed points" reported here is exhaustive and does
   not depend on any initial condition.

   If you adapt this code to non-polynomial local dynamics (exponential,
   trigonometric, piecewise, ...), that guarantee is lost.  NSolve will
   then either refuse the system or return only some roots, and you must
   either supply your own root-finding strategy (e.g. FindRoot from many
   seeds, homotopy continuation, interval methods) or verify complete-
   ness by other means.
   ================================================================== *)


BeginPackage["TippingCascade`"];


(* ---------------- model constants ---------------- *)

$a::usage        = "$a is the cubic coefficient of the local dynamics (4).";
$b::usage        = "$b is the linear coefficient of the local dynamics (1).";
$x0::usage       = "$x0 is the offset of the local potential (1/2).";
$rc::usage       = "$rc is the saddle-node threshold of an isolated node, 2 Sqrt[($b/3)^3/$a] ~= 0.19245.";

(* ---------------- equations ---------------- *)

TippingStateVariables::usage =
  "TippingStateVariables[n] gives the list of n internal state symbols used by \
TippingEquations, TippingJacobian and TippingFixedPoints.";

TippingEquations::usage =
  "TippingEquations[A, source, d, r] gives the fixed-point equations (lhs == 0) of the \
coupled cusp network with adjacency matrix A, coupling strength d and forcing r applied \
to node `source` (an integer, or a list of integers).";

TippingJacobian::usage =
  "TippingJacobian[A, source, d, r] gives the Jacobian matrix of the right-hand side of \
the coupled cusp network, in the same state variables as TippingEquations.";

(* ---------------- fixed points and stability ---------------- *)

TippingFixedPoints::usage =
  "TippingFixedPoints[A, source, d, r] returns an Association grouping every real fixed \
point into \"Stable\", \"Saddle\" and \"Repelling\".  Each entry is \
<|\"State\" -> {x1,...,xn}, \"Eigenvalues\" -> {...}, \"Eigenvectors\" -> {...}|> where the \
eigenvalues are the real parts of the Jacobian spectrum.  Option \"Eigenvectors\" -> True \
also computes the eigenvectors (off by default; they roughly double the cost).";

CountFixedPoints::usage =
  "CountFixedPoints[A, source, d, r] returns {allReal, stable, unstable} counts of the \
real fixed points.  This is the quantity plotted in the stability maps.";

DominantEigenvectorWeights::usage =
  "DominantEigenvectorWeights[A, source, d, r] returns {e_1^2, ..., e_n^2}, the squared \
components of the normalised eigenvector belonging to the dominant (rightmost) eigenvalue \
of the Jacobian at the followed stable fixed point.  The components sum to 1, so the vector \
says how the system's slowest mode is distributed over the nodes -- which node dominates \
the long-time response.";

FirstStableState::usage =
  "FirstStableState[A, source, d, r] returns the flat row {r, x1, ..., xn, lambdaMax} for \
the first stable fixed point found at that r (the branch continued from x ~ 0), or the row \
padded with Missing[\"NoStableFixedPoint\"] if there is none.";

(* ---------------- branch extraction ---------------- *)

NodeBranches::usage =
  "NodeBranches[A, source, nodes, rValues, d] traces the fixed points of the network over \
rValues and returns an Association  node -> {unstableBranches, stableBranches}  for each \
node in `nodes`.  Each branch is a list of {r, x} points ready for ListLinePlot.  Branches \
are found by splitting the r axis into maximal intervals over which the number of distinct \
fixed point values is constant, and sorting the values inside each interval.  The whole \
system is solved once, so asking for many nodes costs no more than asking for one.";

SourceTargetBranches::usage =
  "SourceTargetBranches[A, source, target, rValues, d] is NodeBranches for the two nodes \
{source, target}, returned positionally as\n\
  {{unstableBranchesOfSource, stableBranchesOfSource},\n\
   {unstableBranchesOfTarget, stableBranchesOfTarget}}.";

(* ---------------- time integration ---------------- *)

TippingODEs::usage =
  "TippingODEs[x, t, A, source, d, r] gives the system of ODEs (in the indexed functions \
x[1][t], ..., x[n][t]) for the coupled cusp network.";

TippingInitialConditions::usage =
  "TippingInitialConditions[x, t0, x0Vector] gives the initial-condition equations \
x[i][t0] == x0Vector[[i]].";

IntegrateToEquilibrium::usage =
  "IntegrateToEquilibrium[x, t, A, source, d, r, x0Vector] integrates the network from \
x0Vector until it has been at rest for a sustained interval, and returns \
{finalState, timeReached}.  Options: \"Tolerance\" (default 0.001) is the bound on \
Max[Abs[dx/dt]] that counts as 'at rest', \"HoldTime\" (default 35) is how long that bound \
must hold before integration stops, \"MaxTime\" (default 2500) is a hard cut-off.";

FirstTippingEvent::usage =
  "FirstTippingEvent[x, t, A, source, d, x0Vector] raises the forcing on the source node \
in steps of \"DeltaR\" (default 0.005), re-equilibrating after every step, and stops at \
the first parameter value where any node exceeds \"TippingThreshold\" (default 0.5).  \
Returns {rAtTipping, {source, tippedNodes}}.  Also accepts the options of \
IntegrateToEquilibrium.";

SimulateEulerMaruyama::usage =
  "SimulateEulerMaruyama[A, source, d, noise] integrates the network with additive white \
noise using the Euler-Maruyama scheme under the linear forcing ramp r(t) = rate t, capped \
at \"RampMax\".  `noise` is a nSteps x n matrix of standard normal variates (supply it \
explicitly so runs are reproducible).  Returns the (nSteps+1) x n trajectory.  Options: \
\"NoiseAmplitude\" (0.001), \"TimeStep\" (0.01), \"RampRate\" (0.004), \"RampMax\" (0.26), \
\"InitialState\" (all zeros).";

SlidingVariance::usage =
  "SlidingVariance[series, window] gives the variance of `series` in a centred sliding \
window of `window` samples, together with the index of each window centre, as \
{{index, variance}, ...}.";

(* ---------------- example networks ---------------- *)

TwoNodeExampleGraph::usage =
  "TwoNodeExampleGraph[] is the two-element network of Example 1 / Fig. 1: 1 -> 2.";

TenNodeExampleGraph::usage =
  "TenNodeExampleGraph[] is the ten-element directed network of Example 2, used in \
Figs. 2, 3 and 4.  Node 1 is the source.  (Vertices are relabelled so that the source, \
which is node 5 in the raw edge list, becomes node 1 and the ordering follows the \
topological layers.)";

TenNodeRawExampleGraph::usage =
  "TenNodeRawExampleGraph[] is the same network as TenNodeExampleGraph[] but with the \
original vertex labels, in which the source is node 5.  Used by the 10-D cusp-pattern \
companion script.";

(* ---------------- random network ensembles ---------------- *)

DirectedERGraphs::usage =
  "DirectedERGraphs[n, k, count] gives `count` directed Erdos-Renyi graphs on n vertices \
with mean total degree k (each ordered pair wired independently with p = k/(n-1)).";

AcyclicDirectedERGraphs::usage =
  "AcyclicDirectedERGraphs[n, k, count] gives `count` directed acyclic Erdos-Renyi graphs \
on n vertices with mean total degree k: an undirected G(n, 2k/(n-1)) is drawn and every \
edge is oriented from the lower to the higher vertex index, which excludes all cycles.";

DirectedWattsStrogatzGraphs::usage =
  "DirectedWattsStrogatzGraphs[n, p, k, count] gives `count` directed Watts-Strogatz \
graphs on n vertices with mean total degree k and rewiring probability p, following the \
construction used in the paper (a directed ring lattice thinned to k n edges, then p n \
edges rewired to random pairs).";

DirectedBAGraph::usage =
  "DirectedBAGraph[n, c, k] grows a directed Barabasi-Albert graph on n vertices from a \
directed complete seed of c vertices by preferential attachment, then adds or removes \
edges until the mean total degree is as close to k as possible.";

DirectedBAGraphs::usage =
  "DirectedBAGraphs[n, c, k, count] gives `count` independent DirectedBAGraph[n, c, k].";

SelectRootSource::usage =
  "SelectRootSource[A] returns {A, s} where s is drawn uniformly from the root nodes of A \
(in-degree 0 and out-degree > 0), or 0 if the graph has none.";

(* ---------------- measures ---------------- *)

RemoteTippingProbability::usage =
  "RemoteTippingProbability[tippingData] gives, for each parameter value, the MeanAround \
of the indicator that the source node is NOT among the tipped nodes.  `tippingData` is the \
{parameter, realisation} nested list produced by the first-tipping sweep, whose entries are \
{rAtTipping, {source, tippedNodes}}.";

LongestPathDistances::usage =
  "LongestPathDistances[A, s] returns {A, s, <|v -> L(s,v)|>} for every v in the out-\
component of s, where L is the longest-path length.  Requires an acyclic graph.";

CyclicLongestPathDistances::usage =
  "CyclicLongestPathDistances[A, s] is the counterpart of LongestPathDistances for graphs \
that contain cycles: distances are measured on the condensation (each strongly connected \
component collapsed to a single node).";

MaxReachableDistance::usage =
  "MaxReachableDistance[A, s] returns {A, s, Lmax}, the longest-path distance from s to \
the furthest node it can reach.";

Remoteness::usage =
  "Remoteness[tippedNodes, outComponent, distances] gives the remoteness R of a tipping \
event: the smallest longest-path distance from the source to any tipped node, normalised \
by the largest distance from the source to any reachable node.  Returns 1 if no tipped \
node lies in the out-component.";

(* ---------------- presentation helpers ---------------- *)

$cm::usage = "$cm is the number of printer's points in a centimetre, for ImageSize -> 8 $cm.";

TeXLabel::usage =
  "TeXLabel[\"r_1\"] (optionally TeXLabel[\"r_1\", fontSize]) typesets one of the axis \
labels used in the paper's figures with built-in Wolfram typesetting.  It replaces the \
MaTeX calls of the draft notebooks, so that no LaTeX installation is needed.  Unknown \
strings are returned styled but otherwise verbatim.";

BreakInset::usage =
  "BreakInset[position, size, gap, axis] gives an axis-break marker (two short parallel \
strokes on a white background) as an Inset.  axis = 1 breaks a vertical axis, axis = 2 a \
horizontal one.  Note that hand-placed insets like this one do not always survive head-less \
rendering; the figure scripts keep them behind a switch.";

$NodeColors::usage =
  "$NodeColors is the 10-colour palette used for nodes 1..10 in Figs. 3 and 4.";

$StateLineColors::usage =
  "$StateLineColors is the 10-colour palette used for the state lines x_i^*(r) in Fig. 3 \
(nodes that tip together share a colour).";

$StateCountColors::usage =
  "$StateCountColors is the 8-colour palette used to shade the stability maps by the \
number of coexisting stable states.";

$SnapshotColors::usage =
  "$SnapshotColors is the 7-colour palette used for the successive network snapshots of \
Fig. 2.";


Begin["`Private`"];

(* ================================================================
   1.  Model
   ================================================================ *)

$a  = 4;
$b  = 1;
$x0 = 0.5;
$rc = N[2 Sqrt[($b/3)^3/$a]];       (* 0.19245008972987526 *)

(* State variables live on the package-private symbol `xx`, so that a
   script never ends up with a polluted Global`x. *)
TippingStateVariables[n_Integer] := Table[Indexed[xx, i], {i, 1, n}];

(* forcing vector: r on the source node(s), 0 elsewhere *)
forcingVector[source_Integer, n_Integer, r_] := Table[If[i == source, r, 0], {i, 1, n}];
forcingVector[source_List, n_Integer, r_]    := Table[If[MemberQ[source, i], r, 0], {i, 1, n}];

(* right-hand side, as a plain list of expressions in the internal variables.
   The term order is kept identical to the draft notebooks so that NSolve
   returns its roots in the same order and the figures are bit-comparable. *)
rhsList[A_, source_, d_, r_] :=
  Module[{n = Length[A], v, rs, Am},
    v  = TippingStateVariables[n];
    rs = forcingVector[source, n, r];
    Am = Normal[A];                  (* keep integer entries: do NOT apply N *)
    Table[
      rs[[i]] + d*Sum[Am[[j, i]]*v[[j]], {j, 1, n}]
        - $a*(v[[i]] - $x0)^3 + $b*(v[[i]] - $x0),
      {i, 1, n}]
  ];

TippingEquations[A_, source_, d_, r_] := Thread[rhsList[A, source, d, r] == 0];

TippingJacobian[A_, source_, d_, r_] :=
  D[rhsList[A, source, d, r], {TippingStateVariables[Length[A]]}];


(* ================================================================
   2.  Fixed points and their stability
   ================================================================ *)

classify[rec_] :=
  Which[
    Max[rec["Eigenvalues"]] < 0, "Stable",
    Min[rec["Eigenvalues"]] > 0, "Repelling",
    True,                        "Saddle"
  ];

Options[TippingFixedPoints] = {"Eigenvectors" -> False};

TippingFixedPoints[A_, source_, d_, r_, OptionsPattern[]] :=
  Module[{n = Length[A], vars, sols, jac, jacs, states, eigs, evecs},
    vars   = TippingStateVariables[n];
    (* NSolve on a polynomial system: complete real solution set, no seeds. *)
    sols   = NSolve[TippingEquations[A, source, d, r], vars, Reals];
    states = vars /. sols;
    jac    = TippingJacobian[A, source, d, r];
    jacs   = jac /. sols;
    eigs   = Re /@ Eigenvalues /@ jacs;
    evecs  = If[TrueQ[OptionValue["Eigenvectors"]],
                Eigenvectors /@ jacs,
                ConstantArray[Missing["NotComputed"], Length[sols]]];
    GroupBy[
      MapThread[
        <|"State" -> #1, "Eigenvalues" -> #2, "Eigenvectors" -> #3|> &,
        {states, eigs, evecs}],
      classify]
  ];

CountFixedPoints[A_, source_, d_, r_] :=
  Module[{fp, nStable, nSaddle, nRepel},
    fp      = TippingFixedPoints[A, source, d, r];
    nStable = Length @ Lookup[fp, "Stable", {}];
    nSaddle = Length @ Lookup[fp, "Saddle", {}];
    nRepel  = Length @ Lookup[fp, "Repelling", {}];
    {nStable + nSaddle + nRepel, nStable, nSaddle + nRepel}
  ];

(* Like FirstStableState, this scans NSolve's solutions in order and stops at
   the first stable one, rather than diagonalising all of them -- see the
   comment on FirstStableState for why that matters at weak coupling. *)
DominantEigenvectorWeights[A_, source_, d_, r_] :=
  Module[{n = Length[A], vars, sols, jac, m, eig, evec, k},
    vars = TippingStateVariables[n];
    sols = NSolve[TippingEquations[A, source, d, r], vars, Reals];
    jac  = TippingJacobian[A, source, d, r];
    Do[
      m    = jac /. sols[[k]];
      eig  = Re @ Eigenvalues[m];
      If[Max[eig] < 0,
        (* Eigenvalues and Eigenvectors are returned in corresponding order,
           so the dominant mode is the one at the position of Max[eig]. *)
        evec = Eigenvectors[m];
        Return[Abs[evec[[First @ Ordering[eig, -1]]]]^2, Module]],
      {k, 1, Length[sols]}];
    ConstantArray[Missing["NoStableFixedPoint"], n]
  ];

(* FirstStableState deliberately does NOT go through TippingFixedPoints.  In
   the weak-coupling regime the network is nearly decoupled and the system has
   tens of thousands of real fixed points (close to the algebraic maximum
   3^n): diagonalising every one of them costs minutes per parameter value,
   while all we need is the first stable one in NSolve's ordering.  So the
   solutions are scanned in order and the eigenvalues of each are computed
   only until a stable point turns up.  The result is identical -- same
   solver, same ordering -- just far cheaper. *)
FirstStableState[A_, source_, d_, r_] :=
  Module[{n = Length[A], vars, sols, jac, eig, k},
    vars = TippingStateVariables[n];
    sols = NSolve[TippingEquations[A, source, d, r], vars, Reals];
    jac  = TippingJacobian[A, source, d, r];
    Do[
      eig = Re @ Eigenvalues[jac /. sols[[k]]];
      If[Max[eig] < 0,
        Return[Join[{r}, vars /. sols[[k]], {Max[eig]}], Module]],
      {k, 1, Length[sols]}];
    Join[{r}, ConstantArray[Missing["NoStableFixedPoint"], n + 1]]
  ];


(* ================================================================
   3.  Branch extraction for bifurcation diagrams
   ================================================================
   splitBranches takes the r grid and, for every r, the (possibly
   varying in number) fixed-point values of one component.  It cuts the
   r axis wherever the number of DISTINCT values changes, sorts the
   values inside each resulting interval, and reads off the j-th sorted
   value as one continuous branch.  This is the (heavily de-duplicated)
   core of SourceTargetParameterSpaceFPData in the draft notebooks. *)

splitBranches[rValues_List, valuesPerR_List] :=
  Module[{distinct, counts, cuts, nSeg, segments},
    If[Length[rValues] === 0, Return[{}]];
    distinct = Sort /@ DeleteDuplicates /@ valuesPerR;
    counts   = Length /@ distinct;
    cuts     = Join[
                 {0},
                 Flatten @ Position[Differences[counts], _?(# != 0 &)],
                 {Length[counts]}];
    nSeg     = Length[cuts] - 1;
    segments = Table[
      With[{lo = cuts[[s]] + 1, hi = cuts[[s + 1]]},
        Table[
          Transpose[{rValues[[lo ;; hi]], distinct[[lo ;; hi, j]]}],
          {j, 1, counts[[hi]]}]],
      {s, 1, nSeg}];
    Join @@ segments
  ];

NodeBranches[A_, source_Integer, nodes_List, rValues_List, d_] :=
  Module[{fps, stable, unstable, rUnstable, unstableNonEmpty},
    fps      = TippingFixedPoints[A, source, d, #] & /@ rValues;
    stable   = Lookup[#, "Stable", {}][[All, "State"]] & /@ fps;
    unstable = Join[Lookup[#, "Saddle", {}], Lookup[#, "Repelling", {}]][[All, "State"]] & /@ fps;
    (* unstable points exist only inside the multistable window *)
    unstableNonEmpty = Flatten @ Position[unstable, _?(Length[#] > 0 &), {1}];
    rUnstable        = rValues[[unstableNonEmpty]];
    Association @ Table[
      node -> {
        splitBranches[rUnstable, unstable[[unstableNonEmpty, All, node]]],
        splitBranches[rValues,   stable[[All, All, node]]]},
      {node, nodes}]
  ];

SourceTargetBranches[A_, source_Integer, target_Integer, rValues_List, d_] :=
  Lookup[NodeBranches[A, source, {source, target}, rValues, d], {source, target}];


(* ================================================================
   4.  Time integration
   ================================================================ *)

TippingODEs[x_, t_, A_, source_, d_, r_] :=
  Module[{n = Length[A], rs, Am},
    rs = forcingVector[source, n, r];
    Am = Normal[A];
    Table[
      x[i]'[t] == rs[[i]] + d*Sum[Am[[j, i]]*x[j][t], {j, 1, n}]
                    - $a*(x[i][t] - $x0)^3 + $b*(x[i][t] - $x0),
      {i, 1, n}]
  ];

TippingInitialConditions[x_, t0_, x0Vector_List] :=
  Table[x[i][t0] == x0Vector[[i]], {i, 1, Length[x0Vector]}];

Options[IntegrateToEquilibrium] = {
  "Tolerance" -> 0.001,
  "HoldTime"  -> 35,
  "MaxTime"   -> 2500,
  "InitialTime" -> 0
};

(* The draft notebook offered three stopping criteria; only this one --
   "the largest |dx_i/dt| has stayed below tol for an uninterrupted
   interval of length hold" -- produced reliable equilibria for the
   high-dimensional ensembles, so it is the only one kept here.  A bare
   "stop the first time |dx/dt| < tol" event fires on transient plateaux
   in a 100-node system and returns non-equilibria. *)
IntegrateToEquilibrium[x_, t_, A_, source_, d_, r_, x0Vector_List, OptionsPattern[]] :=
  Module[{n = Length[A], tol, hold, tMax, t0, sol, tEnd, speed},
    tol  = OptionValue["Tolerance"];
    hold = OptionValue["HoldTime"];
    tMax = OptionValue["MaxTime"];
    t0   = OptionValue["InitialTime"];
    SetSystemOptions["CheckMachineUnderflow" -> False];
    speed = Max[Table[Abs[x[j]'[t]], {j, 1, n}]];
    sol = First @ NDSolve[
      {
        TippingODEs[x, t, A, source, d, r],
        TippingInitialConditions[x, t0, x0Vector],
        restTime'[t] == atRest[t], restTime[t0] == 0, atRest[t0] == 0,
        WhenEvent[Evaluate[speed < tol], {atRest[t] -> 1, restTime[t] -> 0},
          "DetectionMethod" -> "Sign", "LocationMethod" -> "StepEnd"],
        WhenEvent[Evaluate[speed > tol], {atRest[t] -> 0, restTime[t] -> 0},
          "DetectionMethod" -> "Sign", "LocationMethod" -> "StepEnd"],
        WhenEvent[restTime[t] >= hold, "StopIntegration",
          "DetectionMethod" -> "Sign", "LocationMethod" -> "StepEnd"]
      },
      Join[Table[x[i], {i, 1, n}], {restTime, atRest}],
      {t, t0, tMax},
      DiscreteVariables -> {atRest}
    ];
    tEnd = Last @ Flatten[x[1]["Domain"] /. sol];
    {Table[x[i][tEnd], {i, 1, n}] /. sol, tEnd}
  ];

Options[FirstTippingEvent] = Join[
  {"DeltaR" -> 0.005, "TippingThreshold" -> 0.5},
  Options[IntegrateToEquilibrium]];

FirstTippingEvent[x_, t_, A_, source_, d_, x0Vector_List, opts : OptionsPattern[]] :=
  Module[{dr, thr, eqOpts, last},
    dr     = OptionValue["DeltaR"];
    thr    = OptionValue["TippingThreshold"];
    eqOpts = FilterRules[{opts}, Options[IntegrateToEquilibrium]];
    last = NestWhile[
      {First @ IntegrateToEquilibrium[x, t, A, source, d, #[[2]] + dr, #[[1]],
                                      Sequence @@ eqOpts],
       #[[2]] + dr} &,
      {x0Vector, 0},
      Count[#[[1]], _?(# > thr &)] < 1 &];
    {last[[2]], {source, Flatten @ Position[last[[1]], _?(# >= thr &)]}}
  ];

(* --- Euler-Maruyama, used for the early-warning-signal figure --- *)

emKernel = With[{aa = N[$a], bb = N[$b], xx0 = N[$x0]},
  Compile[{{At, _Real, 2}, {d, _Real}, {e, _Real, 1}, {xInit, _Real, 1},
           {noise, _Real, 2}, {sigma, _Real}, {dt, _Real},
           {rate, _Real}, {rMax, _Real}},
    Module[{n = Length[xInit], nSteps = Length[noise], x = xInit, out, r, sq = Sqrt[dt], k},
      out = Table[0., {nSteps + 1}, {n}];
      out[[1]] = x;
      Do[
        r = Min[rate*(k - 1)*dt, rMax];
        x = x + (r*e + d*(At . x) - aa*(x - xx0)^3 + bb*(x - xx0))*dt + sigma*sq*noise[[k]];
        out[[k + 1]] = x,
        {k, 1, nSteps}];
      out],
    CompilationTarget -> "WVM", RuntimeOptions -> "Speed"]];

Options[SimulateEulerMaruyama] = {
  "NoiseAmplitude" -> 0.001,
  "TimeStep"       -> 0.01,
  "RampRate"       -> 0.004,
  "RampMax"        -> 0.26,
  "InitialState"   -> Automatic
};

SimulateEulerMaruyama[A_, source_Integer, d_, noise_?MatrixQ, OptionsPattern[]] :=
  Module[{n = Length[A], x0v},
    x0v = OptionValue["InitialState"] /. Automatic -> ConstantArray[0., n];
    emKernel[
      N @ Transpose @ Normal[A],
      N[d],
      N @ UnitVector[n, source],
      N[x0v],
      N[noise],
      N @ OptionValue["NoiseAmplitude"],
      N @ OptionValue["TimeStep"],
      N @ OptionValue["RampRate"],
      N @ OptionValue["RampMax"]]
  ];

(* Windows of `window` consecutive samples, stepped by 1.  The k-th window
   covers samples k .. k+window-1 and is reported at its centre, so the first
   value carries the index Quotient[window, 2] + 1 -- this matches the time
   axis of the reference data set (t = 2.5 for a 500-sample window at
   dt = 0.01). *)
SlidingVariance[series_List, window_Integer] :=
  Module[{v, half = Quotient[window, 2]},
    v = Variance /@ Partition[series, window, 1];
    Transpose[{Range[Length[v]] + half, v}]
  ];


(* ================================================================
   5.  Example networks
   ================================================================ *)

(* Raw edge list of Example 2 (10 nodes).  In these labels the forced
   node is number 5. *)
tenNodeRawEdges = {
  1 \[DirectedEdge] 2,  2 \[DirectedEdge] 3,  4 \[DirectedEdge] 3,  5 \[DirectedEdge] 3,
  5 \[DirectedEdge] 6,  5 \[DirectedEdge] 7,  7 \[DirectedEdge] 8,  8 \[DirectedEdge] 9,
  5 \[DirectedEdge] 10, 1 \[DirectedEdge] 4,  1 \[DirectedEdge] 8,  3 \[DirectedEdge] 9,
  4 \[DirectedEdge] 2,  5 \[DirectedEdge] 1,  8 \[DirectedEdge] 6, 10 \[DirectedEdge] 4};

(* Relabelling that turns the raw source (node 5) into node 1 and orders
   the remaining nodes by their topological layer. *)
tenNodeRelabel = {1 -> 3, 2 -> 7, 3 -> 9, 4 -> 5, 5 -> 1, 6 -> 8, 7 -> 4, 8 -> 6, 9 -> 10, 10 -> 2};

TwoNodeExampleGraph[] :=
  Graph[Range[1, 2], {1 \[DirectedEdge] 2},
    VertexLabels -> Automatic, GraphLayout -> "LayeredDigraphEmbedding"];

TenNodeExampleGraph[] :=
  Graph[Range[1, 10], tenNodeRawEdges /. tenNodeRelabel,
    VertexLabels -> Automatic, GraphLayout -> "LayeredDigraphEmbedding"];

TenNodeRawExampleGraph[] :=
  Graph[Range[1, 10], tenNodeRawEdges,
    VertexLabels -> Automatic, GraphLayout -> "LayeredDigraphEmbedding"];


(* ================================================================
   6.  Random network ensembles
   ================================================================ *)

DirectedERGraphs[n_Integer, k_, count_Integer] :=
  RandomGraph[BernoulliGraphDistribution[n, k/(n - 1), DirectedEdges -> True], count,
    GraphLayout -> "LayeredDigraphEmbedding"];

AcyclicDirectedERGraphs[n_Integer, k_, count_Integer] :=
  DirectedGraph[#, "Acyclic"] & /@
    RandomGraph[BernoulliGraphDistribution[n, 2 k/(n - 1), DirectedEdges -> False], count,
      GraphLayout -> "LayeredDigraphEmbedding"];

DirectedWattsStrogatzGraphs[n_Integer, p_, k_, count_Integer] :=
  Module[{K = Ceiling[k/2], gList, withPicks},
    (* directed ring lattice of range K, thinned down to Ceiling[k n] edges *)
    gList = Table[
      With[{g = DirectedGraph[CirculantGraph[n, Range[K]], Automatic]},
        EdgeDelete[g, RandomSample[EdgeList[g], EdgeCount[g] - Ceiling[k n]]]],
      count];
    (* rewire Ceiling[p n] of the surviving edges to fresh random pairs *)
    withPicks = {#, RandomSample[EdgeList[#], Ceiling[p n]]} & /@ gList;
    Fold[
      Function[{g, e},
        EdgeAdd[EdgeDelete[g, e],
          DirectedEdge @@ NestWhile[
            RandomSample[Range[1, n], 2] &,
            RandomSample[Range[1, n], 2],
            MemberQ[EdgeList[g], DirectedEdge[#[[1]], #[[2]]]] &]]],
      #[[1]], #[[2]]] & /@ withPicks
  ];

DirectedBAGraph[n_Integer?Positive, c_Integer, k_?NumericQ] :=
  Module[{g, meanDeg, growStep, addStep, pruneStep},
    meanDeg[gr_] := EdgeCount[gr]/VertexCount[gr];
    (* preferential attachment, both directions drawn independently *)
    growStep[gr_] := Module[{new = VertexCount[gr] + 1, m = EdgeCount[gr], gr2},
      gr2 = VertexAdd[gr, new];
      Fold[
        Function[{acc, v},
          Module[{p = VertexDegree[gr, v]/m, out = acc},
            If[RandomReal[] < p, out = EdgeAdd[out, DirectedEdge[new, v]]];
            If[RandomReal[] < p, out = EdgeAdd[out, DirectedEdge[v, new]]];
            out]],
        gr2, VertexList[gr]]];
    (* top up / trim so that the mean degree lands on k *)
    addStep[gr_] := Module[{v1, v2, p},
      {v1, v2} = RandomSample[Range[1, VertexCount[gr]], 2];
      p = (VertexDegree[gr, v1] + VertexDegree[gr, v2])/(2 EdgeCount[gr]);
      If[RandomReal[] < p, EdgeAdd[gr, DirectedEdge[v1, v2]], gr]];
    pruneStep[gr_] := EdgeDelete[gr, RandomChoice[EdgeList[gr]]];
    g = DirectedGraph[CompleteGraph[c], Automatic, GraphLayout -> "SpringElectricalEmbedding"];
    g = Nest[growStep, g, n - c];
    g = NestWhile[addStep, g, meanDeg[#] < k &];
    g = NestWhile[pruneStep, g, meanDeg[#] > k &];
    g
  ];

DirectedBAGraphs[n_Integer, c_Integer, k_, count_Integer] :=
  Table[DirectedBAGraph[n, c, k], count];

SelectRootSource[A_] :=
  Module[{g = AdjacencyGraph[A], roots, nv},
    nv = Length[A];
    roots = Select[Range[1, nv],
      VertexInDegree[g, #] == 0 && VertexOutDegree[g, #] != 0 &];
    {A, If[roots === {}, 0, RandomChoice[roots]]}
  ];


(* ================================================================
   7.  Measures
   ================================================================ *)

RemoteTippingProbability[tippingData_] :=
  MeanAround /@ Boole[
    Map[! MemberQ[#[[2]], #[[1]]] &, tippingData[[All, All, 2]], {2}]];

longestPath[g_, s_, v_] := Length[ResourceFunction["FindLongestPath"][g, s, v]] - 1;

LongestPathDistances[A_, s_] :=
  Module[{g = AdjacencyGraph[A]},
    {A, s, Association[Table[v -> longestPath[g, s, v], {v, VertexOutComponent[g, {s}]}]]}
  ];

CyclicLongestPathDistances[A_, s_] :=
  Module[{g = AdjacencyGraph[A], gc, verts, sComp},
    gc    = ResourceFunction["CondenseGraph"][g];
    verts = VertexList[gc];
    sComp = SelectFirst[verts, MemberQ[#, s] &];
    {A, s, Association[Table[
       v -> longestPath[gc, sComp, SelectFirst[verts, MemberQ[#, v] &]],
       {v, VertexOutComponent[g, {s}]}]]}
  ];

MaxReachableDistance[A_, s_] :=
  Module[{g = AdjacencyGraph[A], reach},
    reach = VertexOutComponent[g, {s}];
    {A, s, If[reach === {}, 0, Max[Table[longestPath[g, s, v], {v, reach}]]]}
  ];

Remoteness[tippedNodes_List, outComponent_List, distances_Association] :=
  Module[{inside, lMax},
    inside = Intersection[tippedNodes, outComponent];
    lMax   = If[Length[distances] == 0, 0, Max[Values[distances]]];
    If[inside === {}, 1, Min[Lookup[distances, inside]]] / If[lMax == 0, 1, lMax]
  ];


(* ================================================================
   8.  Presentation helpers
   ================================================================ *)

$cm = N[72/2.54];

it[s_] := Style[s, Italic];

(* The compound labels that occur in the paper's figures.  Keys are the MaTeX
   strings of the draft notebooks with braces stripped, so the call sites read
   exactly as they did before:
       MaTeX["x^*_{i}", FontSize -> 12]  ->  TeXLabel["x^*_{i}", 12]
   Simple forms like "r_1", "x^*_i" or "d=1.4" are handled by the patterns in
   TeXLabel and need no entry here. *)
texTable = <|
  "-r_c"              -> Row[{"\[Minus]", Subscript[it["r"], "c"]}],
  "Var(x_i)"          -> Row[{"Var(", Subscript[it["x"], it["i"]], ")"}],
  "\\sigma^2(x_i)"    -> Row[{Superscript["\[Sigma]", "2"], "(", Subscript[it["x"], it["i"]], ")"}],
  "\\lambda_max"      -> Subscript["\[Lambda]", "max"],
  "e_i^2(\\lambda_max)" ->
     Row[{Subsuperscript[it["e"], it["i"], "2"], "(", Subscript["\[Lambda]", "max"], ")"}],
  "\\langle R \\rangle" -> Row[{"\[LeftAngleBracket]", it["R"], "\[RightAngleBracket]"}]
|>;

normalizeTeX[s_String] := StringReplace[s, {"{" -> "", "}" -> ""}];

(* subscripts: digits stay upright, index letters are italic *)
sub[s_String] := If[StringMatchQ[s, DigitCharacter ..], s, it[s]];

TeXLabel[tex_String, size_: 12] :=
  Module[{key = normalizeTeX[tex], body},
    body = Which[
      KeyExistsQ[texTable, key], texTable[key],
      (* bare variable: "d", "P", "t" *)
      StringMatchQ[key, LetterCharacter], it[key],
      (* starred variable with subscript: "x^*_i", "x^*_2" *)
      StringMatchQ[key, LetterCharacter ~~ "^*_" ~~ WordCharacter ..],
        Subsuperscript[it[StringTake[key, 1]], sub[StringDrop[key, 4]], "*"],
      (* plain subscripted variable: "r_1", "r_c", "d_c2", "x_i" *)
      StringMatchQ[key, LetterCharacter ~~ "_" ~~ WordCharacter ..],
        Subscript[it[StringTake[key, 1]], sub[StringDrop[key, 2]]],
      (* "d=1.4" and friends: italic variable, upright value *)
      StringMatchQ[key, LetterCharacter ~~ "=" ~~ __],
        Row[{it[StringTake[key, 1]], StringDrop[key, 1]}],
      True, key];
    Style[body, FontFamily -> "Times", FontSize -> size, FontColor -> Black]
  ];

(* Plain (upright) panel letters, e.g. PanelLetter["(a)"]. *)
TeXLabel[expr_, size_: 12] :=
  Style[expr, FontFamily -> "Times", FontSize -> size, FontColor -> Black];

BreakInset[pos_: ImageScaled[{0.2, 0.1}], size_: {1/2, 1/2}, gap_: 0, axis_: 1] :=
  Inset[
    Graphics[
      If[axis === 1,
        {EdgeForm[None], FaceForm[White],
         Polygon[{{-0.75, -1 - gap}, {0.75, 0.5 - gap}, {0.75, 1 + gap}, {-0.75, -0.5 + gap}}],
         Black, CapForm["Butt"], AbsoluteThickness[0.5],
         Line[{{{-0.75, -1 - gap}, {0.75, 0.5 - gap}}, {{-0.75, -0.5 + gap}, {0.75, 1 + gap}}}]},
        {EdgeForm[None], FaceForm[White],
         Polygon[{{-0.75 - gap, -1}, {-0.75 + gap, -1}, {0.75 - gap, 1}, {0.75 + gap, 1}}],
         Black, CapForm["Butt"], AbsoluteThickness[0.5],
         Line[{{{-0.75 - gap, -1}, {0.75 - gap, 1}}, {{-0.75 + gap, -1}, {0.75 + gap, 1}}}]}],
      ImagePadding -> Full],
    pos, Automatic, size];

(* --- palettes (identical to the draft notebooks) --- *)

cd[i_] := ColorData[24][i];

(* {White, ...} : index k shades regions with k-1 coexisting stable states *)
$StateCountColors = {White, cd[9], cd[8], cd[1], cd[2], Blend[{cd[2], cd[5]}, 0.5], cd[5], cd[7]};

(* nodes 1..10 for the state-line plots; nodes that tip together share a colour *)
$StateLineColors = $StateCountColors[[{8, 7, 7, 7, 6, 6, 5, 4, 3, 2}]];

(* nodes 1..10, all distinct: time series (Fig. 4) and eigenvector bars (Fig. 3) *)
$NodeColors = Reverse[{cd[9], cd[8], cd[1], cd[2], Lighter[cd[2], 1/3],
   Blend[{cd[2], cd[5]}, 0.5], Lighter[cd[5], 1/3.5], cd[5], Darker[cd[5], 1/4.5], cd[7]}];

(* the seven successive snapshots of Fig. 2 *)
$SnapshotColors = {Darker[cd[9]], cd[8], cd[1], cd[2], Blend[{cd[2], cd[5]}, 0.5], cd[5], cd[7]};


End[];

EndPackage[];
