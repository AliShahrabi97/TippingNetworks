#!/usr/bin/env wolframscript
(* ::Package:: *)

(* ==================================================================
   Fig3_extra_DominantEigenvectorBars.wls
   ------------------------------------------------------------------
   Companion analysis to Fig. 3: WHICH NODE OWNS THE SLOWEST MODE?

   Panel (d) of Fig. 3 shows that the dominant eigenvalue lambda_max
   returns towards zero seven times in the reverse-cascade regime.  It
   does not say where in the network that slow mode lives.  This script
   answers that: at every r_1 it takes the eigenvector belonging to
   lambda_max at the followed stable fixed point, squares the modulus of
   its components (so they sum to 1) and stacks them.  The tallest
   segment is the node that dominates the system's long-time response.

   Three separate figures, one per coupling regime:
       d = 0.1   weak coupling      -- node 1 (the source) dominates
       d = 0.3   domino cascade     -- node 1 still dominates
       d = 1.4   reverse cascade    -- the dominant node HANDS OVER from
                                      one node to the next at each of
                                      the seven critical values of r_1

   That hand-over is the mechanism behind the paper's central point:
   critical slowing down can be measured at the source while the node
   that actually tips is somewhere else entirely.

   Runtime: ~30 min the first time, seconds afterwards (the weights are
   cached in ../data/state_tables).  Almost all of that time goes into
   the d = 0.1 panel: at weak coupling the network is nearly decoupled
   and has tens of thousands of real fixed points, so simply solving
   the system takes several seconds per value of r_1.
   ================================================================== *)

dir = DirectoryName[$InputFileName];
If[dir === "" || dir === $Failed, dir = Directory[]];
Get[FileNameJoin[{dir, "..", "src", "TippingCascade.wl"}]];
outDir   = FileNameJoin[{dir, "..", "output"}];
cacheDir = FileNameJoin[{dir, "..", "data", "state_tables"}];
Do[If[! DirectoryQ[p], CreateDirectory[p]], {p, {outDir, cacheDir}}];


(* ---------------- model ---------------- *)

graph      = TenNodeExampleGraph[];
A          = Normal[AdjacencyMatrix[graph]];
n          = Length[A];
sourceNode = 1;

couplings = {{0.1, "weak coupling"},
             {0.3, "domino cascade"},
             {1.4, "reverse cascade"}};

(* A uniform grid is enough here: unlike lambda_max itself, the eigenvector
   composition changes over a finite range of r_1, not only at the folds. *)
rGrid = Subdivide[0.01, 0.22, 150];

(* the seven critical values of r_1 at d = 1.4, marked on the last panel *)
criticalR = {0.052425, 0.0634, 0.09345, 0.0977, 0.12235, 0.1719, $rc};

(* ---------------- weights (compute once, then cache) ---------------- *)

weights[d_] :=
  Module[{path = FileNameJoin[{cacheDir, "EigenvectorWeights_TenNode_d" <> ToString[d] <> ".txt"}]},
    If[FileExistsQ[path],
      Import[path, "Table"],
      Print["[Fig3-evec] solving ", Length[rGrid], " systems with eigenvectors at d = ", d, " ..."];
      With[{w = DominantEigenvectorWeights[A, sourceNode, d, #] & /@ rGrid},
        Export[path, w, "Table", "FieldSeparators" -> "\t"];
        w]]];

(* ---------------- style ---------------- *)

tickFontSize  = 10;
labelFontSize = 12;
panelSize     = (18/3) $cm;

(* BarChart puts bar k at abscissa k, so the r_1 axis has to be mapped onto
   bar indices. *)
barOf[r_] := Rescale[r, MinMax[rGrid], {1, Length[rGrid]}];

xTicks = Join[
  Table[{barOf[r], ToString[NumberForm[r, {3, 2}]]}, {r, {0.05, 0.10, 0.15}}],
  {{barOf[$rc], TeXLabel["r_c", tickFontSize], {0.43, 0},
    Directive[Thickness[0.005], Dashed, Black]}}];

(* Vertical rules at the seven critical values, for the reverse-cascade panel *)
criticalTicks = Table[
  {barOf[r], None, {0.43, 0}, Directive[Black, Thickness[0.004]]},
  {r, Most[criticalR]}];

nodeLegend = SwatchLegend[$NodeColors,
  Style[#, 8, FontFamily -> "Times"] & /@ Range[n],
  LegendLayout -> {"Row", 2}, LegendMarkerSize -> 7,
  LegendLabel -> Style["node", 8, FontFamily -> "Times"]];

barPanel[w_, extraTicks_] :=
  BarChart[w,
    ChartLayout      -> "Stacked",
    ChartStyle       -> $NodeColors,
    Frame            -> True, Axes -> False,
    FrameStyle       -> Directive[Black, Thick],
    FrameTicksStyle  -> Directive[Black, FontSize -> tickFontSize, FontFamily -> "Times"],
    FrameTicks       -> {{{0, 0.5, 1}, None}, {Join[xTicks, extraTicks], None}},
    FrameLabel       -> {TeXLabel["r_1", labelFontSize],
                         TeXLabel["e_i^2(\\lambda_{max})", labelFontSize]},
    PlotRange        -> {{0, Length[rGrid] + 1}, {0, 1}},
    AspectRatio      -> 9/21,
    ImageSize        -> panelSize,
    ImagePadding     -> {{42, 4}, {38, 4}},
    PerformanceGoal  -> "Quality"];

(* ---------------- export ---------------- *)

save[name_, g_] := (
  Export[FileNameJoin[{outDir, name <> ".pdf"}], g, ImageSize -> panelSize];
  Print["[Fig3-evec] wrote ", name, ".pdf"]);

Do[
  Module[{d = couplings[[k, 1]], w, extra, dominant},
    w = weights[d];
    extra = If[d == 1.4, criticalTicks, {}];
    save["Fig3extra_DominantEigenvector_d" <> ToString[d],
      Legended[barPanel[w, extra], Placed[nodeLegend, Below]]];
    (* report the dominant node at a few values of r_1 *)
    dominant = Association @ Table[
      With[{i = First @ Ordering[Abs[rGrid - r], 1]},
        rGrid[[i]] -> First @ Ordering[w[[i]], -1]],
      {r, {0.02, 0.06, 0.10, 0.14, 0.18}}];
    Print["[Fig3-evec] d = ", d, " (", couplings[[k, 2]], ") dominant node at r_1 = ", dominant]],
  {k, 1, Length[couplings]}];

Print["[Fig3-evec] done."];
