#!/usr/bin/env wolframscript
(* ::Package:: *)

(* ==================================================================
   Fig3bcd_StateLines_CriticalSlowingDown.wls
   ------------------------------------------------------------------
   Figure 3, panels (b), (c) and (d), each exported as its own file.

     (b)  x_i^*(r_1) for all ten nodes at d = 0.3  -- classical cascade:
          every node tips together at r_c
     (c)  x_i^*(r_1) for all ten nodes at d = 1.4  -- reverse cascade:
          a staircase of seven separate transitions, node 10 first
     (d)  the dominant (rightmost real) eigenvalue lambda_max of the
          Jacobian along the followed branch, for d = 0.1, 0.3 and 1.4.
          In the reverse-cascade curve the seven maxima sit exactly at
          the seven critical values of r_1 -- critical slowing down
          happens at the node that is about to tip, not at the source.

   Unlike panel (a) this is cheap: it is three one-dimensional sweeps
   in r_1, not a two-dimensional grid.

   ------------------------------------------------------------------
   THE r_1 GRID FOR d = 1.4
   ------------------------------------------------------------------
   lambda_max returns towards 0 only in a very narrow neighbourhood of
   each fold, so a uniform grid coarse enough to be cheap will simply
   miss the seven peaks of panel (d).  The published figure therefore
   used a hand-refined grid: a uniform base grid plus a cluster of
   extra points around each known critical value.  That is what
   refinedRGrid below reconstructs, from the seven critical values
   quoted in the caption of Fig. 2.

   A plain uniform grid works perfectly well too -- set
   useRefinedGrid = False.  Panels (b) and (c) are indistinguishable;
   in panel (d) the peaks are then simply clipped short of zero.

   Runtime: ~3-5 min the first time (state tables are cached in
   ../data/state_tables), seconds afterwards.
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

dWeak    = 0.1;    (* d < d_c1        : no cascade *)
dCascade = 0.3;    (* d_c1 < d < d_c2 : classical domino cascade *)
dRemote  = 1.4;    (* d > d_c2        : reverse cascade *)

(* the seven critical values of r_1 at d = 1.4, as quoted in Fig. 2 *)
criticalR = {0.052425, 0.0634, 0.09345, 0.0977, 0.12235, 0.1719, $rc};

(* ---------------- r grids ---------------- *)

useRefinedGrid = True;

baseRGrid = Subdivide[0.01, 0.22, 150];
weakRGrid = Subdivide[0.01, 0.22, 60];

(* dense sampling on both sides of every fold, so that lambda_max can be
   followed all the way up to (numerically) zero *)
refinementOffsets = {-0.0006, -0.0004, -0.0002, -0.0001, -0.00005,
                      0.00005, 0.0001, 0.0002, 0.0004, 0.0006, 0.001};

refinedRGrid = Sort @ DeleteDuplicates @ Join[
  baseRGrid,
  Flatten @ Outer[Plus, criticalR, refinementOffsets]];

remoteRGrid = If[useRefinedGrid, refinedRGrid, baseRGrid];

(* ---------------- state tables (compute once, then cache) ----------------
   Each row is  {r, x_1, ..., x_10, lambda_max}  for the stable fixed point
   that continues the all-untipped branch (FirstStableState). *)

stateTable[d_, rs_, file_] :=
  Module[{path = FileNameJoin[{cacheDir, file}]},
    If[FileExistsQ[path],
      Import[path, "Table"],
      Print["[Fig3bcd] solving ", Length[rs], " ten-dimensional systems at d = ", d, " ..."];
      With[{tbl = FirstStableState[A, sourceNode, d, #] & /@ rs},
        Export[path, tbl, "Table", "FieldSeparators" -> "\t"];
        tbl]]];

tableCascade = stateTable[dCascade, baseRGrid,   "StateTable_TenNode_d0.3.txt"];
tableRemote  = stateTable[dRemote,  remoteRGrid, "StateTable_TenNode_d1.4.txt"];
tableWeak    = stateTable[dWeak,    weakRGrid,   "StateTable_TenNode_d0.1.txt"];

(* {r, lambda_max} pairs, cut at the last fold: past r_c the followed branch
   is the fully tipped state, whose eigenvalue is far from zero and would
   draw a spurious jump across the panel *)
eigenCurve[tbl_] := Select[tbl[[All, {1, n + 2}]], #[[1]] <= $rc + 10^-9 &];

(* ---------------- style ---------------- *)

tickFontSize  = 10;
labelFontSize = 12;
panelSize     = 8 $cm;
padding       = {{40, 8}, {38, 3}};
xTicks        = {0.05, 0.1, 0.15, {$rc, TeXLabel["r_c", tickFontSize]}};

(* ---------------- panels (b) and (c): state lines ---------------- *)

stateLines[tbl_, yTicks_] :=
  ListLinePlot[
    Table[Transpose[{tbl[[All, 1]], tbl[[All, 1 + i]]}], {i, 1, n}],
    PlotStyle       -> $StateLineColors,
    Frame           -> True, Axes -> False,
    FrameStyle      -> Directive[Black],
    FrameTicksStyle -> Directive[Black, FontSize -> tickFontSize, FontFamily -> "Times"],
    FrameTicks      -> {{yTicks, None}, {xTicks, None}},
    FrameLabel      -> {TeXLabel["r_1", labelFontSize], TeXLabel["x^*_i", labelFontSize]},
    PlotRange       -> All,
    ImageSize       -> panelSize,
    AspectRatio     -> 1/2,
    ImagePadding    -> padding,
    (* the tipping threshold x0 *)
    Epilog -> {{Gray, DotDashed, Thickness[0.001], Line[{{0, $x0}, {1, $x0}}]}}];

(* Node legend.  The published figure builds it out of ten Graphics swatches
   placed by hand (legendMarkerShapes3 / graphicalLegendWithBackgrouond3 in
   the draft notebook); the built-in LineLegend is used here instead. *)
nodeLegend = LineLegend[$StateLineColors,
  Style[#, 8, FontFamily -> "Times"] & /@ Range[n],
  LegendLayout -> {"Row", 2}, LegendMarkerSize -> 10,
  LegendLabel -> Style["node", 8, FontFamily -> "Times"]];

panelB = stateLines[tableCascade, {0, 0.5, 1}];
panelC = stateLines[tableRemote,  {0, 0.5, 1, 1.5}];

(* ---------------- panel (d): critical slowing down ---------------- *)

panelD = ListLinePlot[
  {eigenCurve[tableRemote], eigenCurve[tableCascade], eigenCurve[tableWeak]},
  PlotStyle -> {Directive[Black], Directive[Orange, Dashed],
                Directive[Darker[Cyan], DotDashed]},
  Frame           -> True, Axes -> False,
  FrameStyle      -> Directive[Black],
  FrameTicksStyle -> Directive[Black, FontSize -> tickFontSize, FontFamily -> "Times"],
  FrameTicks      -> {{{-3, -2, -1, 0}, None}, {xTicks, None}},
  FrameLabel      -> {TeXLabel["r_1", labelFontSize],
                      TeXLabel["\\lambda_{max}", labelFontSize]},
  PlotRange       -> {{0.005, 0.2}, {-2, 0.05}},
  ImageSize       -> panelSize,
  AspectRatio     -> 1,
  ImagePadding    -> padding,
  PlotRangeClipping -> False,
  PlotLegends -> Placed[
    LineLegend[{Directive[Darker[Cyan], DotDashed], Directive[Orange, Dashed], Directive[Black]},
      {TeXLabel["d=0.1", 8], TeXLabel["d=0.3", 8], TeXLabel["d=1.4", 8]},
      LegendMarkerSize -> 18, LegendLayout -> "Column"], {0.78, 0.28}],
  (* the seven remote-tipping events, numbered as in the text *)
  Epilog -> Table[
    {Darker[Red, 1.75/3], FontFamily -> "Times", FontSize -> 7,
     Text[ToString[k], {criticalR[[k]] - 0.008, -0.1}]},
    {k, 1, Length[criticalR]}]];

(* ---------------- export ---------------- *)

save[name_, g_] := (
  Export[FileNameJoin[{outDir, name <> ".pdf"}], g, ImageSize -> panelSize];
  Print["[Fig3bcd] wrote ", name, ".pdf"]);

save["Fig3b_StateLines_d0.3", Legended[panelB, Placed[nodeLegend, Below]]];
save["Fig3c_StateLines_d1.4", Legended[panelC, Placed[nodeLegend, Below]]];
save["Fig3d_CriticalSlowingDown", panelD];

(* ---------------- report ---------------- *)

(* where the followed branch of each node leaves the untipped state *)
tippingR[tbl_] := Association @ Table[
  With[{crossed = Select[tbl, #[[1 + i]] > $x0 &]},
    i -> If[crossed === {}, Missing["NeverTips"], First[crossed][[1]]]],
  {i, 1, n}];

Print["[Fig3bcd] r_1 at which each node tips, d = ", dRemote, ":"];
Print["  ", tippingR[tableRemote]];
Print["[Fig3bcd] r_1 at which each node tips, d = ", dCascade, ":"];
Print["  ", tippingR[tableCascade]];
(* local maxima of lambda_max: these are the folds, and panel (d) is only
   right if they land on the seven critical values *)
localMaxima[curve_] :=
  Module[{y = curve[[All, 2]]},
    curve[[Select[Range[2, Length[curve] - 1],
      y[[#]] > y[[# - 1]] && y[[#]] >= y[[# + 1]] &], 1]]];

Print["[Fig3bcd] local maxima of lambda_max along the d = ", dRemote, " branch:"];
Print["  found:    ", localMaxima[eigenCurve[tableRemote]]];
Print["  expected: ", criticalR];
Print["[Fig3bcd] done."];
