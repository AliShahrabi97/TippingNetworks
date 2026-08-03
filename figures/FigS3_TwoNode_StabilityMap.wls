#!/usr/bin/env wolframscript
(* ::Package:: *)

(* ==================================================================
   FigS3_TwoNode_StabilityMap.wls
   ------------------------------------------------------------------
   Supplementary Figure S3 -- "Sensitivity of critical coupling
   estimation to parameter discretization"

   Number of coexisting stable fixed points of the TWO-element system
   x_1 -> x_2 (Example 1) over the plane (r_1, d).  The contour that
   bounds the three-state region approaches the analytical remote-
   tipping threshold d_c2 = r_c / x_A ~= 0.91 only as r_1 -> r_c: the
   corner of the region is what a numerical sweep with a finite step
   delta_r actually finds, and it sits at a visibly larger d.  That is
   the discretization bias referred to in the caption of Fig. 5a, where
   the measured transition is near d ~ 1.04 rather than 0.91.

   Unlike the ten-node map of Fig. 3a, this one is cheap enough to
   recompute: a 501 x 501 grid of two-dimensional cubic systems takes
   tens of minutes, not a day.  The distributed data file is used if it
   is present, otherwise (or with generateData = True) the sweep runs.

   Runtime: seconds from the data file; ~20-40 min for a fresh sweep.
   ================================================================== *)

dir = DirectoryName[$InputFileName];
If[dir === "" || dir === $Failed, dir = Directory[]];
Get[FileNameJoin[{dir, "..", "src", "TippingCascade.wl"}]];
outDir  = FileNameJoin[{dir, "..", "output"}];
dataDir = FileNameJoin[{dir, "..", "data", "stability_maps"}];
Do[If[! DirectoryQ[p], CreateDirectory[p]], {p, {outDir, dataDir}}];


(* ---------------- model ---------------- *)

graph      = TwoNodeExampleGraph[];
A          = Normal[AdjacencyMatrix[graph]];
sourceNode = 1;

(* analytical thresholds of Example 1: x_A, x_B are the two stable states of
   the source node at the tipping point *)
xA  = 0.21132;
xB  = 1.07735;
dc1 = $rc/xB;      (* ~= 0.18 : below this, no cascade at all *)
dc2 = $rc/xA;      (* ~= 0.91 : above this, remote tipping     *)

Print["[FigS3] analytical thresholds: d_c1 = ", dc1, ", d_c2 = ", dc2];

(* ---------------- data ---------------- *)

generateData = False;      (* True forces a fresh sweep *)
gridPoints   = 500;        (* 500 subdivisions == the published 501 x 501 grid *)

rRange = {0.01, 0.22};
dRange = {0.5, 1.5};

stableFile = FileNameJoin[{dataDir, "StableContourData_2N_Stability.txt"}];

If[generateData || ! FileExistsQ[stableFile],
  Module[{rList, dList, points, counts},
    Print["[FigS3] ", stableFile];
    Print["[FigS3] not found (or regeneration requested) -- running the sweep."];
    rList  = Subdivide[rRange[[1]], rRange[[2]], gridPoints];
    dList  = Subdivide[dRange[[1]], dRange[[2]], gridPoints];
    points = Tuples[{rList, dList}];
    Print["[FigS3] ", Length[points], " grid points; a two-dimensional cubic system",
          " each.  Expect tens of minutes."];
    counts = ParallelMap[CountFixedPoints[A, sourceNode, #[[2]], #[[1]]][[2]] &, points];
    Export[stableFile, Flatten /@ Transpose[{points, counts}],
      "Table", "FieldSeparators" -> "\t"];
    Print["[FigS3] wrote ", stableFile]]];

Print["[FigS3] reading ", stableFile, " ..."];
mapData = Import[stableFile, "Table"];
Print["[FigS3] ", Length[mapData], " grid points, ",
      Length[Union[mapData[[All, 1]]]], " x ", Length[Union[mapData[[All, 2]]]], " grid."];

stateCounts = Sort @ DeleteDuplicates[mapData[[All, 3]]];
Print["[FigS3] numbers of coexisting stable states present: ", stateCounts];

(* the numerically observed corner: the smallest coupling at which more than
   one stable state exists anywhere in the swept r range *)
observedDc = Min[Select[mapData, #[[3]] > 1 &][[All, 2]]];
Print["[FigS3] smallest d with more than one stable state on this grid: ", observedDc];

(* A 501 x 501 grid is finer than the contours need, and passing all 251,001
   points to ListContourPlot produces a ~7 MB vector PDF.  Thinning by 2 in
   each direction leaves the contours visually unchanged.  Set plotEvery = 1
   to plot every computed point; the numbers reported above always use the
   full data set. *)
plotEvery = 2;

thinGrid[data_] :=
  Module[{nD = Length[Union[data[[All, 2]]]]},
    Flatten[Partition[data, nD][[1 ;; -1 ;; plotEvery, 1 ;; -1 ;; plotEvery]], 1]];

plotData = If[plotEvery > 1, thinGrid[mapData], mapData];
Print["[FigS3] plotting ", Length[plotData], " of ", Length[mapData], " grid points."];

(* ---------------- plot ---------------- *)

tickFontSize  = 10;
labelFontSize = 12;
(* Only three levels occur here (1, 2 or 3 stable states).  ContourShading
   wants them ordered from the lowest region upwards, which puts the
   single-state region (r_1 > r_c) in blue and the tristable region in
   mauve, as in the published panel. *)
mapColors = Reverse[$StateCountColors[[{3, 5, 7}]]];

stabilityMap = ListContourPlot[plotData,
  InterpolationOrder -> 5,
  PlotRange          -> All,
  Mesh               -> None,
  BoundaryStyle      -> Directive[Black, Thin],
  ContourStyle       -> Directive[Black, Thickness[Scaled[0.008]], Opacity[1], JoinForm["Round"]],
  ContourShading     -> mapColors,
  Contours           -> (stateCounts + 0.5),
  Frame              -> True,
  FrameStyle         -> Directive[Black],
  FrameTicksStyle    -> Directive[Black, FontFamily -> "Times", FontSize -> tickFontSize],
  FrameLabel         -> {TeXLabel["r_1", labelFontSize], TeXLabel["d", labelFontSize]},
  FrameTicks -> {
    {{0.6, 0.8, 1.0, 1.2, 1.4}, None},
    {{0.05, 0.1, 0.15, {$rc, TeXLabel["r_c", tickFontSize]}}, None}},
  AspectRatio  -> 1,
  ImageSize    -> 8 $cm,
  ImagePadding -> {{41, 8}, {39, 3}},
  Epilog -> {
    (* the analytical remote-tipping threshold *)
    {Darker[Red], Dashed, Thickness[0.005], Line[{{0.01, dc2}, {0.22, dc2}}]},
    {Darker[Red], Text[TeXLabel["d_c2", 10], {0.032, dc2 + 0.03}]},
    (* what a sweep with a finite delta_r reports instead *)
    {Black, DotDashed, Thickness[0.004], Line[{{0.01, 1.105}, {0.22, 1.105}}]}}];

(* ---------------- legend ----------------
   The published figure builds this out of three rounded Rectangle
   swatches placed by hand with Graphics/Inset (legendMarkerShapesSM and
   graphicalLegendWithBackgrouondSM1/2 in the draft notebook).  Replaced
   here by the built-in SwatchLegend, which survives head-less rendering.

   The published panel also carries two axis-break markers, drawn with
   the breakInset helper (BreakInset in the package); they are omitted
   by default because a hand-placed Inset of that kind is exactly what
   tends to slip when the figure is re-rendered.  Set useAxisBreaks to
   True to put them back. *)

useAxisBreaks = False;

If[useAxisBreaks,
  stabilityMap = Show[stabilityMap, PlotRangeClipping -> False,
    Epilog -> Join[Options[stabilityMap, Epilog][[1, 2]],
      {BreakInset[{0.1383, 0.705}, Scaled[{0.08, 0.08}], 0.2, 1],
       BreakInset[{0.15, 0.575}, Scaled[{0.07, 0.07}], 0.4, 2]}]]];

swatchLegend = SwatchLegend[mapColors,
  Style[#, 8, FontFamily -> "Times"] & /@ stateCounts,
  LegendLabel -> Style["# stable states", 8, FontFamily -> "Times"],
  LegendMarkerSize -> 8];

(* ---------------- export ---------------- *)

Export[FileNameJoin[{outDir, "FigS3_TwoNode_StabilityMap.pdf"}],
  Legended[stabilityMap, Placed[swatchLegend, Right]], ImageSize -> 8 $cm];
Print["[FigS3] wrote FigS3_TwoNode_StabilityMap.pdf"];

Export[FileNameJoin[{outDir, "FigS3_TwoNode_StabilityMap_nolegend.pdf"}],
  stabilityMap, ImageSize -> 8 $cm];
Print["[FigS3] wrote FigS3_TwoNode_StabilityMap_nolegend.pdf"];
Print["[FigS3] done."];
