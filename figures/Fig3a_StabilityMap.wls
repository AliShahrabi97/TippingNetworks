#!/usr/bin/env wolframscript
(* ::Package:: *)

(* ==================================================================
   Fig3a_StabilityMap.wls
   ------------------------------------------------------------------
   Figure 3a -- "Stability map of the ten-element network"

   Number of coexisting STABLE fixed points of the ten-element network
   of Example 2, over the plane (r_1, d) of source forcing versus
   coupling strength.  The contours separate regions with different
   numbers of stable states; along d = 1.4 the count falls
   27 -> 25 -> 21 -> 17 -> 14 -> 9 -> 2 -> 1 as r_1 grows, and each
   step is one of the seven tipping events of Fig. 2.

   ------------------------------------------------------------------
   THIS PANEL IS THE ONE EXPENSIVE COMPUTATION OF THE PAPER
   ------------------------------------------------------------------
   The published map is a 1001 x 1001 grid, i.e. 1,002,001 complete
   solutions of a ten-dimensional cubic polynomial system.  On a
   four-core desktop one solve takes 0.2-0.5 s, so the full sweep is
   of the order of a day of wall-clock time (it was run once, on more
   cores).  The result is therefore distributed as a data file rather
   than recomputed:

       ../data/stability_maps/StableContourData_10N_Stability.txt
       columns:  r_1   d   (number of stable fixed points)

   The data directory is NOT part of the git repository (it is listed
   in .gitignore) because the file is ~26 MB.  To produce it yourself,
   set  generateData = True  below and be prepared to wait.  Reducing
   gridPoints to, say, 120 gives a perfectly readable map in about
   twenty minutes and is the sensible thing to do when you just want
   to check the code.

   Runtime: seconds when reading the data file.
   ================================================================== *)

dir = DirectoryName[$InputFileName];
If[dir === "" || dir === $Failed, dir = Directory[]];
Get[FileNameJoin[{dir, "..", "src", "TippingCascade.wl"}]];
outDir  = FileNameJoin[{dir, "..", "output"}];
dataDir = FileNameJoin[{dir, "..", "data", "stability_maps"}];
Do[If[! DirectoryQ[p], CreateDirectory[p]], {p, {outDir, dataDir}}];


(* ---------------- model ---------------- *)

graph      = TenNodeExampleGraph[];
A          = Normal[AdjacencyMatrix[graph]];
sourceNode = 1;

(* ---------------- data ---------------- *)

generateData = False;      (* True re-runs the sweep -- see the header *)
gridPoints   = 1000;       (* 1000 subdivisions == the published 1001 x 1001 grid *)

rRange = {0.01, 0.22};
dRange = {0.2, 1.5};

stableFile = FileNameJoin[{dataDir, "StableContourData_10N_Stability.txt"}];

If[generateData,
  Module[{rList, dList, points, counts},
    rList  = Subdivide[rRange[[1]], rRange[[2]], gridPoints];
    dList  = Subdivide[dRange[[1]], dRange[[2]], gridPoints];
    points = Tuples[{rList, dList}];
    Print["[Fig3a] sweeping ", Length[points],
          " grid points; expect ~0.3 s each per core.  This is the slow one."];
    (* CountFixedPoints returns {all, stable, unstable}; we keep the stable count *)
    counts = ParallelMap[CountFixedPoints[A, sourceNode, #[[2]], #[[1]]][[2]] &, points];
    Export[stableFile, Flatten /@ Transpose[{points, counts}],
      "Table", "FieldSeparators" -> "\t"];
    Print["[Fig3a] wrote ", stableFile]]];

If[! FileExistsQ[stableFile],
  Print["[Fig3a] ERROR: ", stableFile, " not found."];
  Print["        Either put the distributed data file there, or set"];
  Print["        generateData = True in this script (see the header)."];
  Exit[1]];

Print["[Fig3a] reading ", stableFile, " ..."];
mapData = Import[stableFile, "Table"];
Print["[Fig3a] ", Length[mapData], " grid points, ",
      Length[Union[mapData[[All, 1]]]], " x ", Length[Union[mapData[[All, 2]]]], " grid."];

(* the distinct stable-state counts that occur, used both for the contour
   levels and for the legend *)
stateCounts = Sort @ DeleteDuplicates[mapData[[All, 3]]];
Print["[Fig3a] numbers of coexisting stable states present: ", stateCounts];

(* ---------------- plot ---------------- *)

tickFontSize  = 10;
labelFontSize = 12;
guide         = Directive[Thickness[0.005], Dashed];

(* A 1001 x 1001 grid is far finer than the contours need, and passing all
   1,002,001 points to ListContourPlot produces a ~27 MB vector PDF.  Thinning
   the grid by a factor of 4 in each direction leaves the contours visually
   unchanged and the file about twenty times smaller.  Set plotEvery = 1 to
   plot every computed point.  The counts reported above always use the full
   data set. *)
plotEvery = 4;

thinGrid[data_] :=
  Module[{nD = Length[Union[data[[All, 2]]]]},
    Flatten[Partition[data, nD][[1 ;; -1 ;; plotEvery, 1 ;; -1 ;; plotEvery]], 1]];

plotData = If[plotEvery > 1, thinGrid[mapData], mapData];
Print["[Fig3a] plotting ", Length[plotData], " of ", Length[mapData], " grid points."];

(* NOTE ON THE d AXIS OF THE PUBLISHED PANEL
   The draft notebook clipped the data to d > 0.4 and then relabelled the
   bottom tick "0.2", so the printed axis of Fig. 3a understates the true
   coupling by that offset at its lower end, and the line drawn for the
   cascade regime sits at d = 0.5 rather than at d = 0.3.  Here the full
   computed range 0.2 <= d <= 1.5 is shown with honest tick labels, and the
   two guide lines are drawn at the coupling strengths actually used in
   panels (b) and (c). *)

stabilityMap = ListContourPlot[plotData,
  InterpolationOrder -> 5,
  PlotRange          -> All,
  Mesh               -> None,
  BoundaryStyle      -> Directive[Black, Thin],
  ContourStyle       -> Directive[Black, Thickness[Scaled[0.008]], Opacity[1], JoinForm["Round"]],
  ContourShading     -> Reverse[$StateCountColors],
  Contours           -> (stateCounts + 0.5),
  Frame              -> True,
  FrameStyle         -> Directive[Black],
  FrameTicksStyle    -> Directive[Black, FontFamily -> "Times", FontSize -> tickFontSize],
  FrameLabel         -> {TeXLabel["r_1", labelFontSize], TeXLabel["d", labelFontSize]},
  FrameTicks -> {
    {{0.2, 0.4, 0.6, 0.8, 1.0, 1.2, 1.4}, None},
    {{0.05, 0.1, 0.15, {$rc, TeXLabel["r_c", tickFontSize]}}, None}},
  AspectRatio  -> 1,
  ImageSize    -> 8 $cm,
  ImagePadding -> {{40, 8}, {38, 3}},
  Epilog -> {
    (* the two coupling strengths used in panels (b) and (c) *)
    {Black,       Dashed, Thickness[0.004], Line[{{0.01, 1.4}, {0.22, 1.4}}]},
    {Black,       Dashed, Thickness[0.004], Line[{{0.01, 0.3}, {0.22, 0.3}}]},
    (* d_c2: above it, remote tipping; below it, only a classical cascade *)
    {Darker[Red], Dashed, Thickness[0.004], Line[{{0.01, 0.6}, {0.22, 0.6}}]},
    {Darker[Red], FontFamily -> "Times", FontSize -> 8,
     Text[TeXLabel["d_c2", 9], {0.028, 0.635}]}}];

(* ---------------- legend ----------------
   The published panel carries a hand-built legend: eight rounded
   Rectangle swatches, each labelled with the snapshot letter a-g of
   Fig. 2, assembled with Graphics/Inset at tuned Scaled coordinates
   (legendMarkerShapesSM / graphicalLegendWithBackgrouondSM2 in the
   draft notebook).  That construction is fragile under head-less
   rendering, so the built-in SwatchLegend is used instead. *)

swatchLegend = SwatchLegend[
  Reverse[$StateCountColors][[1 ;; Length[stateCounts]]],
  Style[#, 8, FontFamily -> "Times"] & /@ stateCounts,
  LegendLabel -> Style["# stable states", 8, FontFamily -> "Times"],
  LegendMarkerSize -> 8];

(* ---------------- export ---------------- *)

Export[FileNameJoin[{outDir, "Fig3a_StabilityMap.pdf"}],
  Legended[stabilityMap, Placed[swatchLegend, Right]], ImageSize -> 8 $cm];
Print["[Fig3a] wrote Fig3a_StabilityMap.pdf"];

(* also without the legend, for use as a bare panel *)
Export[FileNameJoin[{outDir, "Fig3a_StabilityMap_nolegend.pdf"}],
  stabilityMap, ImageSize -> 8 $cm];
Print["[Fig3a] wrote Fig3a_StabilityMap_nolegend.pdf"];
Print["[Fig3a] done."];
