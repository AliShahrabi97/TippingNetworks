#!/usr/bin/env wolframscript
(* ::Package:: *)

(* ==================================================================
   Fig1_TwoNode_CuspPatterns.wls
   ------------------------------------------------------------------
   Figure 1 -- "Tipping cascades and remote tipping in coupled systems"

     (a)  x_1^*  vs  r_1                      (the forced source node)
     (b)  x_2^*  vs  r_1  at d = 0.3          (domino cascade)
     (c)  x_2^*  vs  r_1  at d = 2.7          (remote tipping)

   Two elements with unidirectional coupling  x_1 -> x_2  (Example 1).
   Because node 1 has no incoming edge, panel (a) is independent of d.

   ------------------------------------------------------------------
   NOTE ON THE COUPLING STRENGTH OF PANEL (c)
   ------------------------------------------------------------------
   The caption of Fig. 1 in the manuscript states d = 1.4 for panel (c).
   The published panel was in fact produced with d = 2.7, and that is
   what is reproduced here.  The figure itself settles it: node 2 tips
   at r_1 ~= 0.113, where the lower branch of node 1 sits at
   x_1 ~= 0.0697, and the remote-tipping condition d x_1 = r_c then
   gives d = 0.19245 / 0.0697 ~= 2.76.  With d = 1.4 the transition
   would fall near r_1 ~= 0.155 instead.  Set dRemote below to 1.4 to
   see the difference.

   ------------------------------------------------------------------
   A HIGHER-DIMENSIONAL EXAMPLE OF THE SAME MACHINERY
   ------------------------------------------------------------------
   SourceTargetBranches used here is dimension-agnostic.  The companion
   script

       Fig1_Companion_TenNode_CuspPatterns.wls

   runs exactly the same analysis on the ten-node network of Fig. 2,
   tracing the cusp pattern of five different target nodes against the
   forcing of a single source.  It is not a numbered figure of the
   paper; it is there to show how the same three calls scale up.

   Runtime: a few seconds.       Requires no files in ../data.
   ================================================================== *)

dir = DirectoryName[$InputFileName];
If[dir === "" || dir === $Failed, dir = Directory[]];
Get[FileNameJoin[{dir, "..", "src", "TippingCascade.wl"}]];
outDir = FileNameJoin[{dir, "..", "output"}];
If[! DirectoryQ[outDir], CreateDirectory[outDir]];


(* ---------------- parameters ---------------- *)

dCascade = 0.3;    (* d_c1 < d < d_c2 : classical domino cascade *)
dRemote  = 2.7;    (* d > d_c2        : remote tipping (see note above) *)
rValues  = Range[-0.42, 0.42, 0.002];

graph = TwoNodeExampleGraph[];
A     = Normal[AdjacencyMatrix[graph]];

(* ---------------- style ---------------- *)

tickFontSize  = 10;
labelFontSize = 12;
unstableColor = Orange;
rcColor       = Darker[Cyan];
figSize       = 8 $cm;
padding       = {{37, 7}, {38, 1}};
plotRange     = {{-0.4, 0.4}, All};
dashedThick   = Thickness[Scaled[0.005]];
branchThick   = Thickness[Scaled[0.007]];
biPointR      = 0.015;                   (* radius of the saddle-node markers *)

(* The dot-dashed vertical guides at +-r_c are tick specifications, so that
   they span the frame exactly.  Panel (a) labels the left guide "-r_c";
   panels (b) and (c) carry a plain -0.2 tick instead and leave the guide
   unlabelled, as in the published figure. *)
rcGuide = Directive[DotDashed, dashedThick, rcColor];

xTicksSource = {-0.4,
  {-$rc, TeXLabel["-r_c", tickFontSize], 0.61, rcGuide}, 0,
  { $rc, TeXLabel["r_c", tickFontSize], 0.61, rcGuide}, 0.4};

xTicksTarget = {-0.4, -0.2,
  {-$rc, None, 0.61, rcGuide}, 0,
  { $rc, TeXLabel["r_c", tickFontSize], 0.61, rcGuide}, 0.4};

(* same guides, every label suppressed -- for the stacked panels above the
   bottom one, whose x axis is shared *)
xTicksSilent = {{-0.4, None},
  {-$rc, None, 0.61, rcGuide}, {0, None},
  { $rc, None, 0.61, rcGuide}, {0.4, None}};

(* ---------------- fixed-point branches ---------------- *)

Print["[Fig1] tracing branches for d = ", dCascade, " ..."];
branchesCascade = SourceTargetBranches[A, 1, 2, rValues, dCascade];
Print["[Fig1] tracing branches for d = ", dRemote, " ..."];
branchesRemote = SourceTargetBranches[A, 1, 2, rValues, dRemote];

(* branchData = {unstableBranches, stableBranches} for one node *)
branchPlot[branchData_, yTicks_, xTicks_, yLabel_String, opts___] :=
  ListLinePlot[
    Join @@ branchData,
    PlotStyle -> Join[
      ConstantArray[Directive[branchThick, Dashed, unstableColor], Length[branchData[[1]]]],
      ConstantArray[Directive[branchThick, Black], Length[branchData[[2]]]]],
    Frame -> True, Axes -> False,
    FrameStyle -> Directive[Black],
    FrameTicksStyle -> Directive[Black, tickFontSize, FontFamily -> "Times"],
    FrameTicks -> {{yTicks, None}, {xTicks, None}},
    FrameLabel -> {TeXLabel["r_1", labelFontSize], TeXLabel[yLabel, labelFontSize]},
    PlotRange -> plotRange,
    ImageSize -> figSize,
    ImagePadding -> padding,
    opts];

(* half-filled circle marking a saddle-node point; `lower` selects which
   half is black (the stable side of the fold) *)
foldMarker[{rr_, xx_}, lower_: True] := {
  unstableColor, Disk[{rr, xx}, Scaled[{biPointR, biPointR GoldenRatio}]],
  Black, Disk[{rr, xx}, Scaled[{biPointR, biPointR GoldenRatio}],
    If[lower, {Pi, 2 Pi}, {0, Pi}]]};

(* ---------------- panel (a): x_1^* ---------------- *)

panelA = branchPlot[branchesCascade[[1]], {0, 0.5, 1}, xTicksSource, "x^*_1",
  Epilog -> {
    foldMarker[{-$rc, 0.78867}, False],
    foldMarker[{ $rc, 0.21132}, True],
    {Black, Disk[{-$rc, -0.081}, Scaled[{biPointR, biPointR GoldenRatio}]]},
    {Black, Disk[{ $rc,  1.075}, Scaled[{biPointR, biPointR GoldenRatio}]]},
    FontFamily -> "Times", FontSize -> tickFontSize,
    Text["C", Scaled[{0.215, 0.70}]],
    Text["A", Scaled[{0.790, 0.30}]],
    Text["B", Scaled[{0.790, 0.83}]],
    Text["D", Scaled[{0.215, 0.15}]],
    {Darker[Red], Arrow[BezierCurve[{{$rc, 0.3132}, {$rc, 1.0}}]]}}];

(* ---------------- panel (b): x_2^*, domino cascade ---------------- *)

panelB = branchPlot[branchesCascade[[2]], {0, 0.5, 1}, xTicksTarget, "x^*_2",
  Epilog -> {
    foldMarker[{ 0.192, 0.040}, True],
    {unstableColor, Disk[{0.192, 0.44}, Scaled[{biPointR, biPointR GoldenRatio}]]},
    foldMarker[{ 0.192, 1.035}, True],
    foldMarker[{-0.192, 1.090}, False],
    {unstableColor, Disk[{-0.130, 0.21}, Scaled[{biPointR, biPointR GoldenRatio}]]}}];

(* ---------------- panel (c): x_2^*, remote tipping ---------------- *)

(* r_1 at which node 2 tips: the smallest r with d x_1^*(r) = r_c *)
rTipRemote = 0.113;

panelC = branchPlot[branchesRemote[[2]], {0, 0.4, 0.8, 1.2}, xTicksTarget, "x^*_2",
  Epilog -> {
    foldMarker[{-0.171, 0.78867}, False],
    foldMarker[{rTipRemote, 0.21132}, True],
    foldMarker[{ 0.192, 1.18}, True],
    foldMarker[{-0.192, 1.41}, False],
    {Darker[Red], Arrow[BezierCurve[{{rTipRemote, 0.3132}, {rTipRemote, 1.05}}]]}}];

(* ---------------- legend ----------------
   The published figure uses a legend drawn by hand out of Graphics
   primitives and placed with Inset/Scaled coordinates:

     legGraphics = Graphics[{
        {unstableColor, Thickness[0.035], Dashed, Line[{{0, 0}, {0.07, 0.07}}]},
        {Black, Thickness[0.035], Line[{{0, 0.1}, {0.07, 0.17}}]},
        {FontSize -> 8, FontFamily -> "Times", Text["Unstable", {0.17, 0.025}]},
        {FontSize -> 8, FontFamily -> "Times", Text["Stable",   {0.15, 0.125}]}},
        ImageSize -> 2 $cm];
     ... Inset[legGraphics, Scaled[{0.313, 1.07}], Automatic, Scaled[{1/6.3, 1/6.3}]]

   Hand-placed insets like that are fragile when the notebook is
   rendered head-less by wolframscript, so the scripts here use the
   built-in legend instead.  The block above is kept for reference. *)

stableUnstableLegend = LineLegend[
  {Directive[branchThick, Black], Directive[branchThick, Dashed, unstableColor]},
  {Style["Stable", 8, FontFamily -> "Times"], Style["Unstable", 8, FontFamily -> "Times"]},
  LegendMarkerSize -> 14, LegendLayout -> "Column"];

(* row variant, placed below the stacked column so that it cannot collide
   with the curves whatever the panel proportions turn out to be *)
stableUnstableLegendRow = LineLegend[
  {Directive[branchThick, Black], Directive[branchThick, Dashed, unstableColor]},
  {Style["Stable", 8, FontFamily -> "Times"], Style["Unstable", 8, FontFamily -> "Times"]},
  LegendMarkerSize -> 14, LegendLayout -> "Row"];

(* ---------------- export ---------------- *)

save[name_, g_, size_: figSize] := (
  Export[FileNameJoin[{outDir, name <> ".pdf"}], g, ImageSize -> size];
  Print["[Fig1] wrote ", name, ".pdf"]);

save["Fig1a_TwoNode_Source",           Legended[panelA, Placed[stableUnstableLegend, {0.86, 0.32}]]];
save["Fig1b_TwoNode_Target_d0.3",      panelB];
save["Fig1c_TwoNode_Target_d2.7",      panelC];

(* Optional: the stacked three-panel column as it appears in the paper.
   Set to False if the assembled layout does not render cleanly on your
   machine -- the three panels above are the primary output. *)
assembleCombined = True;

If[assembleCombined,
  Module[{stack},
    (* Panel letters are placed inside each frame rather than in the
       enclosing GraphicsColumn: Scaled coordinates on the column depend on
       the surrounding padding and drift between Wolfram versions. *)
    stack = GraphicsColumn[
      {Show[panelA, AspectRatio -> 9/21, FrameLabel -> {None, TeXLabel["x^*_1", labelFontSize]},
         FrameTicks -> {{{0, 0.5, 1}, None}, {xTicksSilent, None}},
         Epilog -> Join[Options[panelA, Epilog][[1, 2]],
           {Inset[Text[Style["(a)", FontSize -> 12, FontFamily -> "Times"]], Scaled[{0.09, 0.80}]]}]],
       Show[panelB, AspectRatio -> 9/21, FrameLabel -> {None, TeXLabel["x^*_2", labelFontSize]},
         FrameTicks -> {{{0, 0.5, 1}, None}, {xTicksSilent, None}},
         Epilog -> Join[Options[panelB, Epilog][[1, 2]],
           {Inset[Text[Style["(b)", FontSize -> 12, FontFamily -> "Times"]], Scaled[{0.09, 0.80}]]}]],
       Show[panelC, AspectRatio -> 9/21,
         FrameLabel -> {TeXLabel["r_1", labelFontSize], TeXLabel["x^*_2", labelFontSize]},
         Epilog -> Join[Options[panelC, Epilog][[1, 2]],
           {Inset[Text[Style["(c)", FontSize -> 12, FontFamily -> "Times"]], Scaled[{0.09, 0.80}]]}]]},
      Spacings -> {-30, -32}, Alignment -> Center,
      ImagePadding -> {{45, 14}, {30, 22}}, ImageSize -> figSize];
    save["Fig1_TwoNode_CuspPatterns",
      Legended[stack, Placed[stableUnstableLegendRow, Below]]]]];

Print["[Fig1] done."];
