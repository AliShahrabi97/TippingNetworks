#!/usr/bin/env wolframscript
(* ::Package:: *)

(* ==================================================================
   Fig1_Companion_TenNode_CuspPatterns.wls
   ------------------------------------------------------------------
   NOT A NUMBERED FIGURE OF THE PAPER.

   This is a companion to Fig1_TwoNode_CuspPatterns.wls, kept because
   it is the most useful worked example of what the fixed-point machin-
   ery in ../src/TippingCascade.wl is for.  Figure 1 traces the cusp
   pattern of a two-element system, where everything can also be done
   by hand.  Exactly the same three calls -- TippingEquations,
   TippingFixedPoints, NodeBranches -- applied to the ten-element
   network of Fig. 2 produce the cusp pattern of any node you like
   against the forcing of the source, with no change of method:

       branches = NodeBranches[A, source, targets, rValues, d]

   Here the source is node 5 of the ORIGINAL labelling of Example 2
   (TenNodeRawExampleGraph[]; it is node 1 after the relabelling used
   in Figs. 2-4), and the target nodes are 3, 4, 6, 7 and 8 -- i.e.
   nodes at increasing topological distance from the source.  In the
   strong-coupling regime each of them folds over at a DIFFERENT value
   of r_5, all of them below r_c: that staircase of folds is the reverse
   tipping cascade of Fig. 2 seen one node at a time.

   The nodes are solved simultaneously: the full ten-dimensional system
   is solved once per r, so tracing five targets costs the same as
   tracing one.  (The draft notebook ran five separate sweeps.)

   Runtime: ~5-10 min for the two couplings on 4 cores; the state
   tables are cached in ../data/state_tables so re-runs are instant.
   ================================================================== *)

dir = DirectoryName[$InputFileName];
If[dir === "" || dir === $Failed, dir = Directory[]];
Get[FileNameJoin[{dir, "..", "src", "TippingCascade.wl"}]];
outDir   = FileNameJoin[{dir, "..", "output"}];
cacheDir = FileNameJoin[{dir, "..", "data", "state_tables"}];
Do[If[! DirectoryQ[p], CreateDirectory[p]], {p, {outDir, cacheDir}}];


(* ---------------- parameters ---------------- *)

sourceNode = 5;                     (* original labelling: the forced node *)
targets    = {3, 4, 6, 7, 8};
dCascade   = 0.3;
dRemote    = 1.4;
rValues    = Range[-0.42, 0.42, 0.002];

graph = TenNodeRawExampleGraph[];
A     = Normal[AdjacencyMatrix[graph]];

(* ---------------- style ---------------- *)

tickFontSize  = 10;
labelFontSize = 12;
unstableColor = Orange;
rcColor       = Darker[Cyan];
figSize       = 8 $cm;
branchThick   = Thickness[Scaled[0.007]];
dashedThick   = Thickness[Scaled[0.005]];
rcGuide       = Directive[DotDashed, dashedThick, rcColor];

xTicks[labelLeft_] := {-0.4,
  {-$rc, If[labelLeft, TeXLabel["-r_c", tickFontSize], None], 0.61, rcGuide}, 0,
  { $rc, TeXLabel["r_c", tickFontSize], 0.61, rcGuide}, 0.4};

(* ---------------- branches (cached) ---------------- *)

(* NodeBranches returns nested lists of {r, x} pairs; cache them as
   WL expressions so the shape survives a round trip. *)
cachedBranches[d_, nodes_] :=
  Module[{file = FileNameJoin[{cacheDir, "TenNodeBranches_d" <> ToString[d] <> ".wxf"}]},
    If[FileExistsQ[file],
      Import[file, "WXF"],
      Print["[Fig1-companion] solving ", Length[rValues], " ten-dimensional systems at d = ", d,
            " (a few minutes) ..."];
      With[{res = NodeBranches[A, sourceNode, nodes, rValues, d]},
        Export[file, res, "WXF"]; res]]];

allNodes        = Union[{sourceNode}, targets];
branchesRemote  = cachedBranches[dRemote,  allNodes];
branchesCascade = cachedBranches[dCascade, allNodes];

(* ---------------- plotting ---------------- *)

branchPlot[branchData_, node_Integer, labelLeft_: False, opts___] :=
  ListLinePlot[
    Join @@ branchData,
    PlotStyle -> Join[
      ConstantArray[Directive[branchThick, Dashed, unstableColor], Length[branchData[[1]]]],
      ConstantArray[Directive[branchThick, Black], Length[branchData[[2]]]]],
    Frame -> True, Axes -> False,
    FrameStyle -> Directive[Black],
    FrameTicksStyle -> Directive[Black, tickFontSize, FontFamily -> "Times"],
    FrameTicks -> {{Automatic, None}, {xTicks[labelLeft], None}},
    FrameLabel -> {TeXLabel["r_5", labelFontSize],
                   TeXLabel["x^*_" <> ToString[node], labelFontSize]},
    PlotRange -> {{-0.4, 0.4}, All},
    ImageSize -> figSize,
    ImagePadding -> {{40, 8}, {38, 3}},
    opts];

stableUnstableLegend = LineLegend[
  {Directive[branchThick, Black], Directive[branchThick, Dashed, unstableColor]},
  {Style["Stable", 8, FontFamily -> "Times"], Style["Unstable", 8, FontFamily -> "Times"]},
  LegendMarkerSize -> 14, LegendLayout -> "Row"];

save[name_, g_] := (
  Export[FileNameJoin[{outDir, name <> ".pdf"}], g, ImageSize -> figSize];
  Print["[Fig1-companion] wrote ", name, ".pdf"]);

(* the source node itself -- the reference hysteresis loop *)
save["Fig1companion_TenNode_Source_x5_d1.4",
  Legended[branchPlot[branchesRemote[sourceNode], sourceNode, True],
    Placed[stableUnstableLegend, Below]]];

(* each target, strong coupling: the folds march down below r_c *)
Do[
  save["Fig1companion_TenNode_Target_x" <> ToString[node] <> "_d1.4",
    branchPlot[branchesRemote[node], node]],
  {node, targets}];

(* one target in the cascade regime, for contrast: the fold sits at r_c *)
save["Fig1companion_TenNode_Target_x3_d0.3",
  branchPlot[branchesCascade[3], 3]];

(* ---------------- where each target folds ---------------- *)

(* Where does each node tip?  Follow, for r >= 0, the LOWEST stable value of
   that node -- the branch continued from the all-untipped state x_i = 0 --
   and report the first r at which it jumps above x0 = 0.5.  (Taking the
   minimum over the whole r range instead would pick up the coexisting upper
   branch, which exists down to r = -r_c and says nothing about tipping.)
   Printed rather than plotted: this is the quantitative statement behind the
   reverse cascade that Fig. 2 shows graphically. *)
foldPoint[branchData_] :=
  Module[{byR, crossings},
    byR = Min /@ GroupBy[Select[Join @@ branchData[[2]], #[[1]] >= 0 &], First -> Last];
    crossings = Select[Normal[byR], Last[#] > $x0 &];
    If[crossings === {}, Missing["NeverTips"], Min[Keys[crossings]]]];

Print["[Fig1-companion] lowest r_5 >= 0 at which each node leaves the untipped branch (x0 = ", $x0, "):"];
Print["  d = ", dRemote,  " : ", AssociationMap[foldPoint[branchesRemote[#]] &,  allNodes]];
Print["  d = ", dCascade, " : ", AssociationMap[foldPoint[branchesCascade[#]] &, allNodes]];
Print["  r_c = ", $rc];
Print["[Fig1-companion] done."];
