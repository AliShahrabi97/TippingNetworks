#!/usr/bin/env wolframscript
(* ::Package:: *)

(* ==================================================================
   Fig5_step3_TopologyScaling.wls
   ------------------------------------------------------------------
   Figure 5 -- "Topology-dependent scaling of remote tipping in complex
   networks", panels exported separately.

     (a)  P(d)      remote-tipping probability, acyclic ER (N = 100),
                    <k> from 1 to 4
     (b)  P(d)      acyclic-free comparison across topologies at
                    <k> = 2.5: cyclic ER, Watts-Strogatz, Barabasi-Albert
     (c)  <R>(d)    average remoteness, acyclic ER, <k> from 1 to 4

   P is the fraction of ensemble members in which the FIRST node to tip
   is not the forced source node.  R is the longest-path distance from
   the source to the nearest tipped node, normalised by the largest
   longest-path distance from the source to any node it can reach; the
   average is over the ensemble.  Error bars are standard errors
   (MeanAround).

   This script only post-processes: it reads the output of
   Fig5_step2_FirstTippingSweep.wls from
       ../data/ensembles_first_tipping
   together with the longest-path tables written by
   Fig5_step1_NetworkEnsembles.wls in
       ../data/ensembles
   Neither is part of the git repository (see .gitignore).

   Runtime: seconds if the remoteness tables are cached, a few minutes
   the first time (remoteness has to be evaluated per realisation).
   ================================================================== *)

dir = DirectoryName[$InputFileName];
If[dir === "" || dir === $Failed, dir = Directory[]];
Get[FileNameJoin[{dir, "..", "src", "TippingCascade.wl"}]];
outDir  = FileNameJoin[{dir, "..", "output"}];
ensDir  = FileNameJoin[{dir, "..", "data", "ensembles"}];
dataDir = FileNameJoin[{dir, "..", "data", "ensembles_first_tipping"}];
If[! DirectoryQ[outDir], CreateDirectory[outDir]];


(* ---------------- parameters ---------------- *)

netSize = 100;
ensSize = 100;

kAll  = {1., 1.5, 2., 2.5, 3., 3.5, 4.};
kOne  = 2.5;

acyclicDRange = {0.2, 1.6};
otherDRange   = {0.2, 1.2};
couplingSteps = 100;

acyclicDGrid = Subdivide[acyclicDRange[[1]], acyclicDRange[[2]], couplingSteps];
otherDGrid   = Subdivide[otherDRange[[1]],   otherDRange[[2]],   couplingSteps];

(* ---------------- file layout ---------------- *)

tippingFile[sub_, stem_, dRange_, k_] := FileNameJoin[{dataDir, sub,
  "epsiFixed0_d" <> ToString[dRange[[1]]] <> "to" <> ToString[dRange[[2]]] <> "_" <>
  stem <> "_E" <> ToString[ensSize] <> "_N" <> ToString[netSize] <>
  "_K" <> ToString[k] <> ".m"}];

remotenessFile[sub_, stem_, dRange_, k_] := FileNameJoin[{dataDir, sub,
  "Remoteness_epsiFixed0_d" <> ToString[dRange[[1]]] <> "to" <> ToString[dRange[[2]]] <> "_" <>
  stem <> "_E" <> ToString[ensSize] <> "_N" <> ToString[netSize] <>
  "_K" <> ToString[k] <> ".m"}];

distancesFile[k_] := FileNameJoin[{ensDir,
  "WithRemotenesses_ER_Acy_SourceParent_E" <> ToString[ensSize] <>
  "_N" <> ToString[netSize] <> "_K" <> ToString[k] <> ".m"}];

require[f_] := If[! FileExistsQ[f],
  Print["[Fig5-3] ERROR: missing ", f];
  Print["        Run Fig5_step1 / Fig5_step2 first, or restore the data directory."];
  Exit[1], f];


(* ---------------- panel (a): P vs d, acyclic ER ---------------- *)

probabilityCurve[sub_, stem_, dRange_, k_, dGrid_] :=
  Transpose[{dGrid, RemoteTippingProbability[Import[require[tippingFile[sub, stem, dRange, k]]]]}];

Print["[Fig5-3] reading acyclic ER tipping data ..."];
curvesPa = Table[
  probabilityCurve["ER_Acy_dEffects_eps0", "ER_Acy_SourceParent", acyclicDRange, k, acyclicDGrid],
  {k, kAll}];

(* ---------------- panel (b): P vs d across topologies ---------------- *)

Print["[Fig5-3] reading cyclic ER / WS / BA tipping data ..."];
topologies = {{"ER", "ER_dEffects_eps0", "ER_SourceParent"},
              {"WS", "WS_dEffects_eps0", "WS_SourceParent"},
              {"BA", "BA_dEffects_eps0", "BA_SourceParent"}};
curvesPb = Table[
  probabilityCurve[t[[2]], t[[3]], otherDRange, kOne, otherDGrid],
  {t, topologies}];

(* ---------------- panel (c): <R> vs d, acyclic ER ---------------- *)

(* Remoteness per realisation.  Cached, because evaluating it means one
   Remoteness call per (coupling, realisation) pair. *)
remotenessLists[k_] :=
  Module[{cache = remotenessFile["ER_Acy_dEffects_eps0", "ER_Acy_SourceParent", acyclicDRange, k],
          tipped, ensemble},
    If[FileExistsQ[cache],
      Import[cache],
      Print["[Fig5-3] computing remoteness for acyclic ER, <k> = ", k, " ..."];
      (* tipped node sets: [[coupling, realisation, {r,{s,tipped}}, 2, 2]] *)
      tipped = Import[require[tippingFile["ER_Acy_dEffects_eps0", "ER_Acy_SourceParent",
                 acyclicDRange, k]]][[All, All, 2, 2]];
      (* per realisation: {reachable set, longest-path distances} *)
      ensemble = {VertexOutComponent[AdjacencyGraph[#[[1]]], {#[[2]]}], #[[3]]} & /@
                   Import[require[distancesFile[k]]];
      With[{res = Map[Remoteness[#[[1]], #[[2, 1]], #[[2, 2]]] &,
                    MapThread[List, {#, ensemble}] & /@ tipped, {2}]},
        Export[cache, res];
        res]]];

Print["[Fig5-3] reading / computing remoteness ..."];
curvesR = Table[
  Transpose[{acyclicDGrid, MeanAround /@ remotenessLists[k]}],
  {k, kAll}];


(* ---------------- style ---------------- *)

(* the seven <k> colours of the published figure *)
degreeColors = {Lighter[Blue, 1/3], Orange, Darker[Cyan, 1/4], Darker[Green, 1/3],
                Lighter[Brown, 1/4], Darker[Red, 1/6], Purple};
(* panel (b): ER, WS, BA *)
topologyColors = degreeColors[[{1, 4, 6}]];

tickFontSize  = 10;
labelFontSize = 12;
panelSize     = (13.5/2) $cm;
padding       = {{40, 6}, {36, 4}};

(* the dashed guide at d ~ 1.04 marks where P saturates in the published panels *)
saturationTick = {1.04, None, 0.4, Directive[Dashed]};

pointPlot[curves_, colors_, xTicks_, xRange_, yLabelTeX_String] :=
  ListPlot[curves,
    PlotStyle       -> (Directive[#, PointSize -> 0.01] & /@ colors),
    Frame           -> True, Axes -> False,
    FrameStyle      -> Directive[Black],
    FrameTicksStyle -> Directive[Black, FontSize -> tickFontSize, FontFamily -> "Times"],
    FrameTicks      -> {{{0, 0.5, 1}, None}, {xTicks, None}},
    FrameLabel      -> {TeXLabel["d", labelFontSize], TeXLabel[yLabelTeX, labelFontSize]},
    PlotRange       -> {xRange, Full},
    AspectRatio     -> 9/21,
    ImageSize       -> panelSize,
    ImagePadding    -> padding,
    IntervalMarkers      -> {"Bars"},
    IntervalMarkersStyle -> Directive[Thickness[0.003]]];

degreeLegend = PointLegend[degreeColors,
  Style[#, 8, FontFamily -> "Times"] & /@ kAll,
  LegendLayout -> {"Row", 2}, LegendMarkerSize -> 6,
  LegendLabel -> Style["\[LeftAngleBracket]k\[RightAngleBracket]", 9, FontFamily -> "Times"]];

topologyLegend = PointLegend[topologyColors,
  Style[#, 8, FontFamily -> "Times"] & /@ topologies[[All, 1]],
  LegendLayout -> "Row", LegendMarkerSize -> 6];

panelA = pointPlot[curvesPa, degreeColors,
  {0.2, 0.5, 0.8, 1.1, saturationTick, 1.4}, {0.19, 1.151}, "P"];
panelB = pointPlot[curvesPb, topologyColors,
  {0.2, 0.5, 0.8, 1.1}, {0.19, 1.151}, "P"];
panelC = pointPlot[curvesR, degreeColors,
  {0.2, 0.5, 0.8, 1.1, saturationTick, 1.4}, {0.19, 1.61}, "\\langle R \\rangle"];

(* ---------------- export ---------------- *)

save[name_, g_] := (
  Export[FileNameJoin[{outDir, name <> ".pdf"}], g, ImageSize -> panelSize];
  Print["[Fig5-3] wrote ", name, ".pdf"]);

save["Fig5a_RemoteProbability_AcyclicER", Legended[panelA, Placed[degreeLegend, Below]]];
save["Fig5b_RemoteProbability_Topologies", Legended[panelB, Placed[topologyLegend, Below]]];
save["Fig5c_Remoteness_AcyclicER", Legended[panelC, Placed[degreeLegend, Below]]];

(* ---------------- report ---------------- *)

atCoupling[curve_, d_] := curve[[First @ Ordering[Abs[curve[[All, 1]] - d], 1], 2]];

Print["[Fig5-3] P at d = 0.6, acyclic ER by <k>: ",
  Association @ MapThread[#1 -> atCoupling[#2, 0.6] &, {kAll, curvesPa}]];
Print["[Fig5-3] P at d = 0.6, <k> = 2.5 by topology: ",
  Association @ MapThread[#1 -> atCoupling[#2, 0.6] &, {topologies[[All, 1]], curvesPb}]];
Print["[Fig5-3] <R> at d = 1.0, acyclic ER by <k>: ",
  Association @ MapThread[#1 -> atCoupling[#2, 1.0] &, {kAll, curvesR}]];
Print["[Fig5-3] done."];
