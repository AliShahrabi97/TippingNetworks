#!/usr/bin/env wolframscript
(* ::Package:: *)

(* ==================================================================
   Fig2_TenNode_ReverseCascade.wls
   ------------------------------------------------------------------
   Figure 2 -- "Reverse tipping cascade in a directed network"

   Seven snapshots (a)-(g) of the ten-element network of Example 2 at
   a fixed strong coupling d = 1.4 > d_c2, as the forcing r_1 on the
   source node (node 1) is raised.  Filled circles are tipped nodes
   (x_i > x0 at equilibrium); the node that has just tipped at this
   value of r_1 is drawn larger and red.  Tipping runs 10, 9, 8, 7,
   {6,5}, {4,3,2}, 1 -- i.e. from the topologically most distant node
   back towards the forced one.

   Unlike Figs. 1 and 3, this panel is produced from EXACT TIME
   INTEGRATION rather than from the fixed-point equations: for every
   snapshot the network is integrated from x_i = 0 to t = 150 with
   NDSolve and the node states are read off at the end.  Both routes
   agree, which is the point -- the staircase of the bifurcation
   diagram in Fig. 3c is what the dynamics actually does.

   Runtime: a few seconds.       Requires no files in ../data.
   ================================================================== *)

dir = DirectoryName[$InputFileName];
If[dir === "" || dir === $Failed, dir = Directory[]];
Get[FileNameJoin[{dir, "..", "src", "TippingCascade.wl"}]];
outDir = FileNameJoin[{dir, "..", "output"}];
If[! DirectoryQ[outDir], CreateDirectory[outDir]];


(* ---------------- parameters ---------------- *)

sourceNode       = 1;
coupling         = 1.4;          (* > d_c2 ~= 0.6 : remote tipping regime *)
integrationTime  = 150;          (* long enough to settle at every r_1 below *)
tippingThreshold = $x0;          (* a node counts as tipped once x_i > 1/2 *)

(* The seven snapshots: {r_1, nodes that have just tipped, panel letter}.
   The r_1 values sit just above the critical values
   r_1c = (0.0524, 0.0634, 0.0935, 0.0977, 0.1224, 0.1719, 0.1925). *)
snapshots = {
  {0.060, {10},       "(a)"},
  {0.070, {9},        "(b)"},
  {0.095, {8},        "(c)"},
  {0.110, {7},        "(d)"},
  {0.130, {6, 5},     "(e)"},
  {0.180, {4, 3, 2},  "(f)"},
  {0.195, {1},        "(g)"}};

graph  = TenNodeExampleGraph[];
A      = Normal[AdjacencyMatrix[graph]];
n      = Length[A];
edges  = EdgeList[graph];
downstream = VertexOutComponent[graph, {sourceNode}];

(* ---------------- state of every node at each snapshot ---------------- *)

Clear[xx, tt];
equilibriumState[r_] :=
  Module[{sol},
    sol = First @ NDSolve[
      {TippingODEs[xx, tt, A, sourceNode, coupling, r],
       TippingInitialConditions[xx, 0, ConstantArray[0., n]]},
      Table[xx[i], {i, 1, n}], {tt, 0, integrationTime}];
    Table[xx[i][integrationTime], {i, 1, n}] /. sol];

states = equilibriumState[#] & /@ snapshots[[All, 1]];

Print["[Fig2] tipped nodes per snapshot (d = ", coupling, "):"];
Do[Print["  ", snapshots[[k, 3]], "  r_1 = ", snapshots[[k, 1]],
         "  tipped = ", Flatten @ Position[states[[k]], _?(# > tippingThreshold &)]],
  {k, 1, Length[snapshots]}];

(* ---------------- drawing ---------------- *)

baseSize  = 0.63;      (* vertex radius in graph coordinates *)
largeSize = 0.73;      (* the node that has just tipped *)

(* custom arrowhead, as in the published figure *)
arrowHead = Graphics[Polygon[{{{-1, 1/2}, {0, 0}, {-1, -1/2}}}]];

nodeGraphic[filled_, size_, outlineColor_, fillColor_] :=
  Graphics[{
    outlineColor, Thickness[0.15], Circle[{0, 0}, size],
    Opacity[If[filled, 1, 0]], fillColor, Disk[{0, 0}, size]}];

snapshotGraph[state_, newlyTipped_, panelColor_, showLabels_: False] :=
  Module[{sizes, outline, fill, labelStyle},
    sizes   = Table[If[MemberQ[newlyTipped, v], largeSize, baseSize], {v, n}];
    (* nodes the source cannot reach are outlined in black *)
    outline = Table[If[MemberQ[downstream, v], panelColor, Black], {v, n}];
    fill    = Table[If[MemberQ[newlyTipped, v], Red, panelColor], {v, n}];
    labelStyle = Table[
      v -> Directive[If[MemberQ[newlyTipped, v], White, panelColor],
                     If[MemberQ[newlyTipped, v], 6, 7], Bold, FontFamily -> "Times"],
      {v, n}];
    Graph[Range[n], edges,
      GraphLayout    -> "LayeredDigraphEmbedding",
      VertexSize     -> Table[v -> sizes[[v]], {v, n}],
      VertexShape    -> Table[
        v -> nodeGraphic[state[[v]] > tippingThreshold, sizes[[v]], outline[[v]], fill[[v]]],
        {v, n}],
      (* as in the published figure, the node numbers are shown on the first
         panel only -- afterwards the layout alone identifies the nodes *)
      VertexLabels     -> If[showLabels, Table[v -> Placed[v, Center], {v, n}], None],
      VertexLabelStyle -> labelStyle,
      EdgeShapeFunction -> Function[{pts, e},
        {Arrowheads[{{1.7*0.03*(Min[sizes]/0.8), 1, {arrowHead, 1}}}],
         Thickness[0.013], Arrow[pts, Min[sizes] - 0.24]}],
      EdgeStyle -> Directive[Black, Opacity[1]]]
  ];

(* The lightning bolt marking the externally forced node.  The rotation is
   applied to the Polygon inside the Graphics rather than to the Graphics
   itself: Rotate[Graphics[...]] silently drops out when used as an Inset. *)
lightning = Graphics[
  {Red, EdgeForm[Opacity[0]],
   Rotate[Polygon[{{0, 0}, {1, 3}, {0.5, 3}, {1.5, 6}, {0.5, 6}, {1, 9},
                   {0, 7}, {0.5, 7}, {0, 4}, {0.5, 4}}], 1.4, {0.75, 4.5}]},
  PlotRange -> All, AspectRatio -> Automatic, ImageSize -> 20];

panelSize = (18/7) $cm;

panel[k_] :=
  Show[snapshotGraph[states[[k]], snapshots[[k, 2]], $SnapshotColors[[k]], k == 1],
    ImageSize    -> panelSize,
    ImagePadding -> {{5, 3}, {6, 6}},
    AspectRatio  -> 1,
    Epilog -> Join[
      {Inset[Text[Style[snapshots[[k, 3]], FontFamily -> "Times", FontSize -> 12]],
         Scaled[{0.07, 0.06}]]},
      If[k == 1, {Inset[lightning, Scaled[{0.15, 0.92}], Automatic, Scaled[{0.26, 0.26}]]}, {}]]];

(* ---------------- export ---------------- *)

save[name_, g_, size_: panelSize] := (
  Export[FileNameJoin[{outDir, name <> ".pdf"}], g, ImageSize -> size];
  Print["[Fig2] wrote ", name, ".pdf"]);

Do[save["Fig2" <> StringTake[snapshots[[k, 3]], {2}] <> "_TenNode_Snapshot_r"
        <> ToString[snapshots[[k, 1]]], panel[k]],
  {k, 1, Length[snapshots]}];

(* The published figure is the seven snapshots in a single framed row.
   Set to False if the assembled row does not render cleanly -- the
   individual panels above are the primary output. *)
assembleCombined = True;

If[assembleCombined,
  save["Fig2_TenNode_ReverseCascade",
    GraphicsRow[Table[panel[k], {k, 1, Length[snapshots]}],
      Frame -> All, FrameStyle -> Directive[Gray, Thin],
      Spacings -> -3, ImagePadding -> {{2, 2}, {2, 2}},
      ImageSize -> 18 $cm],
    18 $cm]];

Print["[Fig2] done."];
