#!/usr/bin/env wolframscript
(* ::Package:: *)

(* ==================================================================
   Fig5_step1_NetworkEnsembles.wls
   ------------------------------------------------------------------
   Figure 5, step 1 of 3: BUILD THE NETWORK ENSEMBLES

   Figure 5 is produced by a three-stage pipeline:

     step 1 (this script)  generate the random network ensembles
     step 2                run the quasi-static tipping sweep on them
                           -- this is the expensive one, days of CPU
     step 3                turn the sweep output into the figure

   Here we generate, for N = 100 nodes and 100 realisations each:

     * acyclic directed Erdos-Renyi, <k> in {1, 1.5, 2, 2.5, 3, 3.5, 4}
       -> panels (a) and (c)
     * cyclic directed Erdos-Renyi, Watts-Strogatz (beta = 0.2) and
       Barabasi-Albert (m = 2), <k> in {2, 2.5}
       -> panel (b)

   In every realisation the source node is drawn uniformly from the
   ROOT nodes (in-degree 0, out-degree > 0), so that the forcing always
   enters the network from outside any feedback structure and the
   ensembles are comparable across topologies.  For Watts-Strogatz the
   draw is made from twice as many candidate graphs and those without a
   root node are discarded, since a rewired ring often has none.

   For the acyclic ER ensembles a second file per <k> stores the
   longest-path distance from the source to every reachable node, which
   is what the remoteness R of panel (c) is normalised by.  It is saved
   separately because computing it is much slower than drawing the
   graph.

   ------------------------------------------------------------------
   REPRODUCIBILITY
   ------------------------------------------------------------------
   The seeds below are the ones used for the published ensembles.  Note
   that SeedRandom fixes the stream, not the mapping from stream to
   graph: a different Wolfram version can produce different graphs from
   the same seed.  Ensembles regenerated here are therefore statisti-
   cally equivalent to, but not necessarily identical with, the ones
   behind the published figure.  If you want the published numbers
   exactly, use the distributed data files.

   Runtime: ~10-20 min, dominated by the longest-path tables.
   Output:  ../data/ensembles
   ================================================================== *)

dir = DirectoryName[$InputFileName];
If[dir === "" || dir === $Failed, dir = Directory[]];
Get[FileNameJoin[{dir, "..", "src", "TippingCascade.wl"}]];
ensDir = FileNameJoin[{dir, "..", "data", "ensembles"}];
If[! DirectoryQ[ensDir], CreateDirectory[ensDir]];

overwriteExisting = False;   (* True regenerates files that are already there *)


(* ---------------- parameters ---------------- *)

netSize = 100;
ensSize = 100;

kAll  = Range[1., 4., 0.5];    (* acyclic ER: the full <k> sweep of panel (a) *)
kPair = {2., 2.5};             (* cyclic ER / WS / BA: only <k> = 2 and 2.5 *)

seedAcyclicER = 202501;        (* incremented once per <k> *)
seedOther     = 202502;

betaWS = 0.2;                  (* Watts-Strogatz rewiring probability *)
mBA    = 2;                    (* Barabasi-Albert seed clique size *)

(* The "SourceParent" in the file names is the source-selection rule (a parent
   / root node); "Exclusive" marks the WS variant that additionally discards
   graphs without any root. *)
fileName[stem_, k_] := stem <> "_E" <> ToString[ensSize] <> "_N" <> ToString[netSize] <>
                       "_K" <> ToString[k] <> ".m";

writeEnsemble[stem_, k_, data_] :=
  Module[{path = FileNameJoin[{ensDir, fileName[stem, k]}]},
    If[FileExistsQ[path] && ! overwriteExisting,
      Print["[Fig5-1] keeping existing ", FileNameTake[path]],
      Export[path, data];
      Print["[Fig5-1] wrote ", FileNameTake[path]]]];

existing[stem_, k_] := FileExistsQ[FileNameJoin[{ensDir, fileName[stem, k]}]];


(* ---------------- acyclic ER, the main sweep ---------------- *)

Do[
  Module[{k = kAll[[j]], ens},
    SeedRandom[seedAcyclicER + j - 1];
    If[existing["ER_Acy_SourceParent", k] && ! overwriteExisting,
      Print["[Fig5-1] keeping existing ", fileName["ER_Acy_SourceParent", k]],
      ens = SelectRootSource /@ (AdjacencyMatrix /@
              AcyclicDirectedERGraphs[netSize, k, ensSize]);
      writeEnsemble["ER_Acy_SourceParent", k, ens]]],
  {j, 1, Length[kAll]}];

(* longest-path distances from the source, needed for the remoteness R *)
Do[
  Module[{k = kAll[[j]], stem = "WithRemotenesses_ER_Acy_SourceParent", ens},
    If[existing[stem, k] && ! overwriteExisting,
      Print["[Fig5-1] keeping existing ", fileName[stem, k]],
      Print["[Fig5-1] longest-path table for acyclic ER, <k> = ", k, " ..."];
      ens = Import[FileNameJoin[{ensDir, fileName["ER_Acy_SourceParent", k]}]];
      writeEnsemble[stem, k, ParallelMap[LongestPathDistances @@ # &, ens]]]],
  {j, 1, Length[kAll]}];


(* ---------------- cyclic ER, WS and BA for panel (b) ---------------- *)

Do[
  Module[{k = kPair[[j]], seed = seedOther + j - 1},

    (* cyclic ER: a root node is not guaranteed, SelectRootSource returns 0 then *)
    SeedRandom[seed];
    If[! (existing["ER_SourceParent", k] && ! overwriteExisting),
      writeEnsemble["ER_SourceParent", k,
        SelectRootSource /@ (AdjacencyMatrix /@ DirectedERGraphs[netSize, k, ensSize])]];

    (* Watts-Strogatz: oversample and keep the first ensSize graphs that do
       have a root node *)
    SeedRandom[seed];
    If[! (existing["WS_SourceParentExclusive_P" <> ToString[betaWS], k] && ! overwriteExisting),
      writeEnsemble["WS_SourceParentExclusive_P" <> ToString[betaWS], k,
        Take[
          Select[SelectRootSource /@ (AdjacencyMatrix /@
                   DirectedWattsStrogatzGraphs[netSize, betaWS, k, 2 ensSize]),
            #[[2]] != 0 &],
          UpTo[ensSize]]]];

    (* Barabasi-Albert *)
    SeedRandom[seed];
    If[! (existing["BA_SourceParent_m" <> ToString[mBA], k] && ! overwriteExisting),
      writeEnsemble["BA_SourceParent_m" <> ToString[mBA], k,
        SelectRootSource /@ (AdjacencyMatrix /@
          DirectedBAGraphs[netSize, mBA, k, ensSize])]]],
  {j, 1, Length[kPair]}];


(* ---------------- summary ---------------- *)

Print["[Fig5-1] ensembles present in ", ensDir, ":"];
Print["  ", Length[FileNames["*.m", ensDir]], " files"];

Do[
  Module[{path = FileNameJoin[{ensDir, fileName["ER_Acy_SourceParent", k]}], ens},
    If[FileExistsQ[path],
      ens = Import[path];
      Print["  acyclic ER <k> = ", k,
            ": ", Length[ens], " graphs, mean degree ",
            N @ Mean[Total[Normal[#[[1]]], 2] & /@ ens]/netSize,
            ", ", Count[ens[[All, 2]], 0], " without a root node"]]],
  {k, kAll}];

Print["[Fig5-1] done.  Next: Fig5_step2_FirstTippingSweep.wls (SLOW -- read its header)."];
