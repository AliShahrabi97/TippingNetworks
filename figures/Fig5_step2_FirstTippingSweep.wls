#!/usr/bin/env wolframscript
(* ::Package:: *)

(* ==================================================================
   Fig5_step2_FirstTippingSweep.wls
   ------------------------------------------------------------------
   Figure 5, step 2 of 3: THE QUASI-STATIC TIPPING SWEEP

   #####################################################################
   #  THIS IS THE SECOND EXPENSIVE COMPUTATION OF THE PAPER.           #
   #  It integrates a 100-dimensional stiff ODE system repeatedly for  #
   #                                                                   #
   #     4 topologies x (7 or 2) mean degrees x 100 networks           #
   #       x 101 coupling strengths x (however many delta-r steps it    #
   #       takes to reach the first tipping event)                      #
   #                                                                   #
   #  which is of the order of a CPU-week.  It was run once; its        #
   #  output is distributed as data files under                         #
   #     ../data/ensembles_first_tipping                                #
   #  and step 3 reads those.  Run this only if you want to regenerate  #
   #  them, and start with a single topology and a couple of <k>        #
   #  values (edit `jobs` below).                                       #
   #####################################################################

   For each network in an ensemble the protocol is the quasi-static
   sweep of the Methods section:

     start from x_i = 0, raise the forcing r_s on the source node in
     steps of delta_r = 0.005, let the system re-equilibrate after every
     step, and stop at the first step where any node exceeds
     x_threshold = 0.5.

   Recorded per network: the value of r_s at that first tipping event
   and the set of nodes that tipped, as {r_s, {source, tippedNodes}}.
   Panel (a)/(b) count how often the source is NOT among them (the
   remote-tipping probability P); panel (c) measures how far away the
   nearest tipped node is (the remoteness R).

   ------------------------------------------------------------------
   ON "EQUILIBRATED"
   ------------------------------------------------------------------
   IntegrateToEquilibrium stops when max_i |dx_i/dt| has stayed below
   1e-3 for an uninterrupted interval of 35 time units, and never
   integrates past t = 2500.  A simpler criterion -- stop the first
   time max_i |dx_i/dt| drops below the tolerance -- was tried first
   and is not reliable at N = 100: the trajectory passes through
   transient plateaux where the derivative is briefly small but the
   system is nowhere near a fixed point, and the sweep then records a
   tipping event that has not happened.  Requiring the bound to hold
   over a sustained interval removes that failure mode.  This is the
   only equilibrium criterion offered by the package, deliberately.

   The "epsiFixed0" in the output file names is a legacy tag: it marks
   these runs as having no feedback edges (the reverse-coupling
   strength epsilon is zero), which is the case studied in the paper.

   Output: ../data/ensembles_first_tipping
   ================================================================== *)

dir = DirectoryName[$InputFileName];
If[dir === "" || dir === $Failed, dir = Directory[]];
Get[FileNameJoin[{dir, "..", "src", "TippingCascade.wl"}]];
ensDir  = FileNameJoin[{dir, "..", "data", "ensembles"}];
dataDir = FileNameJoin[{dir, "..", "data", "ensembles_first_tipping"}];
If[! DirectoryQ[dataDir], CreateDirectory[dataDir]];


(* ---------------- protocol parameters (Methods) ---------------- *)

deltaR           = 0.005;    (* forcing increment between equilibrations *)
tippingThreshold = 0.5;      (* = x0; a node has tipped once x_i exceeds it *)
equilibriumTol   = 0.001;    (* bound on max_i |dx_i/dt| *)
equilibriumHold  = 35;       (* how long that bound must hold *)
maxIntegration   = 2500;     (* hard cut-off per equilibration *)

netSize = 100;
ensSize = 100;

(* ---------------- what to run ----------------
   {output subdirectory, ensemble file stem, output file stem, d range, <k> list}
   Trim this list to something small for a test run. *)
jobs = {
  {"ER_Acy_dEffects_eps0", "ER_Acy_SourceParent",
   "ER_Acy_SourceParent", {0.2, 1.6}, Range[1., 4., 0.5]},
  {"ER_dEffects_eps0", "ER_SourceParent",
   "ER_SourceParent", {0.2, 1.2}, {2., 2.5}},
  {"WS_dEffects_eps0", "WS_SourceParentExclusive_P0.2",
   "WS_SourceParent", {0.2, 1.2}, {2., 2.5}},
  {"BA_dEffects_eps0", "BA_SourceParent_m2",
   "BA_SourceParent", {0.2, 1.2}, {2., 2.5}}};

couplingSteps = 100;         (* 101 coupling values, as in the published data *)

Print["#####################################################################"];
Print["  Fig5 step 2: this sweep takes days of CPU time."];
Print["  The published output is distributed under"];
Print["    ", dataDir];
Print["  and step 3 reads it directly.  Ctrl-C now unless you mean it."];
Print["#####################################################################"];


(* ---------------- the sweep ---------------- *)

Clear[xx, tt];

sweepOne[A_, source_, d_] :=
  FirstTippingEvent[xx, tt, A, source, d, ConstantArray[0., Length[A]],
    "DeltaR" -> deltaR, "TippingThreshold" -> tippingThreshold,
    "Tolerance" -> equilibriumTol, "HoldTime" -> equilibriumHold,
    "MaxTime" -> maxIntegration];

Do[
  Module[{outSub = job[[1]], ensStem = job[[2]], outStem = job[[3]],
          dLo = job[[4, 1]], dHi = job[[4, 2]], kList = job[[5]],
          outPath, dGrid},
    outPath = FileNameJoin[{dataDir, outSub}];
    If[! DirectoryQ[outPath], CreateDirectory[outPath]];
    dGrid = Subdivide[dLo, dHi, couplingSteps];
    Do[
      Module[{ensFile, outFile, ens, result},
        ensFile = FileNameJoin[{ensDir,
          ensStem <> "_E" <> ToString[ensSize] <> "_N" <> ToString[netSize] <>
          "_K" <> ToString[k] <> ".m"}];
        outFile = FileNameJoin[{outPath,
          "epsiFixed0_d" <> ToString[dLo] <> "to" <> ToString[dHi] <> "_" <>
          outStem <> "_E" <> ToString[ensSize] <> "_N" <> ToString[netSize] <>
          "_K" <> ToString[k] <> ".m"}];
        Which[
          FileExistsQ[outFile],
            Print["[Fig5-2] keeping existing ", FileNameTake[outFile]],
          ! FileExistsQ[ensFile],
            Print["[Fig5-2] SKIP: ensemble ", FileNameTake[ensFile],
                  " missing -- run Fig5_step1_NetworkEnsembles.wls first"],
          True,
            ens = Import[ensFile];
            Print["[Fig5-2] ", outStem, " <k> = ", k, ": ", Length[ens],
                  " networks x ", Length[dGrid], " couplings ..."];
            result = ParallelTable[
              sweepOne[Normal[#[[1]]], #[[2]], d] & /@ ens,
              {d, dGrid}];
            Export[outFile, result];
            Print["[Fig5-2] wrote ", FileNameTake[outFile]]]],
      {k, kList}]],
  {job, jobs}];

Print["[Fig5-2] done.  Next: Fig5_step3_TopologyScaling.wls"];
