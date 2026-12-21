---
venue: IROS
year: 2023
repo: raulgarcia66__ClutteredEnvPathOpt.jl
url: https://github.com/raulgarcia66/ClutteredEnvPathOpt.jl
commit: 4b22faa
paper: Combinatorial Disjunctive Constraints for Obstacle Avoidance in Path Planning
languages: Julia
ros: none
upstream_docker: none
replication_files: Dockerfile, docker/Project.toml, docker/patch_solvers.sh, docker/demo/run_demo.jl
base_image: julia:1.6.7-bullseye
gpu_required: "no"
data: bundled (69 obstacle scenario files in test/obstacle files)
demo: recomputes Table III and Table II formulation sizes over the paper's 69 scenarios x 1/2/3 obstacles, the scenario-47 biclique cover of Table I, then solves the scenario-47 footstep MIQCQP with IB-merged, IB-original and big-M using SCIP instead of Gurobi
run_command: docker build --progress=plain -t osrr/raulgarcia66__clutteredenvpathopt.jl:demo . && docker run --rm --cpus=3 -e NVIDIA_VISIBLE_DEVICES=void osrr/raulgarcia66__clutteredenvpathopt.jl:demo
result: partial
result_detail: "Table III: 18/18 averages within 0.3 % of the paper (17 equal to 2 decimals), Table II formulation sizes equal, scenario-47 cover equals Table I (8/8 bicliques), 0/207 invalid covers; RESULT: PASS. Solve times not reproduced: Gurobi swapped for SCIP, scenario 47 only; all 3 methods hit the 300 s limit (gap 4.3-4.9 relative, objective near 0) with 19-step plans as in Fig. 6"
fixes: Gurobi replaced by SCIP 8.0.3 (MIQCQP) and HiGHS/GLPK (LPs) in an image-only copy of src/stepper.jl; SOC constraints bridged to quadratic (SOCtoNonConvexQuadBridge) because SCIP.jl lacks SOC; unused deps dropped (PyPlot, StatsPlots, CSV, DataFrames, CDDLib, Triangle, Match, IterTools); compat pinned to mid-2023 (JuMP 1.12, MOI 1.18, Plots 1.38.17, GR 0.72) because current GR fails to precompile on Julia 1.6; headless GR (GKSwstype=100)
image_size: 1.75 GB
build_minutes: 7
work_minutes: 85
date: "2026-12-21"
---

## Summary

ClutteredEnvPathOpt.jl is the Julia library of Garcia, Hicks and Huchette (IROS 2023,
arXiv:2312.02016). It partitions the free space of the unit square into triangles (constrained
Delaunay triangulation), computes a biclique cover of the partition's conflict graph with a
planar-separator-based algorithm, and uses it for an ideal "independent branching" (IB) MIP
formulation of footstep-to-region assignment inside a Deits–Tedrake style footstep MIQCQP,
compared with big-M.

The image recomputes the paper's deterministic results over the authors' 69 bundled obstacle
scenarios and reproduces them exactly: Table III (18 averages), the formulation-size rows of
Table II, and the scenario-47 biclique cover of Table I (identical 8 bicliques). The solve-time
part of Table II needs Gurobi 9.1.2 (licensed); with SCIP instead, scenario 47 was solved with
the three methods and every method stopped at the paper's 300 s time limit with a 19-step plan
(the paper's Fig. 6 also uses 19 of 25 steps). The solve-time comparison (fastest counts, timeouts,
mean times) was not reproduced, so the result is **partial**.

## Repository

- Julia package, `Project.toml` without committed Manifest (`.gitignore` excludes it); last commit
  4b22faa, July 2023. Depends on Gurobi in `src/stepper.jl` (MIQCQP, big-M LPs, Polyhedra library).
- `src/biclique.jl` (`find_biclique_cover`, `biclique_merger`), `src/separator.jl`,
  `src/obstacles.jl` (`gen_obstacle_from_file`, `construct_graph_delaunay`), `src/stepper.jl`
  (`solve_steps`, `get_M_A_b`), `src/plotting.jl`.
- Paper experiments: `test/finaltesting.jl` — `biclique_cover_merger_stats` (line 289),
  `solve_time_stats` (line 425, parameters N = 25, Q_g, Q_r, q_t = -0.05, d1 = d2 = 0.1,
  TimeLimit = 300), seeds `star_4 ∪ star_3 \ {119}` (lines 368–373), i.e. 69 scenarios.
  Interactive scripts (plot windows, `png` into `./Experiments/...`), not runnable as-is.
- Paper: arXiv:2312.02016v1, text extracted to plain text for the comparison. Experimental
  setup: Julia 1.6.1, Gurobi 9.1.2, i7 1.8 GHz, 8 GB RAM, 5 min limit (paper lines 553–556).

## Steps

1. Read README, `Project.toml`, `src/`, `test/finaltesting.jl`; found the paper on arXiv
   (search for author + IROS 2023) and extracted Tables I–III.
2. **Target and pass criterion (written in this log before the first run):**
   - Table III: all 18 averages (vertices, BC original, BC merged, BC reduction %, free faces,
     FF halfspaces; 1/2/3 obstacles; 69 scenarios) within 2 % relative of the paper.
   - Table I: scenario 47 has 13 vertices, 15 free faces, merged cover of size 8 (original 15).
   - No instance with an invalid biclique cover.
   - Solve-time part (Table II times) with SCIP instead of Gurobi: reported, not part of PASS;
     it cannot give success because the solver differs.
3. Triage: no neural networks; Gurobi is licensed → swap for free solvers (SCIP handles
   MIQCQP with indicator constraints; HiGHS cannot do quadratic constraints).
4. Dockerfile on `julia:1.6.7-bullseye` (paper: Julia 1.6.1; 1.6 also keeps the Set/Dict
   iteration order the cover algorithm depends on). Package copied into the image;
   `docker/patch_solvers.sh` rewrites the copy of `src/stepper.jl` (Gurobi → SCIP for
   `solve_steps` with `limits/gap` = MIPGap 0.05, `limits/time` = TimeLimit; HiGHS for
   the big-M LPs of `get_M_A_b`; GLPK for Polyhedra) and swaps in `docker/Project.toml`.
   Precompile with `JULIA_NUM_PRECOMPILE_TASKS=3`; runs as non-root user `demo`.
5. Build 1 failed: current registry resolved GR 0.73 / Plots 1.40, and GR failed to precompile
   on Julia 1.6:
   `ERROR: LoadError: syntax: type declarations on global variables are not yet supported ... GR/src/GR.jl:282`.
   Fix: compat pins to mid-2023 releases (JuMP ~1.12.0, MathOptInterface ~1.18.0,
   Plots ~1.38.17, GR ~0.72.9, HiGHS ~1.5.2, GLPK ~1.1.2, SCIP ~0.11.14, Triangulate ~2.2.0;
   resolved Polyhedra 0.7.8, LightGraphs 1.3.5, PiecewiseLinearOpt 0.4.2, SCIP_jll 800.0.301).
6. Build 2: precompiled fine; my load check `using ClutteredEnvPathOpt, SCIP` failed (SCIP is a
   package dependency, not in the default environment) → check only `using ClutteredEnvPathOpt`.
   Build 3 OK. The demo then failed with `Package LightGraphs not found` (same reason) → use
   `ClutteredEnvPathOpt.LightGraphs`.
7. Run 1 (time limit 60 s): Part A printed PASS; Part B failed for all methods:
   `Constraints of type MathOptInterface.VectorAffineFunction{Float64}-in-MathOptInterface.SecondOrderCone are not supported by the solver.`
   SCIP.jl 0.11 has no SOC support → the patch adds
   `JuMP.add_bridge(model, MOI.Bridges.Constraint.SOCtoNonConvexQuadBridge)` before the
   variables in both `solve_steps` methods (cone radius is the constant d, so the constraint
   is the same convex disc).
8. Run 2 (60 s limit): all three methods returned feasible plans at the time limit
   (merged 17 steps obj 0.577, full 19 steps obj -0.005, big-M 17 steps obj 3.26).
9. Run 3 (default command, paper's 300 s limit): results below. Part A output (instances.tsv)
   is byte-identical across runs 1 and 3 (`cmp`).

Every container ran with `--cpus=3` and `-e NVIDIA_VISIBLE_DEVICES=void`; precompilation used at
most 3 tasks (`JULIA_NUM_PRECOMPILE_TASKS=3`). No GPU used.

## Result

Run 3 (log of the default run), Part A:

```
[demo] Table III, 1 obstacle(s), n = 69:
[demo]   Vertices             paper    8.57  ours    8.57  rel.diff   0.1 %  ok
[demo]   B.C. Original        paper    7.19  ours    7.19  rel.diff   0.0 %  ok
[demo]   B.C. Merged          paper    4.62  ours    4.62  rel.diff   0.1 %  ok
[demo]   B.C. Reduction (%)   paper   35.00  ours   34.89  rel.diff   0.3 %  ok
[demo]   Free Faces           paper    8.33  ours    8.33  rel.diff   0.0 %  ok
[demo]   F.F. Halfspaces      paper   25.00  ours   25.00  rel.diff   0.0 %  ok
[demo]   Table II binaries   (IB, IB orig, big-M): paper 115.58 179.71 208.33 | ours 115.58 179.71 208.33
[demo]   Table II cont. var. (IB lambdas = N*vertices): paper 214.13 | ours 214.13
[demo]   Table II inequalities (IB, IB orig, big-M): paper 231.16 359.42 625.00 | ours 231.16 359.42 625.00
[demo] Table III, 2 obstacle(s), n = 69:
[demo]   Vertices             paper   12.71  ours   12.71  rel.diff   0.0 %  ok
[demo]   B.C. Original        paper   14.06  ours   14.06  rel.diff   0.0 %  ok
[demo]   B.C. Merged          paper    7.69  ours    7.70  rel.diff   0.1 %  ok
[demo]   B.C. Reduction (%)   paper   44.75  ours   44.75  rel.diff   0.0 %  ok
[demo]   Free Faces           paper   14.36  ours   14.36  rel.diff   0.0 %  ok
[demo]   F.F. Halfspaces      paper   43.09  ours   43.09  rel.diff   0.0 %  ok
[demo]   Table II binaries   (IB, IB orig, big-M): paper 192.39 351.45 359.06 | ours 192.39 351.45 359.06
[demo]   Table II cont. var. (IB lambdas = N*vertices): paper 317.75 | ours 317.75
[demo]   Table II inequalities (IB, IB orig, big-M): paper 384.78 702.90 1077.17 | ours 384.78 702.90 1077.17
[demo] Table III, 3 obstacle(s), n = 69:
[demo]   Vertices             paper   16.61  ours   16.61  rel.diff   0.0 %  ok
[demo]   B.C. Original        paper   19.70  ours   19.70  rel.diff   0.0 %  ok
[demo]   B.C. Merged          paper    9.65  ours    9.65  rel.diff   0.0 %  ok
[demo]   B.C. Reduction (%)   paper   50.73  ours   50.73  rel.diff   0.0 %  ok
[demo]   Free Faces           paper   19.84  ours   19.84  rel.diff   0.0 %  ok
[demo]   F.F. Halfspaces      paper   59.52  ours   59.52  rel.diff   0.0 %  ok
[demo]   Table II binaries   (IB, IB orig, big-M): paper 241.30 492.39 496.01 | ours 241.30 492.39 496.01
[demo]   Table II cont. var. (IB lambdas = N*vertices): paper 415.22 | ours 415.22
[demo]   Table II inequalities (IB, IB orig, big-M): paper 482.61 984.78 1488.04 | ours 482.61 984.78 1488.04
[demo] instances with an invalid biclique cover: 0 of 207
[demo] Scenario 47, 2 obstacle(s): vertices 13, free faces 15, cover original 15, merged 8
[demo] Scenario 47 merged biclique cover (paper Table I lists 8 levels):
[demo]   A = [1, 2]  B = [11, 12]
[demo]   A = [2, 10, 13]  B = [4, 5, 6, 7, 8]
[demo]   A = [2, 3, 4, 11]  B = [6, 9, 13]
[demo]   A = [3, 7]  B = [1, 9, 12]
[demo]   A = [3, 11]  B = [1, 5, 6, 7, 8, 9]
[demo]   A = [4, 7]  B = [1, 9]
[demo]   A = [8, 12]  B = [1, 5, 6, 10]
[demo]   A = [9, 12]  B = [3, 5, 10]
[demo] Table I check (scenario 47: 13 vertices, 15 free faces, merged cover size 8): ok
```

The 8 bicliques are the same sets as the 8 levels of the paper's Table I (only the order differs).
The Table II size rows are N = 25 times Table III quantities (binaries: N·BC merged, N·BC original,
N·free faces; continuous λ: N·vertices; inequalities: 2N·BC, N·FF halfspaces); the paper's
numbers follow exactly that rule, so they are a consequence of matching Table III. The only
visible difference is BC reduction for 1 obstacle (34.89 vs 35.00 %); a different rounding or
averaging in the paper? Not confirmed.

Part B, scenario 47 with 2 obstacles, SCIP 8.0.3, MIPGap 0.05, 300 s limit, 3 CPUs:

| Method | Run 2 (60 s limit) | Run 3 (300 s limit) | Footsteps used (run 3) |
| --- | --- | --- | --- |
| IB merged cover | TIME_LIMIT, obj 0.5773, 17 steps | TIME_LIMIT, obj -0.0266, rel. gap 4.90 | 19 of 25 |
| IB original cover | TIME_LIMIT, obj -0.0050, 19 steps | TIME_LIMIT, obj -0.0396, rel. gap 4.28 | 19 of 25 |
| big-M | TIME_LIMIT, obj 3.2586, 17 steps | TIME_LIMIT, obj -0.0394, rel. gap 4.50 | 19 of 25 |

```
[demo]   seed 47 nobs 2 merged (used merged): TIME_LIMIT obj -0.0266  time  300.00 s  gap 4.9007  footsteps used 19 of 25
[demo]   seed 47 nobs 2 full   (used full  ): TIME_LIMIT obj -0.0396  time  300.00 s  gap 4.2835  footsteps used 19 of 25
[demo]   seed 47 nobs 2 bigM   (used bigM  ): TIME_LIMIT obj -0.0394  time  300.00 s  gap 4.4951  footsteps used 19 of 25
[demo] RESULT: PASS (Table III within 2 %: true; Table I scenario 47: true; invalid covers: 0)
```

Paper vs ours:

| Quantity | Paper | Ours | Source |
| --- | --- | --- | --- |
| Table III, 18 averages | see above | 17 equal to 2 decimals, 1 at 0.3 % | Table III; run 3 log, lines 3–32 |
| Table II formulation sizes (27 values) | see above | all equal | Table II |
| Scenario 47: vertices / free faces / cover orig / merged | 13 / 15 / 15 / 8 | 13 / 15 / 15 / 8 | Sec. IV text, Table I |
| Scenario 47 bicliques | 8 listed | identical 8 | Table I |
| Scenario 47 footsteps used | 19 of 25 (Fig. 6, optimal) | 19 of 25 for all methods, not proven optimal | Fig. 6 |
| Table II solve times (fastest, timeouts, mean, std) | e.g. 2 obstacles: big-M 4 timeouts, mean 55.74 s; IB 49 timeouts | not reproduced (SCIP, one scenario, all 3 time out) | Table II |

## How to reproduce

```
git clone -b osrr-replication https://github.com/OpenSourceRoboticsRepos/raulgarcia66__ClutteredEnvPathOpt.jl.git
cd raulgarcia66__ClutteredEnvPathOpt.jl
docker build --progress=plain -t osrr/raulgarcia66__clutteredenvpathopt.jl:demo .
docker run --rm --cpus=3 -e NVIDIA_VISIBLE_DEVICES=void osrr/raulgarcia66__clutteredenvpathopt.jl:demo
# keep the TSV outputs:
docker run --rm --cpus=3 -e NVIDIA_VISIBLE_DEVICES=void -e DEMO_OUT_DIR=/out -v <out>:/out \
  osrr/raulgarcia66__clutteredenvpathopt.jl:demo
# more solves, e.g. 1 obstacle on three scenarios, 120 s each:
docker run --rm --cpus=3 -e NVIDIA_VISIBLE_DEVICES=void -e DEMO_SOLVE_SEEDS=1,3,47 \
  -e DEMO_SOLVE_NOBS=1 -e DEMO_TIME_LIMIT=120 osrr/raulgarcia66__clutteredenvpathopt.jl:demo
```

Part A takes about 3 min on 3 CPUs; Part B up to 3 × the time limit (about 16 min in total with
defaults). `DEMO_SOLVE_SEEDS=none` skips Part B.

## Limitations / notes

- **Solver substitution:** Gurobi 9.1.2 (licensed) replaced by SCIP 8.0.3 for the MIQCQP (same
  relative gap 0.05 and 300 s limit) and by HiGHS / GLPK for the LPs. The LP swap cannot change
  the big-M values or halfspace counts (they match the paper). The MIQCQP swap matters: within
  300 s SCIP reached none of the 5 % gaps on scenario 47, where the paper reports an optimal
  plan. The relative gap is large partly because the optimal objective is close to 0 (about
  -0.04), so 5 % is a tight absolute gap. SCIP's SOC handling goes through
  `SOCtoNonConvexQuadBridge`; SCIP sees a quadratic constraint, not a cone; does this slow it
  down? Not confirmed. Solve times would also differ with CPU (paper: i7 1.8 GHz, 8 GB).
- Only scenario 47 (2 obstacles) was solved; the paper's 207 × 3 solves (up to about 52 h at 300 s
  each) were not attempted, so the paper's claims on fastest counts and 40–50 % faster instances
  are not checked.
- Upstream tracked files are untouched; the solver swap is applied to a copy inside the image
  (`docker/patch_solvers.sh`, fails if any non-comment Gurobi reference remains).
- The repo has no Manifest; versions are pinned through `[compat]` in `docker/Project.toml`
  (mid-2023). Julia 1.6.7 instead of the paper's 1.6.1.
- `test/runtests.jl` was not run: it is an interactive script (Gurobi, plot windows), not a test
  suite.
- No plots are written by the demo (Fig. 3–6 not regenerated).

## Reviewer note (2026-12-21)

Checked: the logs of runs 1 and 3 print `[demo] RESULT: PASS` with the 1-obstacle reduction 34.89 % against 35.00 % and 0 of 207 invalid covers; the `instances.tsv` outputs of runs 1 and 3 are byte-identical. The `solves.tsv` output of run 3 shows all three formulations at TIME_LIMIT (300 s) with relative gaps 4.90 / 4.28 / 4.50 and 19 footsteps each.

The result stays `partial`: the combinatorial part (Tables I and III, Table II sizes) is reproduced, but the paper's main result, the Gurobi solve-time comparison of Table II, is not: SCIP replaced the licensed Gurobi, only scenario 47 was solved, and no formulation reached the 5 % gap within 300 s.
