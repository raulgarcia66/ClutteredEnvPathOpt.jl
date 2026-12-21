# Headless replication demo for ClutteredEnvPathOpt.jl (Garcia, Hicks, Huchette, IROS 2023,
# "Combinatorial Disjunctive Constraints for Obstacle Avoidance in Path Planning").
#
# Part A (deterministic, no MIP solver): recompute Table III (test-instance averages of
#   vertices, biclique cover sizes, free faces, free-face halfspaces) over the paper's 69
#   obstacle files with 1, 2 and 3 obstacles, Table II formulation sizes derived from them,
#   and the scenario-47 example of Table I.
# Part B (MIQCQP, SCIP instead of Gurobi 9.1.2): solve the footstep plan of scenario 47
#   (paper Fig. 6) with the three methods (IB merged cover, IB original cover, big-M).
#
# Environment variables:
#   DEMO_OUT_DIR      output folder (default: a new temporary directory)
#   DEMO_TIME_LIMIT   per-solve time limit in seconds (default 300, as in the paper)
#   DEMO_SOLVE_SEEDS  comma-separated scenarios for part B (default "47"; "none" skips it)
#   DEMO_SOLVE_NOBS   comma-separated obstacle counts for part B (default "2")
#   DEMO_METHODS      comma-separated methods for part B (default "merged,full,bigM")

using Printf
using Statistics
using ClutteredEnvPathOpt

const CEPO = ClutteredEnvPathOpt
const LightGraphs = CEPO.LightGraphs
const PKG = dirname(dirname(pathof(ClutteredEnvPathOpt)))
const OBS_DIR = joinpath(PKG, "test", "obstacle files")
const OUT = get(ENV, "DEMO_OUT_DIR", "") == "" ? mktempdir() : mkpath(ENV["DEMO_OUT_DIR"])

# The 69 test scenarios (test/finaltesting.jl: star_4 ∪ star_3 minus 119)
star_4 = union(Set([3,4,6,8,12,15,16,20,22,23,24,25,34,36,42,46,47,54,64,66,70,73,75,
                77,78,83,92,94,95,97,98,99,100]), Set(101:120))
star_3 = Set([1,5,9,13,14,17,33,37,39,45,51,53,55,62,80,89,96])
const SEEDS = sort(collect(setdiff(union(star_4, star_3), Set(119))))

load_obstacles(seed, nobs) = gen_obstacle_from_file(seed, nobs, joinpath(OBS_DIR, "Seed $seed.txt"), display_plot=false)

function instance_stats(seed, nobs)
    obstacles = load_obstacles(seed, nobs)
    _, points, graph, _, free_faces = CEPO.construct_graph_delaunay(obstacles, merge_faces=false)
    skeleton = LabeledGraph(graph)
    cover = CEPO.find_biclique_cover(skeleton, free_faces)
    feg = CEPO._find_finite_element_graph(skeleton, CEPO._find_face_pairs(free_faces))
    merged = CEPO.biclique_merger(cover, feg)
    valid = CEPO._is_valid_biclique_cover_diff(feg, cover)[1]
    valid_m = CEPO._is_valid_biclique_cover_diff(feg, merged)[1]
    M, _, _, _ = CEPO.get_M_A_b(points, free_faces)
    return (seed=seed, nobs=nobs, nv=LightGraphs.nv(graph), ff=length(free_faces), bc=length(cover),
            bcm=length(merged), red=100 * (length(cover) - length(merged)) / length(cover),
            hs=length(M), valid=valid, valid_m=valid_m, cover=merged, full_cover=cover)
end

# Paper Table III (rows: vertices, BC original, BC merged, BC reduction %, free faces, FF halfspaces)
const PAPER_T3 = Dict(1 => [8.57, 7.19, 4.62, 35.00, 8.33, 25.00],
                      2 => [12.71, 14.06, 7.69, 44.75, 14.36, 43.09],
                      3 => [16.61, 19.70, 9.65, 50.73, 19.84, 59.52])
# Paper Table II formulation sizes, N = 25 footsteps (IB merged, IB orig, big-M)
const PAPER_T2 = Dict(1 => (bin=[115.58, 179.71, 208.33], cont=214.13, ineq=[231.16, 359.42, 625.00]),
                      2 => (bin=[192.39, 351.45, 359.06], cont=317.75, ineq=[384.78, 702.90, 1077.17]),
                      3 => (bin=[241.30, 492.39, 496.01], cont=415.22, ineq=[482.61, 984.78, 1488.04]))
const T3_NAMES = ["Vertices", "B.C. Original", "B.C. Merged", "B.C. Reduction (%)", "Free Faces", "F.F. Halfspaces"]
const TOL = 0.02   # pass criterion: every Table III average within 2 % (relative) of the paper

println("[demo] ClutteredEnvPathOpt replication demo; output folder: $OUT")
println("[demo] Part A: Table III over $(length(SEEDS)) scenarios x {1,2,3} obstacles")

rows = []
open(joinpath(OUT, "instances.tsv"), "w") do io
    println(io, "seed\tnum_obs\tvertices\tfree_faces\tbc_original\tbc_merged\treduction_pct\tff_halfspaces\tvalid_full\tvalid_merged")
    for nobs in 1:3, seed in SEEDS
        s = instance_stats(seed, nobs)
        push!(rows, s)
        @printf(io, "%d\t%d\t%d\t%d\t%d\t%d\t%.2f\t%d\t%s\t%s\n", s.seed, s.nobs, s.nv, s.ff, s.bc, s.bcm, s.red, s.hs, s.valid, s.valid_m)
    end
end

t3_ok = true
n_invalid = count(r -> !(r.valid && r.valid_m), rows)
N = 25
for nobs in 1:3
    rs = filter(r -> r.nobs == nobs, rows)
    ours = [mean(r.nv for r in rs), mean(r.bc for r in rs), mean(r.bcm for r in rs),
            mean(r.red for r in rs), mean(r.ff for r in rs), mean(r.hs for r in rs)]
    println("[demo] Table III, $nobs obstacle(s), n = $(length(rs)):")
    for (k, name) in enumerate(T3_NAMES)
        p = PAPER_T3[nobs][k]
        rel = abs(ours[k] - p) / p
        ok = rel <= TOL
        global t3_ok &= ok
        @printf("[demo]   %-20s paper %7.2f  ours %7.2f  rel.diff %5.1f %%  %s\n", name, p, ours[k], 100 * rel, ok ? "ok" : "MISMATCH")
    end
    # Table II formulation sizes (footstep-assignment part, N = 25)
    t2 = PAPER_T2[nobs]
    bin = N .* [ours[3], ours[2], ours[5]]
    ineq = 2N .* [ours[3], ours[2]]
    @printf("[demo]   Table II binaries   (IB, IB orig, big-M): paper %.2f %.2f %.2f | ours %.2f %.2f %.2f\n", t2.bin..., bin...)
    @printf("[demo]   Table II cont. var. (IB lambdas = N*vertices): paper %.2f | ours %.2f\n", t2.cont, N * ours[1])
    @printf("[demo]   Table II inequalities (IB, IB orig, big-M): paper %.2f %.2f %.2f | ours %.2f %.2f %.2f\n",
            t2.ineq..., ineq..., N * ours[6])
end
println("[demo] instances with an invalid biclique cover: $n_invalid of $(length(rows))")

# Table I / Fig. 3-6 example: scenario 47 (13 vertices, 15 free faces, merged cover of depth 8)
ex = nothing
for nobs in 1:3
    r = first(filter(r -> r.seed == 47 && r.nobs == nobs, rows))
    @printf("[demo] Scenario 47, %d obstacle(s): vertices %d, free faces %d, cover original %d, merged %d\n", nobs, r.nv, r.ff, r.bc, r.bcm)
    if r.nv == 13 && r.ff == 15
        global ex = r
    end
end
t1_ok = ex !== nothing && ex.bcm == 8
if ex !== nothing
    println("[demo] Scenario 47 merged biclique cover (paper Table I lists 8 levels):")
    for (A, B) in sort(collect(ex.cover), by = p -> (minimum(p.first), minimum(p.second)))
        println("[demo]   A = $(sort(collect(A)))  B = $(sort(collect(B)))")
    end
end
println("[demo] Table I check (scenario 47: 13 vertices, 15 free faces, merged cover size 8): ", t1_ok ? "ok" : "MISMATCH")

# ---------------------------------------------------------------- Part B
seeds_b = get(ENV, "DEMO_SOLVE_SEEDS", "47")
solve_ok = true
if seeds_b != "none"
    tl = parse(Float64, get(ENV, "DEMO_TIME_LIMIT", "300"))
    nobs_b = parse.(Int, split(get(ENV, "DEMO_SOLVE_NOBS", "2"), ","))
    methods = String.(split(get(ENV, "DEMO_METHODS", "merged,full,bigM"), ","))
    # Parameters of solve_time_stats() in test/finaltesting.jl
    f1 = [0.0, 0.08, 0.0]; f2 = [0.0, 0.0, 0.0]; goal = [1.0, 1.0, 0.0]
    Q_g = [20.0 0.0 0.0; 0.0 20.0 0.0; 0.0 0.0 1.0]
    Q_r = [1.0 0.0 0.0; 0.0 1.0 0.0; 0.0 0.0 0.1]
    q_t = -0.05
    println("[demo] Part B: MIQCQP footstep planning with SCIP (paper: Gurobi 9.1.2), N = $N, MIPGap 0.05, time limit $(tl) s")
    open(joinpath(OUT, "solves.tsv"), "w") do io
        println(io, "seed\tnum_obs\tmethod\tmethod_used\tstatus\tobjective\tsolve_time_s\trel_gap\tfootsteps_used")
        for seed in parse.(Int, split(seeds_b, ",")), nobs in nobs_b, method in methods
            obstacles = load_obstacles(seed, nobs)
            local res
            try
                res = solve_steps(obstacles, N, f1, f2, goal, Q_g, Q_r, q_t, p1=[0, 0.0], p2=[0, -0.14],
                                  d1=0.1, d2=0.1, TimeLimit=tl, method=method, partition="CDT", merge_faces=false)
            catch err
                println("[demo]   seed $seed nobs $nobs $method: ERROR $(sprint(showerror, err))")
                println(io, "$seed\t$nobs\t$method\t-\tERROR\t-\t-\t-\t-")
                global solve_ok = false
                continue
            end
            x, y, θ, t, z, stats = res
            status, obj, stime, gap = stats[1], stats[2], stats[3], stats[4]
            used = stats[end]
            num_to_trim = length(filter(tj -> tj > 0.5, t[3:end]))
            steps = (num_to_trim % 2 == 0) ? N - num_to_trim : N - num_to_trim - 1
            @printf("[demo]   seed %d nobs %d %-6s (used %-6s): %-10s obj %.4f  time %7.2f s  gap %.4f  footsteps used %d of %d\n",
                    seed, nobs, method, used, string(status), obj, stime, gap, steps, N)
            println(io, "$seed\t$nobs\t$method\t$used\t$status\t$obj\t$stime\t$gap\t$steps")
            global solve_ok &= (used == method)
        end
    end
end

println("[demo] outputs: $(joinpath(OUT, "instances.tsv"))", seeds_b == "none" ? "" : ", $(joinpath(OUT, "solves.tsv"))")
pass = t3_ok && t1_ok && n_invalid == 0
println("[demo] Part B solves completed with the requested formulation: ", seeds_b == "none" ? "skipped" : (solve_ok ? "yes" : "NO"))
println("[demo] RESULT: ", pass ? "PASS" : "FAIL", " (Table III within 2 %: $(t3_ok); Table I scenario 47: $(t1_ok); invalid covers: $(n_invalid))")
