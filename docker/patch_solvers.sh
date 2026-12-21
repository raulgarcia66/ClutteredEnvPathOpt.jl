#!/usr/bin/env bash
# Swap the licensed Gurobi solver for free ones in a COPY of the package
# (used at image build time; the upstream tracked files are never edited).
#   - MIQCQP footstep model (solve_steps): Gurobi -> SCIP
#       "MIPGap"    -> "limits/gap"   (same relative gap, default 0.05)
#       "TimeLimit" -> "limits/time"  (seconds)
#       "LogFile"   -> dropped (SCIP output silenced with display/verblevel=0)
#       SOC reachability constraints bridged to quadratic constraints
#       (MOI SOCtoNonConvexQuadBridge; the cone radius is a constant, so the
#       constraint is the same convex disc x^2 + y^2 <= d^2)
#   - big-M LP over the unit cell (get_M_A_b): Gurobi -> HiGHS
#   - Polyhedra default library LP solver: Gurobi -> GLPK (as in obstacles.jl)
# Usage: patch_solvers.sh <package dir>
set -euo pipefail
pkg="$1"
f="$pkg/src/stepper.jl"

perl -0pi -e '
  s/using JuMP, Gurobi, PiecewiseLinearOpt/using JuMP, PiecewiseLinearOpt\nimport SCIP, HiGHS, GLPK/;
  s/DefaultLibrary\{Rational\{Int64\}\}\(Gurobi\.Optimizer\)/DefaultLibrary{Rational{Int64}}(GLPK.Optimizer)/g;
  s/optimizer_with_attributes\(Gurobi\.Optimizer, "OutputFlag" => 0\)/optimizer_with_attributes(HiGHS.Optimizer, "output_flag" => false)/g;
  s/optimizer_with_attributes\(Gurobi\.Optimizer, "MIPGap"=>MIPGap, "TimeLimit"=>TimeLimit,"LogFile"=>LogFile\)/optimizer_with_attributes(SCIP.Optimizer, "limits\/gap"=>Float64(MIPGap), "limits\/time"=>Float64(TimeLimit), "display\/verblevel"=>0)/g;
  s/optimizer_with_attributes\(Gurobi\.Optimizer, "LogFile" => LogFile\)/optimizer_with_attributes(SCIP.Optimizer, "display\/verblevel"=>0)/g;
  s/(\n(\s*)JuMP\.\@variable\(model, x\[1:N\]\))/\n$2# SCIP has no native SOC support in SCIP.jl: bridge to a quadratic constraint\n$2JuMP.add_bridge(model, MOI.Bridges.Constraint.SOCtoNonConvexQuadBridge)$1/g;
' "$f"

test "$(grep -c 'SOCtoNonConvexQuadBridge' "$f")" -eq 2

cp "$(dirname "$0")/Project.toml" "$pkg/Project.toml"

# Fail if any non-comment line still references Gurobi.
if grep -rn "Gurobi" "$pkg/src" | grep -v '^[^:]*:[0-9]*:[[:space:]]*#' ; then
  echo "patch_solvers.sh: Gurobi references remain" >&2
  exit 1
fi
echo "patch_solvers.sh: Gurobi replaced by SCIP/HiGHS/GLPK in $f"
