# ClutteredEnvPathOpt.jl (Garcia, Hicks, Huchette, IROS 2023) - headless replication image.
#
# Build:
#   docker build --progress=plain -t osrr/raulgarcia66__clutteredenvpathopt.jl:demo .
# Run the demo (CPU only; Table III/I recomputation + scenario-47 footstep MIQCQP with SCIP):
#   docker run --rm --cpus=3 -e NVIDIA_VISIBLE_DEVICES=void \
#     osrr/raulgarcia66__clutteredenvpathopt.jl:demo
# Options (environment variables, see docker/demo/run_demo.jl):
#   -e DEMO_TIME_LIMIT=300  -e DEMO_SOLVE_SEEDS=47  -e DEMO_SOLVE_NOBS=2
#   -e DEMO_METHODS=merged,full,bigM  -e DEMO_OUT_DIR=/out (with -v <dir>:/out)
#
# The paper used Julia 1.6.1 + Gurobi 9.1.2. Gurobi is licensed, so the package copy in
# the image is patched (docker/patch_solvers.sh) to use SCIP for the MIQCQP and
# HiGHS/GLPK for the small LPs. Upstream tracked files are not modified.
FROM julia:1.6.7-bullseye

ENV JULIA_DEPOT_PATH=/opt/julia-depot \
    JULIA_PKG_PRECOMPILE_AUTO=0 \
    JULIA_NUM_PRECOMPILE_TASKS=3 \
    GKSwstype=100

COPY Project.toml LICENSE README.md /opt/ClutteredEnvPathOpt/
COPY src /opt/ClutteredEnvPathOpt/src
COPY ["test/obstacle files", "/opt/ClutteredEnvPathOpt/test/obstacle files"]
COPY docker /opt/ClutteredEnvPathOpt/docker

RUN bash /opt/ClutteredEnvPathOpt/docker/patch_solvers.sh /opt/ClutteredEnvPathOpt \
 && julia -e 'using Pkg; Pkg.develop(path="/opt/ClutteredEnvPathOpt"); Pkg.precompile()' \
 && julia -e 'using ClutteredEnvPathOpt; println("package loads")' \
 && chmod -R a+rX /opt/julia-depot /opt/ClutteredEnvPathOpt

RUN useradd -m -u 1000 demo
USER demo
WORKDIR /home/demo
# User depot first (writable), shared precompiled depot second.
ENV JULIA_DEPOT_PATH=/home/demo/.julia:/opt/julia-depot

CMD ["julia", "/opt/ClutteredEnvPathOpt/docker/demo/run_demo.jl"]
