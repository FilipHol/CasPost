#!/bin/bash
#PBS -N caspost_frames
#PBS -l select=1:ncpus=8:mem=16gb:scratch_local=20gb
#PBS -l walltime=2:00:00
#PBS -m ae
#
# Draw every plotfile of a Castro run with CasPost on MetaCentrum
# (examples/03_series_and_movie.jl). See docs/setup-guide.md, part 2.
#
# 1. Edit the paths below.
# 2. Submit from a frontend:   qsub metacentrum_job.sh
# 3. Watch it:                 qstat -u $USER
#
# Resources: 8 CPU cores for Julia's threads, 16 GB memory (CasPost with
# CairoMakie needs about 2 GB, plus the variables of two plotfiles at a time),
# 20 GB local scratch for the images. Increase walltime for long runs: one
# 1024 × 2048 plotfile with 3 panels takes a few seconds with 8 threads.

set -e
trap 'clean_scratch' EXIT TERM

# ---------------------------------------------------------------- edit these
JULIA_MODULE=julia/1.12.6                  # the module you installed the packages with
                                           # (setup guide, part 2, section 3)
STORAGE=/storage/brno2/home/$USER          # your home storage (see the login message)
RUN=$STORAGE/runs/my_run                   # folder holding the plotfile directories
OUT=$STORAGE/runs/my_run_frames            # where the images and movies end up
CASPOST=$STORAGE/CasPost                   # your copy of the CasPost repository
# ----------------------------------------------------------------------------

# Julia as on MetaCentrum's Julia page (docs.metacentrum.cz/en/docs/software/sw-list/julia),
# with full paths: on the node, $HOME may be a home on another storage
export HOME=$STORAGE
export JULIA_DEPOT_PATH=$STORAGE/.julia    # packages installed in the interactive job
export JULIA_CPU_THREADS=$PBS_NCPUS        # cores reserved for this job
export TMPDIR=$SCRATCHDIR                  # /tmp on the nodes has a 1 GB quota
module add "$JULIA_MODULE"

cd "$SCRATCHDIR"
# The plotfiles are read in place, each once; the images are written to the
# fast local scratch and copied back at the end. Threads = reserved cores
# (-t auto would take every core of the node).
julia -t "$PBS_NCPUS" --project="$CASPOST/examples" \
    "$CASPOST/examples/03_series_and_movie.jl" "$RUN" "$SCRATCHDIR/frames"

mkdir -p "$OUT"
cp -r "$SCRATCHDIR/frames/." "$OUT/"
echo "images copied to $OUT"
