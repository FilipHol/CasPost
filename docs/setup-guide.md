# Setup guide: Julia, CasPost and MetaCentrum

[← Manual](README.md)

This guide takes you from nothing to plots of your Castro runs: first on your own computer ([part 1](#part-1-your-computer)), then on [MetaCentrum](https://docs.metacentrum.cz), the Czech national grid, where large runs are best processed next to the data ([part 2](#part-2-metacentrum)). No Julia experience is assumed.

Commands for your own computer are shown for Windows (PowerShell) and Linux/macOS (terminal) where they differ.

---

## Part 1: your computer

### 1. Install Julia

Install Julia with **juliaup**, the official installer; it also keeps Julia up to date.

Windows (PowerShell):

```powershell
winget install --name Julia --id 9NJNWW8PVKMN -e -s msstore
```

Linux and macOS:

```bash
curl -fsSL https://install.julialang.org | sh
```

Open a **new** terminal afterwards and check:

```bash
julia --version          # Julia 1.12 or newer is best; CasPost needs 1.10+
```

`juliaup update` updates Julia later; `juliaup status` shows the installed versions.

**Threads.** CasPost reads and draws in parallel when Julia has several threads. On your own computer, start it with `julia -t auto` (on MetaCentrum use the job's cores instead, see [part 2](#3-julia-the-metacentrum-module)), or set it once for good:

- Windows: `[Environment]::SetEnvironmentVariable("JULIA_NUM_THREADS", "auto", "User")`, then open a new terminal;
- Linux/macOS: add `export JULIA_NUM_THREADS=auto` to `~/.bashrc` (or `~/.zshrc`).

### 2. An editor

Any editor works. [VS Code](https://code.visualstudio.com) with the **Julia** extension (search "Julia" in the Extensions panel) is the most comfortable:

- *Julia: Start REPL* (Alt+J Alt+O) opens a Julia session in the editor;
- Shift+Enter runs the current line or block, so you can build a script step by step;
- set the number of threads in the settings: *Julia: Num Threads* = `auto`.

### 3. Get CasPost

With git:

```bash
git clone https://github.com/FilipHol/CasPost CasPost
```

or download the repository as a ZIP from its web page and unpack it to a folder `CasPost`.

Then install what the examples need (once; downloads and precompiles CairoMakie, about 5 minutes):

```bash
cd CasPost
julia --project=examples -e "import Pkg; Pkg.instantiate()"
```

### 4. Try it

```bash
julia --project=examples examples/00_make_demo_data.jl        # writes small demo plotfiles
julia --project=examples examples/01_reading.jl               # prints what is in them
julia -t auto --project=examples examples/02_plotting.jl      # figures in examples/output/02_plotting
julia -t auto --project=examples examples/03_series_and_movie.jl
julia --project=examples examples/04_export.jl
```

Each script is commented; read it next to its output. The [examples README](../examples/README.md) says what each one shows.

### 5. Your own data

Every example takes your plotfiles as an argument:

```bash
julia --project=examples examples/01_reading.jl  path/to/plt00100
julia -t auto --project=examples examples/03_series_and_movie.jl  path/to/run  path/to/frames
```

For your own analysis, copy an example to a folder of your own and change it. To keep your scripts apart from the CasPost folder, give them their own environment ([getting started](getting-started.md#project-environments)):

Make a folder next to `CasPost`, start Julia in it with `julia --project=.`, and run once:

```julia
import Pkg
Pkg.develop(path = "../CasPost")
Pkg.add("CairoMakie")
```

Your scripts in that folder then run with `julia -t auto --project=. my_plots.jl`.

`Pkg.develop(path = …)` uses your copy of CasPost directly: after `git pull` in the CasPost folder, the next Julia session uses the new version.

---

## Part 2: MetaCentrum

MetaCentrum runs your work as **jobs** on its compute nodes. You log in to a **frontend**, prepare files there and submit jobs; the frontends are not for heavy computing, and long processes on them get stopped. Plotting a whole run is a job.

You need a MetaCentrum account; see [docs.metacentrum.cz](https://docs.metacentrum.cz) for how to get one.

### 1. Log in

```bash
ssh <user>@skirit.metacentrum.cz
```

Other frontends work too (`perian`, `tarkil`, `zenith`, …; [list](https://docs.metacentrum.cz/en/docs/computing/infrastructure/frontends)). skirit and perian start in the Brno storage `brno2`, which this guide uses; replace `brno2` with your storage if you use another.

You get a Kerberos ticket when you log in; it lasts 10 hours. If you get *Permission denied* on a `/storage/…` folder later, renew it with `kinit`.

### 2. Storage

- Your home folder is `/storage/brno2/home/<user>` (`~` on skirit). All storages are mounted on every frontend and compute node.
- Storage quotas (size and number of files) are shown at every login and at [my.metacentrum.cz](https://my.metacentrum.cz/storage-spaces).
- Copy large data (Castro runs) **through the storage server**, not through a frontend: `storage-brno2.metacentrum.cz`. Frontends stop large transfers.

```bash
# from your computer: a run to MetaCentrum
rsync -avh --progress path/to/my_run/ <user>@storage-brno2.metacentrum.cz:~/runs/my_run/
# … and images back
rsync -avh --progress <user>@storage-brno2.metacentrum.cz:~/runs/my_run_frames/ ./my_run_frames/
```

If Castro ran on MetaCentrum, the plotfiles are already on a storage; use them where they are.

### 3. Julia: the MetaCentrum module

MetaCentrum provides Julia as a module, set up as described on its [Julia page](https://docs.metacentrum.cz/en/docs/software/sw-list/julia). See which versions there are:

```bash
module avail julia/
```

In December 2026 the list was:

```
julia/0.5.2-gcc    julia/1.4.1-gcc-8.3.0-elo4afr  julia/1.5.3-intel              julia/1.9.4         julia/1.11.3
julia/0.5.2-intel  julia/1.5.3-gcc                julia/1.7.0-gcc-8.3.0-jmtninw  julia/1.10.0-beta2  julia/1.12.6
```

CasPost needs Julia 1.10 or newer and the examples folder 1.11 or newer, so use **`julia/1.12.6`** (`julia/1.11.3` also works; `1.10.0-beta2` is a pre-release, the rest are too old). If a newer 1.x appears later, it works too. Load it by its full name and check it:

```bash
module add julia/1.12.6
julia --version                   # julia version 1.12.6
```

Always give the full name: plain `module add julia` may load an old version. Load the **same version every time**, in jobs too: packages are compiled for one Julia version, and another version compiles them all again.

As on MetaCentrum's page, packages go to your home storage and Julia stays light on the frontends. Add these lines to `~/.bashrc`, so they hold in every session:

```bash
export JULIA_DEPOT_PATH=/storage/brno2/home/$USER/.julia   # packages: the same place on frontends and nodes
export JULIA_CPU_THREADS=1        # frontends: MetaCentrum recommends 1 or 2 cores for Julia
export JULIA_NUM_THREADS=1        # … and 1 thread for Julia's own parallel code
```

Log out and in again. These lines are for the frontend. **In jobs, set the variables again with full paths** (sections 5 and 6), as MetaCentrum's page does in its job example: on a compute node, `$HOME` and `~` can be your home on another storage (the one near the node), with another `.bashrc`, so `~/CasPost` and `~/.julia` would point elsewhere.

**Threads on MetaCentrum.** Start Julia with `julia -t $PBS_NCPUS` in jobs, never `julia -t auto`. `$PBS_NCPUS` is the number of cores your job reserved; `-t auto` starts one thread per core of the whole node and competes with the other jobs running there. `JULIA_CPU_THREADS`, which MetaCentrum's page sets, only changes how many cores Julia *reports*; it does not limit `-t auto`.

MetaCentrum's page also sets `JULIA_PKGDIR` and `JULIA_PROJECT`. `JULIA_PKGDIR` has had no effect since Julia 0.7. `JULIA_PROJECT=$HOME/.julia` makes the package folder your default project; the commands in this guide always name their project (`--project=…`), which takes precedence. You can set both as the page shows or leave them out; nothing below changes.

**If no module of version 1.10 or newer is available** (on another node type, or after changes), install your own Julia with juliaup instead: `curl -fsSL https://install.julialang.org | sh -s -- --yes` (installs to `~/.juliaup` and adds it to your `PATH` in `~/.bashrc`). In the job script, replace the `module add` line by `export PATH=/storage/brno2/home/$USER/.juliaup/bin:$PATH`.

### 4. Get CasPost

```bash
cd ~
git clone https://github.com/FilipHol/CasPost CasPost
```

(or copy your local folder: `scp -r CasPost <user>@skirit.metacentrum.cz:~/`; it is small).

### 5. Install the packages in an interactive job

Installing and precompiling CairoMakie takes several minutes of full CPU, too much for a frontend. Ask for a small interactive job and do it there:

```bash
qsub -I -l select=1:ncpus=4:mem=8gb:scratch_local=10gb -l walltime=1:00:00
```

When the job starts you get a shell on a compute node. Set everything with full paths (section 3 says why):

```bash
export HOME=/storage/brno2/home/$USER          # your home storage, also on this node
export JULIA_DEPOT_PATH=$HOME/.julia
export JULIA_CPU_THREADS=$PBS_NCPUS
export TMPDIR=$SCRATCHDIR                      # /tmp on the nodes has a 1 GB quota
module add julia/1.12.6                        # the same version as in section 3
cd $HOME/CasPost
julia -t $PBS_NCPUS --project=examples -e "import Pkg; Pkg.instantiate()"
julia --project=examples examples/00_make_demo_data.jl
julia -t $PBS_NCPUS --project=examples examples/03_series_and_movie.jl
exit                               # ends the job
```

If the last script printed *18 of 18 images written*, everything works. Interactive jobs are also the place to try a script on your real data before a batch run.

### 6. Plot a run with a batch job

[`examples/metacentrum_job.sh`](../examples/metacentrum_job.sh) draws every plotfile of a run with [`03_series_and_movie.jl`](../examples/03_series_and_movie.jl). Copy it, set the Julia module and the paths at the top (`JULIA_MODULE`, `RUN`, `OUT`), and submit it from a frontend:

```bash
cp ~/CasPost/examples/metacentrum_job.sh ~/runs/
nano ~/runs/metacentrum_job.sh        # edit JULIA_MODULE, RUN and OUT
cd ~/runs && qsub metacentrum_job.sh
```

The script asks for 8 cores, 16 GB of memory, 20 GB of local scratch and 2 hours:

```bash
#PBS -l select=1:ncpus=8:mem=16gb:scratch_local=20gb
#PBS -l walltime=2:00:00
```

sets `HOME`, `JULIA_DEPOT_PATH` and `JULIA_CPU_THREADS=$PBS_NCPUS` with full paths (as on MetaCentrum's page), loads the Julia module and starts Julia with exactly the cores it got (`julia -t $PBS_NCPUS`). It reads the plotfiles in place, writes the images to the node's scratch and copies them to `OUT` at the end.

**How many cores.** `plot_series` draws the panels in parallel, at most two plotfiles at a time, so it can use about **2 × the number of panels** threads, plus a little for reading the next plotfile. More cores than that wait idle. The example has 3 panels, so 6–8 cores; with 8 panels, up to 16 help. Change `ncpus` to match your panels; Julia follows it through `-t $PBS_NCPUS`. To draw other panels, copy `03_series_and_movie.jl`, change its `specs`, and point the job script at your copy.

**If you already plot with your own Julia scripts on MetaCentrum**, for example with a job like

```bash
export HOME=/storage/brno2/home/<user>
export JULIA_DEPOT_PATH=$HOME/.julia
export JULIA_PROJECT=$HOME/.julia
export JULIA_CPU_THREADS=$PBS_NCPUS
module load julia/1.11.3
julia --threads=6 my_movie.jl .
mpirun julia my_plotting.jl
```

then the environment setup stays the same, and three things change with CasPost:

- **One Julia process with threads instead of `mpirun julia`.** Every MPI rank is a separate Julia process that loads the plotting library again (about 5 s and 2 GB each). `plot_series` draws the panels and plotfiles of a run on threads inside one process, which was faster and needed less memory in our measurements ([speed](performance.md#use-threads)). So start `julia -t $PBS_NCPUS …`, without `mpirun`.
- **Threads from the reservation:** `-t $PBS_NCPUS` instead of a fixed number, so Julia uses exactly the cores the `select` line asked for.
- **Its own environment:** CasPost's commands use `--project=…/CasPost/examples` (or your own project folder), which takes precedence over `JULIA_PROJECT`. Your existing scripts and their packages in `~/.julia` stay as they are, also on `julia/1.11.3`: each Julia version keeps its own compiled packages, so `1.11.3` and `1.12.6` can share the depot.

### 7. Follow the job

```bash
qstat -u $USER                         # your jobs: Q = waiting, R = running
qstat -x -u $USER                      # including those finished in the last 24 h
qdel <job id>                          # cancel
qstat -xf <job id> | grep resources_used   # what a finished job really used
```

The job's printed output is in `caspost_frames.o<job id>` and errors in `caspost_frames.e<job id>`, in the folder you submitted from; `#PBS -m ae` in the script also sends you an e-mail when it ends. Use `resources_used` to size the next job: less memory or walltime gets a job started sooner.

### 8. Look at the results

- Copy them to your computer with `rsync` through `storage-brno2` (section 2), or
- open [MetaCentrum OnDemand](https://ondemand.metacentrum.cz) in a browser: its file manager shows the images on any storage, and it can start a Julia (Pluto) notebook or a remote desktop as a job.

### Troubleshooting

| Problem | Cause and fix |
|---|---|
| *Permission denied* on `/storage/…` | Kerberos ticket expired: `kinit` |
| *Disk quota exceeded* during installation or a job | `/tmp` on the node has 1 GB: `export TMPDIR=$SCRATCHDIR` (the job script does this) |
| `julia: command not found` in a job | the module isn't loaded: the job script needs its `module add` line (`JULIA_MODULE=julia/1.12.6`). If the module itself is not found on a node, run `module avail julia/` in an interactive job to see that node's list |
| a job runs slowly, or the node's load is far above the cores you asked for | Julia was started with `-t auto` or without `-t`: use `julia -t $PBS_NCPUS` |
| every job spends minutes on *Precompiling* | a different Julia version than in the interactive job (load `julia/1.12.6` everywhere), or a node with another processor type: Julia compiles for the processor it runs on. For the latter, add `export JULIA_CPU_TARGET=generic` to `~/.bashrc` and the job script, and precompile once more in an interactive job |
| job killed, memory exceeded | raise `mem` in the `select` line, or draw at a coarser AMR `level` |
| job killed at the walltime | raise `walltime`, or split the run into several jobs (`files[1:100]`, …) |
| a panel is skipped with an error in the `.e` file | the message names the reason (often a variable missing from the plotfile); run the script with `strict = true` in an interactive job to see it at once |

MetaCentrum's own documentation: [log in](https://docs.metacentrum.cz/en/docs/access/log-in), [storages](https://docs.metacentrum.cz/en/docs/computing/infrastructure/storages), [large data](https://docs.metacentrum.cz/en/docs/data/large-data), [jobs](https://docs.metacentrum.cz/en/docs/computing/run-basic-job), [resources](https://docs.metacentrum.cz/en/docs/computing/resources/resources), [Julia](https://docs.metacentrum.cz/en/docs/software/sw-list/julia), [OnDemand](https://docs.metacentrum.cz/en/docs/graphical/ondemand).
