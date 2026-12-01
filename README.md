# speed-simu

Runs of [SPEED](https://bitbucket.org/ilmaz/speed) on the cluster, through an
Apptainer image with SPEED compiled in it. Cases are in `cases/`; meshes are in
the submodule `data/meshes` ([speed-meshes](https://github.com/twinfall-repo/speed-meshes),
zstd-compressed in Git LFS, unpacked by `run_case.sh` when a run needs them).
Every script prints its options with `-h`.

## Clone and pull

Needs `git-lfs` (`git lfs install` once).

```bash
git clone --recurse-submodules git@github.com:twinfall-repo/speed-simu.git
git pull --recurse-submodules        # a plain git pull leaves the meshes as they were
git submodule update --init          # data/meshes empty: a clone without the submodule
```

## Build the image (once, and for every new SPEED)

```bash
source apptainer/build.sh            # -> apptainer/speed.sif
source apptainer/build.sh -f         # rebuild with the latest SPEED
```

## Run the test case

```bash
source apptainer/shell.sh -- bash run_case.sh -n 4 cases/rialba_source   # here, 4 processes
apptainer/submit.sh -- bash run_case.sh cases/rialba_source               # PBS job, a whole node
SPEED_NODES=2 apptainer/submit.sh -- bash run_case.sh cases/rialba_source # PBS job, two whole nodes
```

On more nodes, `mpirun` in the container reaches the others by ssh, which
must work without a password between the nodes (once, on the cluster):

```bash
ls ~/.ssh/id_ed25519 || ssh-keygen -t ed25519 -N '' -f ~/.ssh/id_ed25519
cat ~/.ssh/id_ed25519.pub >> ~/.ssh/authorized_keys
ssh-keyscan node{1..10} >> ~/.ssh/known_hosts
ssh -o BatchMode=yes node2 hostname
```

On CINECA's Galileo100 (SLURM, Singularity 3.8, 48 cores a node) the same
image runs through `apptainer/submit_slurm.sh`, with `APPTAINER_BIN=singularity`
by default. The image cannot be built there (no root): copy `speed.sif` over.

```bash
apptainer/submit_slurm.sh -- bash run_case.sh cases/rialba_source               # a whole node
SPEED_NODES=2 apptainer/submit_slurm.sh -- bash run_case.sh cases/rialba_source # two
SPEED_QOS=g100_qos_lprod SPEED_WALLTIME=4-00:00:00 apptainer/submit_slurm.sh -- bash run_case.sh cases/rialba
# the typical run: SPEED on 20 nodes, then its post-processing in a one-node job
SPEED_NODES=20 SPEED_NAME=ttb_nb SPEED_POST="monitors surface archive" \
    apptainer/submit_slurm.sh -o $CINECA_SCRATCH/speed_runs -- bash run_case.sh cases/rialba_ttb_nb
```

`run_case.sh` runs SPEED only. Post-processing is `post_case.sh RUN_DIR
[STEP ...]`, steps `monitors`, `surface`, `movie:FIELD` and `movie:FIELD:train` (any number) and
`archive`, each timed in `run_info.txt`: with `SPEED_POST` listing them,
`submit_slurm.sh` queues a second job on one node that runs them once SPEED's
ends (`--dependency=afterany`, so also after the walltime, on what SPEED
wrote), with walltime `SPEED_POST_WALLTIME` (default 8 h) and log
`logs/<name>-post.<jobid>.log`. The nodes of the SPEED job are not held for
hours of single-node work: on 20 nodes the typical run kept 960 cores for
3 h 50 min of it. On one machine `SPEED_POST` makes `run_case.sh` run the
steps itself, after SPEED; by hand: `bash post_case.sh output/rialba_ttb_nb/<run> monitors surface`.

`SPEED_ACCOUNT` is the budget (`saldo -b`), `SPEED_PARTITION` defaults to
`g100_usr_prod` (1 to 32 nodes, 24 h); `apptainer/submit_slurm.sh -h` lists
the rest. With `SPEED_MAIL` set (e.g. in `~/.bashrc`) the job mails, at its
end or when killed, the summary of `apptainer/job_summary.sh`, also kept as
`logs/<name>.<jobid>.summary`: queue wait, time and share of the walltime,
cores, peak memory of the first node, core hours and the budget left, SPEED's
progress, minutes and core hours per simulated second, what 25 s would cost,
the results and the scp that fetches them. Keep the runs under `$WORK`: `$CINECA_SCRATCH` deletes files older
than 40 days.

The time step is 24% of SPEED's deltat CFL, the most it takes without
warnings, found by a first setup-only run: `-c FRACTION` for another fraction,
`-c case` for the case's own `TIMESTEP` (see `bash run_case.sh -h`).

The run is in `output/rialba_source/<run>/`, archived by the `archive` step in
`output/rialba_source/<run>.tar.zst`; `run_info.txt` there says what was run,
`speed.out` is SPEED's output. The PBS log is in `logs/`.

The Rialba cases write, every `VTKWRITE` steps, `VTKOUT/SPEED.xmf` for
ParaView with the displacement `Disp`, the velocity `Vel` at that step and
`VelVV`, the mean of v v^T over the steps since the previous snapshot (a
symmetric tensor, xx xy xz yy yz zz): the snapshots are far sparser than the steps, so `Vel` aliases
what is faster than them, `VelVV` does not. √(eᵀ VelVV e) is the RMS velocity
along a direction e, √(tr VelVV) its magnitude. The three take 12 float32 per
GLL node and snapshot, four times the displacement alone; `NODISP` on the
`VTKWRITE` line leaves `Disp` out. The image builds SPEED's branch `rialba`:
master with `vtkwrite-velocity`, which has these words, and
`sparse-point-loads`, which assembles the point loads from the non-zero
entries of `Fel` (with the 498 train loads the dense loop over nodes and load
functions took most of a step), and `vtkwrite-mpiio`, which writes the fields
of each snapshot from all the ranks with MPI-IO instead of gathering them on
rank 0 (the same files; the time of each snapshot in `speed.out`), until they
are in master. `cases/rialba_ttb_nb_scaling` measures the step and the output
of the typical run in a few thousand steps.

The `surface` step of `post_case.sh` runs `surface.py` (log in `surface.log`): the fields on the free surface of the mesh, in
`output/rialba/<run>/surface/` (`surface.xmf`, one grid per snapshot, and
`maps.xmf`, for ParaView): the displacement, the velocity and its RMS in the
frame of the railway (radial from the track, along it, vertical, from
`post/railway.csv`) and, within 30 m of a fracture of the towers
(`post/fractures/*.stl`), along its normal, towards the valley; over the
whole run, the RMS of all the steps and the largest RMS of a snapshot. By
hand, with numpy and scipy: `python surface.py output/rialba/<run>`.

The points of the case's `LS.input` (the seven surveyed points and the five
towers, for the Rialba cases) are written by SPEED every `TMONITOR` steps
into `MONITOR/`, as raw binary split by MPI process. The `monitors` step of
`post_case.sh` gathers them with `monitors.py` into
`output/rialba/<run>/monitors/point_NN.txt`, one per point of `LS.input`:
time, then displacement, velocity, acceleration, stress, strain and rotation,
as many as `OPTIOUT` asks for. `run_info.txt` says how many points it wrote;
a failure is reported there and does not stop the next steps. It needs the
image's python3 and numpy: an older image says so and leaves the gathering
to be done by hand, with Python and numpy anywhere:

```bash
python monitors.py output/rialba/<run>
```

## A new case

```bash
mkdir cases/my_case
cp cases/rialba_source/{SPEED.input,*.mate} cases/my_case/                 # GRIDFILE my_mesh
ln -s ../../data/meshes/my_mesh.mesh cases/my_case/my_mesh.mesh
```

with `my_mesh.mesh.zst` added to speed-meshes (see its README).
