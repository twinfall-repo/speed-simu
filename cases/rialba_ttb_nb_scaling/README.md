# rialba_ttb_nb_scaling: the typical run, a few thousand steps

The typical run `rialba_ttb_nb` (mesh, materials, the 498 train loads, the 16
monitors, linked from there, and the same output: Disp, Vel and VelVV every
300 steps) stopped at 0.15 s: 3,445 steps and 12 snapshots, at the time step
of the production run (4.3536e-5 s, 24% of the CFL limit), given here so that
`run_case.sh -c case` skips the setup-only run that would find it.

It measures, on a given number of nodes, the time of a step (`[Iter ...]
Elapsed time` and `Time loop completed in` in speed.out) and that of the
output (`VTK: snapshot <step> written in <s> s`, the MPI-IO write of SPEED's
branch rialba): the solver and the output can be told apart. The train loads
are still near zero at 0.15 s: the fields are not meant to be looked at.

    for n in 6 12 20; do
        SPEED_NODES=$n SPEED_NAME=scaling_$n SPEED_WALLTIME=01:00:00 \
            apptainer/submit_slurm.sh -o $CINECA_SCRATCH/speed_runs -- bash run_case.sh -c case cases/rialba_ttb_nb_scaling
    done

About 10-20 minutes each, some 350 core hours for the three.
