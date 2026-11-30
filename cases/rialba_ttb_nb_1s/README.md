# rialba_ttb_nb_1s, rialba_ttb_nb_1s_noout: scaling tests of the typical run

The typical run `rialba_ttb_nb` (mesh, materials, the 498 train loads, the 16
monitors, linked from there) stopped at 1 s, about 23,000 steps: the cost of a
step on a given number of nodes, with the production output
(`rialba_ttb_nb_1s`: Disp, Vel and VelVV every 300 steps) and without it
(`rialba_ttb_nb_1s_noout`: no VTKWRITE), so that the time of the solver and
that of the output, which process 0 gathers and writes, can be told apart.
The train loads are still near zero at 1 s: the fields are not meant to be
looked at, only the time per step (`[Iter ...] Elapsed time` in speed.out).

    for n in 12 20; do for c in rialba_ttb_nb_1s rialba_ttb_nb_1s_noout; do
        SPEED_NODES=$n SPEED_NAME=${c#rialba_ttb_nb_}_$n SPEED_WALLTIME=02:00:00 \
            apptainer/submit_slurm.sh -o $CINECA_SCRATCH/speed_runs -- bash run_case.sh cases/$c
    done; done
