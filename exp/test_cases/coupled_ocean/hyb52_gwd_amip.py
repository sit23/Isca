"""HYB52 vertical grid (worker-clouds proposal) + cg_drag/mg_drag stability test, AMIP clim SST, SA6 atmosphere.
GWD settings come from the TUNE env var (as G3); the grid, dt and the Rayleigh sponge (ON) are set here explicitly."""
import os
import realistic_simcloud_amip as amip
import realistic_simcloud_mom6 as cpl
HYB52 = [0.0, 0.0005, 0.0006, 0.0008, 0.0011, 0.0014, 0.0018, 0.0023, 0.0029, 0.0037, 0.0048, 0.0061, 0.0077, 0.0097, 0.0122, 0.0154, 0.0192, 0.024, 0.0298, 0.0369, 0.0455, 0.056, 0.0685, 0.0836, 0.1015, 0.1228, 0.1478, 0.1771, 0.2112, 0.2506, 0.2957, 0.3469, 0.4045, 0.4687, 0.5222, 0.5736, 0.623, 0.6704, 0.716, 0.7597, 0.8017, 0.8359, 0.8612, 0.8806, 0.8965, 0.9104, 0.9234, 0.936, 0.9485, 0.9612, 0.9739, 0.9869, 1.0]
nml = amip.exp.namelist
nml['spectral_dynamics_nml'].update({'num_levels': 52, 'vert_coord_option': 'input'})
nml['vert_coordinate_nml'] = {'bk': HYB52, 'pk': [0.0] * 53}
nml['damping_driver_nml']['do_rayleigh'] = True
nml['damping_driver_nml']['sponge_pbottom'] = 150.
if __name__ == '__main__':
    for i in range(int(os.environ.get('FIRST_MONTH', 1)), cpl.NMONTHS + 1):
        amip.exp.run(i, use_restart=(i > 1), num_cores=cpl.NCORES, overwrite_data=True,
                     mpirun_opts=os.environ.get('MPIRUN_OPTS', '--bind-to none'))
