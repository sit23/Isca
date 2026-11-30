"""Coupled (MOM6/SIS2 via OASIS) Earth-like run with the LEAN47 grid + cg/mg drag + (weak) Rayleigh sponge, i.e. the TZ atmosphere of the AMIP stratosphere tests.
GWD settings come from TUNE (as in the AMIP runs); the grid and sponge are set here. Env: DAILY_U=1 adds daily 3-D ucomp; MG_DRAG=1 adds the mg_drag orography input; SPONGE_PBOTTOM, RAYLEIGH."""
import os
import realistic_simcloud_mom6 as cpl
LEAN47 = [0.0, 0.0005, 0.00096, 0.00164, 0.0026, 0.00388, 0.0055, 0.00745, 0.0097, 0.0122, 0.0154, 0.0192, 0.024, 0.0298, 0.0369, 0.0455, 0.056, 0.0685, 0.0836, 0.1015, 0.1228, 0.1478, 0.1771, 0.2112, 0.2506, 0.2957, 0.3469, 0.4045, 0.4687, 0.52223, 0.57364, 0.62301, 0.67043, 0.71597, 0.7597, 0.8017, 0.8359, 0.8612, 0.8806, 0.8965, 0.9104, 0.9234, 0.936, 0.9485, 0.9612, 0.9739, 0.9869, 1.0]
exp = cpl.exp
nml = exp.namelist
nml['spectral_dynamics_nml'].update({'num_levels': 47, 'vert_coord_option': 'input'})
nml['vert_coordinate_nml'] = {'bk': LEAN47, 'pk': [0.0] * 48}
nml['damping_driver_nml']['do_rayleigh'] = (os.environ.get('RAYLEIGH', '1') == '1')
nml['damping_driver_nml']['sponge_pbottom'] = float(os.environ.get('SPONGE_PBOTTOM', 50.))
if os.environ.get('MG_DRAG') == '1':
    exp.inputfiles.append(os.path.join(cpl.GFDL_BASE, 'exp/test_cases/mg_drag/input/mg_drag.res.nc'))
if os.environ.get('DAILY_U', '0') == '1':
    cpl.diag.add_file('atmos_daily', 1, 'days', time_units='days')
    cpl.diag.add_field('dynamics', 'ucomp', time_avg=True, files=['atmos_daily'])
if __name__ == '__main__':
    first = int(os.environ.get('FIRST_MONTH', 1))
    for i in range(first, cpl.NMONTHS + 1):
        exp.run(i, use_restart=(i > 1), num_cores=cpl.NCORES, overwrite_data=True,
                mpirun_opts=os.environ.get('MPIRUN_OPTS', '--bind-to none'))
