"""Run the branch's cg_drag_qbo_test_case.py setup as shipped (L50, T42, dt 120, RRTM, full BM, slab, no Rayleigh),
for many months, with a switch for source_lat_fix (namelist cg_drag_nml) so the same executable gives (a) the original
buggy cg_drag (QBO_FIX=0) and (b) the fixed one (QBO_FIX=1).
Env: EXP_NAME, QBO_FIX (0/1), NUM_MONTHS, FIRST_MONTH, NCORES, COMPILE=1 to compile only."""
import os
import cg_drag_qbo_test_case as q
from isca import Experiment
if os.environ.get('COMPILE') == '1':
    q.cb.compile(); raise SystemExit(0)
name = os.environ['EXP_NAME']
exp = Experiment(name, codebase=q.cb)
exp.inputfiles = q.exp.inputfiles
exp.diag_table = q.exp.diag_table
exp.namelist = q.exp.namelist.copy()
exp.namelist['cg_drag_nml']['source_lat_fix'] = os.environ.get('QBO_FIX', '1') == '1'
exp.set_resolution(*q.RESOLUTION)
n = int(os.environ.get('NUM_MONTHS', 72)); first = int(os.environ.get('FIRST_MONTH', 1))
ncores = int(os.environ.get('NCORES', q.NCORES))
if first == 1:
    exp.clear_rundir()
for i in range(first, n + 1):
    exp.run(i, use_restart=(i > 1), num_cores=ncores, overwrite_data=True)
