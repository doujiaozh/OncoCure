import subprocess
import sys

for s in ['src/fetch_data.py', 'src/deg.py', 'src/target.py', 'src/gen_fast.py', 'src/sample.py', 'src/pool.py', 'src/filter.py', 'src/pick.py', 'src/dock_all.py', 'src/control.py', 'src/report.py', 'src/refine.py', 'src/zn.py', 'src/report.py', 'src/refine_extra.py', 'src/zn.py', 'src/report.py']:
    print('RUN', s, flush=True)
    subprocess.run([sys.executable, s], check=True)
