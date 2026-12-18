"""Use the same verification modules with the second table for the remark."""
from pathlib import Path
from tempfile import TemporaryDirectory
from subprocess import run
import shutil,sys
if not __debug__:raise RuntimeError('Use assertions.')
here=Path(__file__).resolve().parent
with TemporaryDirectory(dir=Path.cwd()) as tmp:
    out=Path(tmp).resolve()
    for f in here.parent.glob('*.py'):
        shutil.copyfile(f,out/f.name)
    for f in ['weights.txt','accounts.txt','credits.txt','five.txt','six.txt','verify.py']:
        shutil.copyfile(here/f,out/f)
    run([sys.executable,'-B','verify.py'],cwd=out,check=True)
