"""Run the locked diagnostic script with RDKit's required Python integer radius."""
from pathlib import Path
import runpy
import formula_ref

if __name__=='__main__':
    original_kernel=formula_ref.kernel
    def cast_radius(frame,radius):
        return original_kernel(frame,int(radius))
    formula_ref.kernel=cast_radius
    runpy.run_path(str(Path(__file__).with_name('formula_ivr.py')),run_name='__main__')
