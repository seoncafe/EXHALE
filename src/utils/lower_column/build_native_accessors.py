"""Compile read-only accessors against the selected Photochem build and Python ABI."""
import argparse
import hashlib
import importlib
from pathlib import Path
import shutil
import subprocess
import sys
import sysconfig
import tempfile


def build(photochem_build, output, fc):
    package = Path(__file__).resolve().parent
    binary = Path(importlib.import_module('photochem._photochem').__file__)
    if not hasattr(importlib.import_module('photochem').EvoAtmosphere, 'model_state'):
        raise RuntimeError('Photochem lacks the required model_state binding')
    modules = Path(photochem_build).resolve() / 'modules'
    futils = modules.parent / 'lib/libfutils.a'
    with tempfile.TemporaryDirectory() as directory:
        tmp = Path(directory)
        for name, files, libs in (
                ('action_spectrum', ['action_spectrum'], [str(futils)]),
                ('imposed_boundaries', ['imposed_boundaries'], []),
                ('copy_transport', ['copy_transport'], []),
                ('native_radiation', ['native_radtran_faces','native_radiation'], [])):
            subprocess.run([fc,'-O3','-shared','-fPIC','-ffree-line-length-none',
                            '-I'+str(modules),*[str(package/(s+'.f90')) for s in files],
                            *libs,'-o',name+'.so'], cwd=tmp, check=True)
        subprocess.run([sys.executable,'-m','cython','-3',str(package/'native_pointer.pyx'),
                        '-o',str(tmp/'native_pointer.c')],check=True)
        subprocess.run([sysconfig.get_config_var('CC').split()[0],'-shared','-fPIC','-O2',
                        '-I'+sysconfig.get_path('include'),'native_pointer.c','-o',
                        'native_pointer'+sysconfig.get_config_var('EXT_SUFFIX')],cwd=tmp,check=True)
        output.mkdir(parents=True,exist_ok=True)
        for so in tmp.glob('*.so'):
            shutil.copy2(so,output/so.name)
        with binary.open('rb') as stream:
            (output/'photochem_abi.sha256').write_text(hashlib.file_digest(stream,'sha256').hexdigest()+'\n')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('photochem_build',type=Path)
    parser.add_argument('--output',type=Path,default=Path(__file__).resolve().parent)
    parser.add_argument('--fc',default='gfortran')
    args = parser.parse_args()
    build(args.photochem_build,args.output,args.fc)
