# N. M. Rathmann <rathmann@nbi.ku.dk> and D. A. Lilien, 2019-

import glob
#from distutils.core import setup
from setuptools import setup

if len(glob.glob('specfabpy/*.so')) == 0:
    print('No compiled specfabpy found. Run `make specfabpy`')
else:

    install_requires = ["scipy","cmasher","cartopy","tabulate","xarray","termcolor"]

    if 1:
    
        ### Install using same name as pypi package (specfabpy)
        
        setup(name='specfabpy',
              version='3000.0.0',
              install_requires=install_requires,
              packages=['.'],
              package_data={
                    '': [
                        'specfabpy/*.so', 
                        'specfabpy/*.py', 
                        'specfabpy/fenics/*.py',
                        'specfabpy/firedrake/*.py',
                        'specfabpy/tamm/*.py',
                    ]},
        )

    else:
    
        ### Install using alternate name
        # ...for having pypi package and experimental versions simultaneously installed for debugging

        setup(name='specfabpydev',
              version='3000.0.0',
              install_requires=install_requires,
              package_dir={'specfabpydev': 'specfabpy'},   # install ./specfabpy as import name "specfabpydev"
              packages=['specfabpydev'],                   # top-level *.py are included automatically
              package_data={'specfabpydev': [
                    '*.so',
                    'fenics/*.py',
                    'firedrake/*.py',
                    'tamm/*.py',
              ]},
        )

