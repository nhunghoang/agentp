from setuptools import setup, find_packages 

## the PyPI project page shows the README
with open('README.md', encoding='utf-8') as f:
    LONG_DESCRIPTION = f.read()

VERSION = '0.2.0'
DESCRIPTION = 'Associating Gene Expression to Neuroimaging Traits Pipeline (AGENT-P)'

setup(
    name='agentp', 
    version=VERSION, 
    author='Nhung Hoang', 
    author_email='nhung.hoang@vanderbilt.edu', 
    url='https://github.com/nhunghoang/agentp',
    description=DESCRIPTION, 
    long_description=LONG_DESCRIPTION,
    long_description_content_type='text/markdown',
    license='MIT',
    python_requires=">=3.9",   # importlib.resources.files (Static.py)
    classifiers=[
        'Programming Language :: Python :: 3', 
        ],
    packages=find_packages(),
    install_requires=[
        'bgen_reader',
        'h5py',
        'numpy',
        'pandas',
        'patsy',
        'bitarray',
        'scipy',
        'statsmodels',
        'pyliftover', 
        'matplotlib', 
        'setuptools',
        ], 
    package_data={
        'agentp': ['agentp/external/MetaXcan/**/*', 
                   'agentp/external/fusion_twas/**/*',
                   'agentp/external/ldsc/**/*',
                   'agentp/external/plink2R/**/*',
                   'agentp/models/*',
                   'agentp/data/*',
                  ]
    }, 
    include_package_data=True,
) 
