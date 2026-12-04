from setuptools import setup
#import warnings
#from pkg_resources import DeprecationWarning as pkg_warning
#warnings.simplefilter("ignore", pkg_warning)

setup(
    name='bio-allo',
    version='2.0.0',
    author='Alexis Morrissey',
    author_email='anm5579@psu.edu',
    packages=['Allo'],
    python_requires='>=3.10',
    scripts=['Allo/allo'],
    url='https://github.com/seqcode/allo',
    license='LICENSE.txt',
    description='A multi-mapped read rescue strategy for gene regulatory data',
    long_description=open('README.md', encoding='utf-8').read(),
    long_description_content_type='text/markdown',
    include_package_data=True,
    install_requires=[
        'numpy',
        'joblib',
        'tensorflow>=2.17',
        'pysam'
    ]
)

