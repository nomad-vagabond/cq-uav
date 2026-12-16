from setuptools import setup, find_packages

setup(
    name='cquav',
    version='0.0.7',
    author = "Vadym Pasko",
    author_email = "vadym@splinecloud.com",
    description = "A CaqQuery library for generating UAV components.",
    license = "MIT",
    packages=find_packages(),  
    package_data = {"cquav": ["wing/airfoil/*.json"]},
    include_package_data=True,
    python_requires='>=3.12',
    install_requires=[
        'cadquery>=2.8',
        'splinecloud>=2.1',
        'numpy>=2.0',
        'scipy>=1.12',
        'matplotlib>=3.9',
        'pyyaml>=6.0',
        'requests>=2.32',
    ],
    extras_require={
        ## running the example notebooks
        'notebooks': [
            'jupyterlab>=4.4',
            'ipykernel',
            'ipympl',
            'jupyter-cadquery>=5.4',
            'pandas>=2.2',
        ],
    },
)
