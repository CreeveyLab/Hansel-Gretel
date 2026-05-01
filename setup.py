#!/usr/bin/env python
# -*- coding: utf-8 -*-

import setuptools

requirements = [
    "numpy",
    "pysam",
]

setuptools.setup(
    name="hansel-gretel",
    version="0.1.0",
    url="https://github.com/CreeveyLab/hansel-gretel",

    description="Haplotype reconstruction from BAM files using a graph-inspired co-occurrence data structure",
    long_description="",

    author="Chris Creevey",
    author_email="chris.creevey@qub.ac.uk",

    packages=setuptools.find_packages(),
    include_package_data=True,

    install_requires=requirements,

    entry_points={
        "console_scripts": [
            "hansel-build=hansel_gretel.cli.bam_to_hansel:main",
            "hansel-haplotype=hansel_gretel.cli.greedy_haplotype:main",
            "hansel-crumbs=hansel_gretel.cli.build_crumbs:main",
        ],
    },

    classifiers=[
        "Development Status :: 2 - Pre-Alpha",
        "Intended Audience :: Science/Research",
        "Topic :: Scientific/Engineering",
        "Topic :: Scientific/Engineering :: Bio-Informatics",
        "License :: OSI Approved :: MIT License",
    ],

    test_suite="tests",
)
