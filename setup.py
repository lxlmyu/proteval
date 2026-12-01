# -*- coding: utf-8 -*-
from setuptools import setup, find_packages

with open("README.md", "r", encoding="utf-8") as f:
    long_description = f.read()

setup(
    name="proteval",
    version="0.1.0",
    description="蛋白质结构评价与分析工具集（RMSD / TM-score / GDT / lDDT / DSSP / Ramachandran）",
    long_description=long_description,
    long_description_content_type="text/markdown",
    author="102300128,李乐阳",
    license="MIT",
    packages=find_packages(),
    python_requires=">=3.8",
    install_requires=["numpy>=1.20"],
    entry_points={"console_scripts": ["proteval = proteval.cli:main"]},
    classifiers=[
        "Programming Language :: Python :: 3",
        "License :: OSI Approved :: MIT License",
        "Topic :: Scientific/Engineering :: Bio-Informatics",
    ],
)
