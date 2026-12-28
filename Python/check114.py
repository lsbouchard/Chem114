"""Check the packages used in the Chemistry 114 Python examples."""

from importlib.metadata import version, PackageNotFoundError
import sys


def main():
    print("Python", sys.version.split()[0])
    for package in (
        "numpy",
        "scipy",
        "matplotlib",
        "scikit-learn",
        "PyWavelets",
        "umap-learn",
    ):
        try:
            status = version(package)
        except PackageNotFoundError:
            status = (
                "missing"
                if package != "umap-learn"
                else "not installed (optional for Chapter 23)"
            )
        print(package, status)
    print("Try python ch7_python/likelihood7.py to explore the detector example.")


if __name__ == "__main__":
    main()
