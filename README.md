# Chemistry 114 · Physical Chemistry Laboratory

Companion programs for *Data, Uncertainty and Error Analysis* at UCLA.

[Download the course code and practice data](https://github.com/lsbouchard/Chem114/archive/refs/heads/main.zip)

Extract the ZIP before running a program. The chapter number in each folder matches the 33-chapter textbook. Keep the folder structure intact so programs can find their functions and data.

[Browse all 181 MATLAB and Python pairs](CODE.md) · [MATLAB](MATLAB/) · [Python setup](Python/README.md)

## Python

Run the examples with Python 3.12 and the packages listed in [requirements.txt](Python/requirements.txt). Start with [detector likelihood](Python/ch7_python/likelihood7.py), then compare [four intervals](Python/ch8_python/intervals8.py) and their [coverage](Python/ch8_python/coverage8.py). Use the [setup and testing guide](Python/README.md) for commands.

## MATLAB

Open [MATLAB](MATLAB/) as the current folder. Run `check114` to check which optional toolboxes are available. Then open one chapter folder at a time. The [command guide](MATLAB/README.txt) lists the programs and their uses.

| Question | Start here |
| --- | --- |
| What changes when we know the detector counted two events? | [Chapter 7 · likelihood](MATLAB/ch7_matlab/likelihood7.m) |
| Which interval describes a new reading? | [Chapter 8 · four intervals](MATLAB/ch8_matlab/intervals8.m) |
| Can averaging remove drift? | [Chapter 26 · acquisition](MATLAB/ch26_matlab/acquire26.m) |
| How does the fitting window change a rate estimate? | [Chapter 32 · relaxation kinetics](MATLAB/ch32_matlab/benchC4a.m) |

## Laboratory exercises

Find every station exercise under Chapter 32 in [MATLAB](MATLAB/ch32_matlab/) or [Python](Python/ch32_python/), even when it is assigned in an earlier chapter. For example, run `benchS8a` for exercise S8a. The practice data include archived measurements and simulations. C6 is a retired experiment retained for optional data analysis. Follow your current laboratory guide for experimental instructions.
