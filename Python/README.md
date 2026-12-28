# Chemistry 114 in Python

The Python programs follow the 33-chapter textbook. Each has the same stem as its MATLAB counterpart. Use the [paired program index](../CODE.md) to find a file. Keep the chapter folders together so local imports and data paths resolve.

## Set up once

Download and extract the [repository ZIP](https://github.com/lsbouchard/Chem114/archive/refs/heads/main.zip). Open a terminal in the extracted **Python** folder. The examples were tested with Python 3.12.

Create an isolated environment on macOS or Linux.

```sh
python3 -m venv .venv
source .venv/bin/activate
```

On Windows, use Command Prompt.

```bat
py -3.12 -m venv .venv
.venv\Scripts\activate.bat
```

With the environment active, install the packages and check the installation.

```sh
python -m pip install -r requirements.txt
python check114.py
```

## Try one experiment

```sh
python ch7_python/likelihood7.py
python ch8_python/intervals8.py
python ch8_python/coverage8.py
```

Start with the photon count. Keep the detector efficiency fixed and compare possible counts. Then fix the observed count and compare efficiencies. Close a plot window to let a script continue.

For the voltage example, predict which interval will contain a single new reading before running the coverage simulation. Compare its last column with the first. Both use the same interval, but the targets differ.

## Laboratory data

Run `python ch32_python/benchS8a.py` to calculate the uncertainty in the midpoint and separation of two resonances. The scripts locate the supplied measurements relative to their own files. The [data notes](../MATLAB/ch32_matlab/README.txt) distinguish simulated and archived observations. C6 is optional.

Three commands check the signal and Monte Carlo examples, the 36 station exercises, and the report calculations.

```sh
python verify_labs.py
python ch32_python/checkStations.py
python ch32_python/checkReports.py
```

## Optional comparisons

- For partial least squares with local fuel data, run `python ch21_python/compare21.py path/to/spectra.mat` with a MAT file containing the arrays `NIR` and `octane`. The default example uses simulated mixtures.
- For t-SNE and UMAP, install `umap-learn` with `python -m pip install umap-learn`, then run `python ch23_python/profiles23.py --maps`. The first UMAP calculation can take a minute.
- Run `python ch25_python/phase25.py --models` to compare additional machine learning models.

## Reading the two versions

Python indexing starts at zero. Use `@` for matrix multiplication and `*` for elementwise multiplication of NumPy arrays. A helper function may define a calculation without printing anything. Start with a script or driver when you want to run a complete example.

The examples use NumPy, SciPy, Matplotlib, scikit-learn and PyWavelets. Python uses its own optimization and learning algorithms. In Chapter 26 the fitted curve is displayed in Matplotlib. The interactive Curve Fitter interface belongs to MATLAB. A matching random seed does not guarantee matching samples across languages. Compare units, estimates and uncertainty at the precision justified by the experiment.
