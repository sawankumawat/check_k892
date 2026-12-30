# Double-phi SHM calculation at 13.6 TeV

The package corresponds to the revised four-page paper for a neutral state at
2.685 GeV/c², J=2, INEL>0, and an assumed 100% branching ratio into two phi mesons.

## Run in ROOT
From the extracted directory:
```bash
root -l -b -q 'SHM_DoublePhi.C("input","output")'
```
The macro fits the digitized phi / Omega spectra jointly, computes the thermal
normalization, reweights the generated simulation, folds the full MC response
(including migration), propagates the spectral and MC statistical uncertainties,
and saves CSV tables, ROOT graphs, and PDF plots in output/.

The numerical part can also run with no ROOT installation:
```bash
g++ -O2 -std=c++17 -DSHM_STANDALONE SHM_DoublePhi.C -o shm
./shm input output
```
The standalone calculation was compiled and executed with g++ and 100,000 draws.
ROOT is not installed in the preparation environment, so the ROOT-only drawing
and extraction code has not been executed there. The C++ and Python central values
agree; their pseudorandom generators differ, so sampled interval endpoints can
differ slightly.

## Input data
- input/phi_digitized.csv and omega_digitized.csv: unscaled measured spectral
  points, bin limits, and effective graphical errors used in the fit. The two
  original figure images are provided. The phi sample is INEL>0; the Omega sample
  is the corrected inclusive 0–100% FT0M (charge sum approximated from overlapping
  markers). Errors are digitization-based estimates rather than full experimental
  covariance.
- input/data_signal_yields.csv: three fitted LHC26 signal yields and fit errors.
- input/mc_generated.csv: generated count in each pT bin for the mass interval
  2.680–2.690 GeV/c².
- input/mc_response.csv: full 20 × 20 matched generated/reconstructed pT count
  matrix (zero-based bin indices). This contains 36,389 matched entries for
  397,379 generated decays. The delta-M cut of 5 MeV/c² is already included.
- input/mc_extraction.json: extraction metadata and mass-circle cross-check.

The large original MC ROOT file is not needed and is not included. To extract the
same input tables from the original file, use either:
```bash
root -l -b -q 'ExtractMCResponse.C("AnalysisResults_MCstage2.root","input")'
python python/extract_mc.py AnalysisResults_MCstage2.root input
```
The Python extractor needs uproot. The included CSV files were generated and
verified using that Python extractor.

## Numerical output
- cpp_output/: tested standalone C++ results (100,000 draws).
- reference/: paper, source, original plots, exact Python output JSON files,
  and CSV data underlying each figure.
- python/: the original numerical and plotting workflow, adapted to work from
  the included compact inputs. No original MC file is required for this step.

To regenerate the exact reference numerical workflow and plots:
```bash
python -m pip install numpy scipy matplotlib pillow
python python/fit_136.py
python python/calculate.py
```
These scripts write their results into python/. The LaTeX report in reference/
can be compiled there with pdflatex (twice) or tectonic.

## Normalization and expected output
L = 28 pb^-1; estimated INEL>0 cross section = 65.8 mb; |y_X|<0.8;
m_X=2.685 GeV/c²; J=2; BR(X→phi phi)=1; BR(phi→KK)=0.49.
The simulation covers |y|<0.5 and is extrapolated at unchanged efficiency.
Thermal parameters are the Vovchenko multiplicity parametrization at
dNch/deta=7.10. The spectrum errors are evaluated at fixed thermal normalization.
The C++ normalization is specified in SHM_DoublePhi.C.

Expected fit: T_LT = 0.349887 GeV, n = 7.742258, chi²/NDF = 8.31947/34.
Predicted reconstructed counts for 9–100 GeV/c:
gamma_s=1: 2411.007; gamma_s=0.778345: 884.886.
The 12–100 GeV/c response integrates the available simulated support up to
50 GeV/c. Predictions and comparisons are integrated counts; the right-panel
comparison plot divides by each bin width.
