# HRV Analysis Framework in C++

COS4091A Senior Project\
American University in Bulgaria\
Student: Nekbakhtsulton Gulmamadova\
Supervised by: Prof. Narasimha Rao Vajjhala

This program detects heartbeats in ECG recordings with three algorithms (Pan-Tompkins, Hamilton and a Hilbert transform detector) and six simplified versions of the first two. It compares the detected beats with the expert annotations, calculates time-domain and frequency-domain HRV, and measures how fast the FFT and the Goertzel algorithm are. All algorithms are written in C++ without external libraries. Python is used only for the plots.

## Requirements

- C++17 compiler (clang++ or g++)
- For the plots only: Python 3 with pandas, numpy and matplotlib

## Data

The program uses the 48 records of the MIT-BIH Arrhythmia Database and records 118 and 119 of the MIT-BIH Noise Stress Test Database at six noise levels (60 records in total). They can be downloaded from:

- https://physionet.org/content/mitdb/1.0.0/
- https://physionet.org/content/nstdb/1.0.0/

Create a folder called records_physionet inside the project folder and put the .hea, .dat and .atr file of every record in it. Without these files the program has no records to analyse.

## Build and run

Open a terminal in the project folder, then compile and run:

```
cd path/to/the/project/folder
clang++ -std=c++17 -O2 -o hrv *.cpp ablations/*.cpp
./hrv
```

The run takes about 80 seconds. The terminal shows detailed tables for five example records, a summary table for all records and the FFT vs Goertzel times. The results are saved in the folder results.

## Plots

Install the Python packages once:

```
pip3 install pandas numpy matplotlib
```

After running the program once, start the plots from the project folder:

```
python3 plots/plot_results.py
```

The first window opens on record 100, and the arrow buttons step through the five example records. Any of the 60 records can be shown by typing its name (for example 203 or 119e12) and pressing Enter.

## Tests

```
clang++ -std=c++17 -O2 -I. -o tests/runTests tests/test*.cpp tests/runTests.cpp $(ls *.cpp | grep -v main.cpp) ablations/*.cpp
./tests/runTests
```

Expected result: 53 passed, 0 failed.

## Example results

On the 48 clean MIT-BIH records:

```
Detector        Se (%)   PPV (%)   Time per record 
Pan-Tompkins    99.77    96.41     8.7 ms 
Hamilton        99.57    99.60     8.5 ms 
Hilbert         98.58    99.38     1.2 s  
```
The times are approximate and change slightly between runs, depending on the computer and what else is running on it. Se and PPV are the same on every run.

Hamilton gave the best balance of missed and false beats. Noise mainly adds false beats, and the Goertzel algorithm is faster than the FFT only when fewer than about 20 frequencies are needed.

## References

- J. Pan and W. J. Tompkins, "A real-time QRS detection algorithm," IEEE Transactions on Biomedical Engineering, 1985.
- P. S. Hamilton and W. J. Tompkins, "Quantitative investigation of QRS detection rules using the MIT/BIH arrhythmia database," IEEE Transactions on Biomedical Engineering, 1986.
- P. S. Hamilton, "Open source ECG analysis," Computers in Cardiology, 2002.
- D. Benitez et al., "The use of the Hilbert transform in ECG signal analysis," Computers in Biology and Medicine, 2001.
- N. M. Arzeno, Z.-D. Deng and C.-S. Poon, "Analysis of first-derivative based QRS detection algorithms," IEEE Transactions on Biomedical Engineering, 2008.
- G. B. Moody and R. G. Mark, "The impact of the MIT-BIH Arrhythmia Database," IEEE Engineering in Medicine and Biology Magazine, 2001.
- Task Force of the ESC and NASPE, "Heart rate variability: Standards of measurement, physiological interpretation and clinical use," Circulation, 1996.
- A. L. Goldberger et al., "PhysioBank, PhysioToolkit, and PhysioNet," Circulation, 2000.
- G. B. Moody, W. E. Muldrow and R. G. Mark, "A noise stress test for arrhythmia detectors," Computers in Cardiology, 1984.
- ANSI/AAMI EC57:2012, Testing and Reporting Performance Results of Cardiac Rhythm and ST Segment Measurement Algorithms.
