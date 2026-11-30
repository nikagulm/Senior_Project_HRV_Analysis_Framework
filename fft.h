//fft.h
//declares the FFT class: radix-2 Cooley-Tukey FFT and Bluestein's algorithm for any length
//used by FFTEstimator for HRV and by the Hilbert transform detector
#ifndef FFT_H
#define FFT_H
#include <vector>
#include <complex>

class FFT {
public:
    static void fft(std::vector<std::complex<double>>& data, bool inverse); 
    static void dft(std::vector<std::complex<double>>& data, bool inverse);
};

#endif