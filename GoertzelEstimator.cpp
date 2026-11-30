//GoertzelEstimator.cpp
//calculates the power at one frequency at a time with the Goertzel recurrence
//faster than the FFT only when fewer than about 20 frequencies are needed
#include "GoertzelEstimator.h"
#include <cmath>
using namespace std;

vector<double> GoertzelEstimator::power(const vector<double>& signal, double samplingRate, const vector<double>& frequencies) {
    int m = paddedLength(signal.size());
    vector<double> result; //one Goertzel run per frequency
    for (double f : frequencies) {
        int k = static_cast<int>(round(f * m / samplingRate));
        result.push_back(goertzel(signal, k, m));
    }
    return result;
}

double GoertzelEstimator::goertzel(const vector<double>& signal, int k, int m) {
    double omega = 2.0 * M_PI * k / m;
    double coeff = 2.0 * cos(omega);
    double s1 = 0.0; //s(n-1)
    double s2 = 0.0; //s(n-2)

    for (double x : signal) {
        double s0 = x + coeff * s1 - s2;
        s2 = s1;
        s1 = s0;
    }
    return s1 * s1 + s2 * s2 - coeff * s1 * s2;
}