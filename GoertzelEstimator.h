//GoertzelEstimator.h
//declares GoertzelEstimator, a SpectrumEstimator that uses the Goertzel algorithm
#ifndef GOERTZELESTIMATOR_H
#define GOERTZELESTIMATOR_H
#include "SpectrumEstimator.h"

class GoertzelEstimator : public SpectrumEstimator {
public:
    std::vector<double> power(const std::vector<double>& signal, double samplingRate, const std::vector<double>& frequencies) override;

private:
    double goertzel(const std::vector<double>& signal, int k, int m);
};

#endif