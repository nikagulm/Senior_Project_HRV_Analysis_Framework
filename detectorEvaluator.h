//detectorEvaluator.h
//declares DetectorEvaluator, which compares detected R-peaks with the reference annotations
//counts TP, FP and FN and calculates sensitivity (Se) and positive predictive value (PPV)
#ifndef DETECTOREVALUATOR_H
#define DETECTOREVALUATOR_H

#include <vector>

struct EvaluationResult {
    int truePositives;
    int falsePositives;
    int falseNegatives;
    double sensitivity;
    double ppv;
};

class DetectorEvaluator {
public:
    EvaluationResult evaluate(
        const std::vector<int>& detectedPeaks,
        const std::vector<int>& annotations,
        int toleranceSamples,
        int startSample = 0 // skipping first 5 min of the recording
    );
};

#endif