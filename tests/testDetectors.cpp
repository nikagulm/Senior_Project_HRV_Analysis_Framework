//the three detectors on a synthetic ECG with known beat positions
#include "TestUtils.h"
#include <cmath>
#include <vector>
#include <random>
#include <string>
#include <utility>
#include "detectorEvaluator.h"
#include "PanTompkinsDetector.h"
#include "HamiltonDetector.h"
#include "HilbertDetector.h"
using namespace std;

void testDetectors() {
    printf("\nDetectors on a synthetic ECG\n");
    //60s at 360 Hz one narrow peak every 0.8s & a small T wave and noise
    int fs = 360;
    mt19937 rng(4);
    normal_distribution<double> noise(0.0, 0.02);
    vector<double> ecg(60 * fs);
    vector<int> truth;
    for (int n = 0; n < ecg.size(); n++) {
        ecg[n] = noise(rng);
    }
    for (int b = 0; b < 74; b++) {
        int c = static_cast<int>(0.5 * fs + b * 0.8 * fs);
        truth.push_back(c);
        for (int k = -30; k <= 30; k++) {
            if (c + k >= 0 && c + k < ecg.size()) {
                ecg[c + k] += 1.2 * exp(-0.5 * pow(k / 4.0, 2)); //R wave about 25 ms wide
                ecg[c + k] -= 0.2 * exp(-0.5 * pow((k - 10) / 4.0, 2));//S wave
            }
        }
        for (int k = 0; k < 120; k++) {
            if (c + 90 + k < ecg.size()) {
                ecg[c + 90 + k] += 0.25 * sin(M_PI * k / 120.0);//T wave
            }
        }
    }
    PanTompkinsDetector pt(fs);
    HamiltonDetector ham(fs);
    HilbertDetector hil(fs);
    DetectorEvaluator ev;
    int start = 10 * fs; //after every learning phase
    for (auto& d : vector<pair<string, RPeakDetector*>>{{"Pan-Tompkins", &pt}, {"Hamilton", &ham}, {"Hilbert", &hil}}) {
        vector<int> peaks = d.second->detect(ecg);
        EvaluationResult r = ev.evaluate(peaks, truth, 54, start);
        check(d.first + " finds every beat after 10 s", r.falseNegatives == 0 && r.falsePositives == 0, fmt("TP %.0f, FP %.0f, FN %.0f", r.truePositives, r.falsePositives, r.falseNegatives));
    }
    //empty and very short signals must not crash
    for (auto& d : vector<pair<string, RPeakDetector*>>{{"Pan-Tompkins", &pt}, {"Hamilton", &ham}, {"Hilbert", &hil}}) {
        vector<int> a = d.second->detect({});
        vector<int> b = d.second->detect(vector<double>(fs / 2, 0.0));
        check(d.first + " on an empty and a 0.5s signal", a.empty(), fmt("%.0f and %.0f peaks", a.size(), b.size()));
    }
}