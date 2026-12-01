//main.cpp
//runs the whole experiment: reads all 60 records, runs the 9 detectors, evaluates them
//calculates time- and frequency-domain HRV, compares FFT and Goertzel, and writes the results
#include <iostream>
#include <vector>
#include <string>
#include <utility>
#include <cmath>
#include "headerParser.h"
#include "dataParser.h"
#include "annotationParser.h"
#include "detectorEvaluator.h"
#include "RPeakDetector.h"
#include "PanTompkinsDetector.h"
#include "HamiltonDetector.h"
#include "HilbertDetector.h"
#include "RRIntervalProcessor.h"
#include "TimeDomainHRV.h"
#include "FrequencyDomainHRV.h"            
#include "FFTEstimator.h"   
#include "ReportWriter.h"
#include "GoertzelEstimator.h"
#include "Timer.h"
#include <cstdio>
#include <fstream>
#include <filesystem>  
#include "ablations/PanTompkinsAblation.h"
#include "ablations/HamiltonAblation.h" 
#include "Interpolator.h"  
#include <algorithm>          
using namespace std;


void analyse(const string& record, const string& name, const vector<int>& peaks, int fs, RRIntervalProcessor& rrp, TimeDomainHRV& td, FrequencyDomainHRV& fd, const EvaluationResult* eval, double timeMs, ReportWriter& report) {
    //HRV over the same part of the record as the evaluation the first 5 minutes are skipped
    vector<int> used;
    for (int p : peaks) {
        if (p >= 5 * 60 * fs) {
            used.push_back(p);
        }
    }
    vector<double> rr = rrp.rrIntervals(used);
    vector<double> nn = rrp.nnIntervals(rr);
    vector<double> times = rrp.nnTimes(rr);
 
    TimeDomainResult time = td.calculate(nn);
    FrequencyDomainResult freq = fd.calculate(times, nn);
    if (eval == nullptr) {
        report.addReference(record, time, freq);
    } else {
        report.addDetector(record, name, *eval, time, freq, timeMs);
    }
 
    //data for the plots
    PlotSeries s;
    s.record = record;
    s.detector = name;
    for (int p : peaks) {
        s.peakTimes.push_back(static_cast<double>(p) / fs);
    }
    double first = used.empty() ? 0.0 : static_cast<double>(used[0])/fs;
    for (double t : times) {
        s.nnTimes.push_back(t + first); //nnTimes start at the first peak
    }
    s.nn = nn;
    report.addPlotSeries(s);
}
 
void benchmarkSpectrum(const string& folder) {
    double rate = 4.0; //Hz same as the HRV resampling
    int n = 1200;      //one 5-minute segment
    int m = 2048;      //padded length
    int repeats = 200; //one run is too short to measure, so each is repeated
        //real 5-minute HRV segment: record 100, minutes 5 to 10, prepared the same way as in FrequencyDomainHRV
    HeaderParser header;
    header.parse(folder + "100.hea");
    AnnotationParser annotations;
    vector<int> beats = annotations.parse(folder + "100.atr");
    RRIntervalProcessor rrp(header.getSamplingRate());
    vector<double> rr = rrp.rrIntervals(beats);
    vector<double> nn = rrp.nnIntervals(rr);
    vector<double> times = rrp.nnTimes(rr);
    vector<double> nnMs;
    for (double x : nn) {
        nnMs.push_back(x * 1000.0); //NN in ms
    }
    vector<double> signal = Interpolator::cubicSpline(times, nnMs, rate);
    if (signal.size() < 2 * n) {
        cout << "Record 100 too short for the benchmark" << endl;
        return;
    }
    vector<double> segment(signal.begin() + n, signal.begin() + 2 * n);
    Interpolator::detrend(segment);


 
    FFTEstimator fft;
    GoertzelEstimator goertzel;
    Timer timer;
    filesystem::create_directories("results");
    ofstream file("results/fft_goertzel.csv");
    file << "frequencies,fft_ms,goertzel_ms\n";
    printf("\nFFT vs Goertzel (one 5-minute segment, average of %d runs)\n", repeats);
    printf("%12s %10s %12s\n", "Frequencies", "FFT ms", "Goertzel ms");
 
    //more and more frequencies: the FFT time stays the same, Goertzel grows
    for (int count : {1, 2, 5, 10, 20, 50, 100, 200}) {
        vector<double> frequencies;
        for (int k = 1; k <= count; k++) {
            frequencies.push_back(k * rate / m);
        }
        timer.start();
        for (int r = 0; r < repeats; r++) {
            fft.power(segment, rate, frequencies);
        }
        double fftMs = timer.stop() / repeats;
 
        timer.start();
        for (int r = 0; r < repeats; r++) {
            goertzel.power(segment, rate, frequencies);
        }
        double goertzelMs = timer.stop() / repeats;
 
        printf("%12d %10.4f %12.4f\n", count, fftMs, goertzelMs);
        file << count << "," << fftMs << "," << goertzelMs << "\n";
    }
}
int main() {
    //all 48 MIT-BIH records
    vector<string> records = {
        "100", "101", "102", "103", "104", "105", "106", "107", "108", "109",
        "111", "112", "113", "114", "115", "116", "117", "118", "119",
        "121", "122", "123", "124",
        "200", "201", "202", "203", "205", "207", "208", "209", "210",
        "212", "213", "214", "215", "217", "219", "220", "221", "222", "223",
        "228", "230", "231", "232", "233", "234",
        //noise experiment: 118 and 119 with noise added, from 24 dB (little) to -6 dB (a lot)
        "118e24", "118e18", "118e12", "118e06", "118e00", "118e_6",
        "119e24", "119e18", "119e12", "119e06", "119e00", "119e_6"
    };
    string folder = "records_physionet/";
    vector<string> detailed = {"100", "108", "119", "208", "118e06"};
 
    ReportWriter report;
    for (const string& record : records) {
        Timer recordTimer;
        recordTimer.start();
                HeaderParser header;
        header.parse(folder + record + ".hea");

        //header must have been read
        if (header.getSignals().empty()) {
            cout << record << ": header could not be read, skipped" << endl;
            continue;
        }

        //read the samples in the format given in the header
        DataParser data;
        if (header.getSignals()[0].format == 16) {
            data.parseFormat16(folder + record + ".dat");
        } else {
            data.parseFormat212(folder + record + ".dat");
        }
        vector<int> channel1 = data.getChannel1();

        //decoded samples must match the header
        if (channel1.size() != header.getNumberOfSamples()) {
            cout << record << ": sample count does not match the header, skipped" << endl;
            continue;
        }

        AnnotationParser annotations;
        vector<int> reference = annotations.parse(folder + record + ".atr");

        //ADC values -> millivolts (baseline is the value that means 0 mV)
        const SignalInfo& info = header.getSignals()[0];
        vector<double> ecg(channel1.size());
        for (int i = 0; i < channel1.size(); i++) {
            ecg[i] = (channel1[i] - info.baseline) / static_cast<double>(info.gain);
        }

        //remove the constant offset so every record is centred around 0 mV
        double mean = 0.0;
        for (double v : ecg) {
            mean += v;
        }
        mean /= ecg.size();
        for (double& v : ecg) {
            v -= mean;
        }
 
        int fs = header.getSamplingRate();
        PanTompkinsDetector panTompkins(fs);
        HamiltonDetector hamilton(fs);
        HilbertDetector hilbert(fs);
 
        //ablations: one stage replaced each
        PanTompkinsAblation ptFixed(fs, AblationVariant::FixedThreshold);
        PanTompkinsAblation ptNoSearch(fs, AblationVariant::NoSearchBack);
        PanTompkinsAblation ptAverage(fs, AblationVariant::MovingAverage);
        HamiltonAblation hamFixed(fs, AblationVariant::FixedThreshold);
        HamiltonAblation hamNoSearch(fs, AblationVariant::NoSearchBack);
        HamiltonAblation hamAverage(fs, AblationVariant::MovingAverage);
 
        //all detectors through the same interface
        vector<pair<string, RPeakDetector*>> detectors = {
            {"Pan-Tompkins", &panTompkins},
            {"PT fixed threshold", &ptFixed},
            {"PT no search-back", &ptNoSearch},
            {"PT moving average", &ptAverage},
            {"Hamilton", &hamilton},
            {"Ham fixed threshold", &hamFixed},
            {"Ham no search-back", &hamNoSearch},
            {"Ham moving average", &hamAverage},
            {"Hilbert", &hilbert}
        };
 
        DetectorEvaluator evaluator;
        int tolerance = static_cast<int>(round(0.150 * fs)); //150 ms
        int skip = 5 * 60 * fs; //first 5 minutes not counted (AAMI EC57)
 
        //HRV tools
        RRIntervalProcessor rrp(fs);
        TimeDomainHRV td;
        FFTEstimator fftEstimator;
        FrequencyDomainHRV fd(&fftEstimator);
 
        //ECG for the plots
        report.writeECG("results", record, ecg, fs);
 
        //HRV from the annotated beats, to compare against
        analyse(record, "Reference", reference, fs, rrp, td, fd, nullptr, 0.0, report);
 
        Timer timer;
        for (auto& d : detectors) {
            timer.start();
            vector<int> peaks = d.second->detect(ecg);
            double detectMs = timer.stop(); //only the detection is timed
            EvaluationResult r = evaluator.evaluate(peaks, reference, tolerance, skip);
            analyse(record, d.first, peaks, fs, rrp, td, fd, &r, detectMs, report);
        }
 
        if (find(detailed.begin(), detailed.end(), record) != detailed.end()) {
            report.printRecord(record);
        }
        cout << "Record " << record << " processed in " << recordTimer.stop() / 1000.0 << " s" << endl;
    }
 
    report.printSummary();
    report.writeCSV("results/results.csv");
    report.writePlotData("results");
    benchmarkSpectrum(folder);
    return 0;
}