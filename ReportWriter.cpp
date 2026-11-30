//ReportWriter.cpp
//prints the per-record tables and the summary in the terminal
//writes one row per record and detector (TP, FP, FN, Se, PPV, HRV, time) to the results file
#include "ReportWriter.h"
#include <cstdio>
#include <cmath>
#include <algorithm>
#include <fstream>
#include <filesystem>
using namespace std;

void ReportWriter::addReference(const string& record, const TimeDomainResult& time, const FrequencyDomainResult& freq) {
    ReportRow row;
    row.record = record;
    row.detector = "Reference";
    row.isReference = true;
    row.eval = {0, 0, 0, 0.0, 0.0};
    row.time = time;
    row.freq = freq;
    row.timeMs = 0.0;
    rows.push_back(row);
}

void ReportWriter::addDetector(const string& record, const string& detector, const EvaluationResult& eval, const TimeDomainResult& time, const FrequencyDomainResult& freq, double timeMs) {
    ReportRow row;
    row.record = record;
    row.detector = detector;
    row.isReference = false;
    row.eval = eval;
    row.time = time;
    row.freq = freq;
    row.timeMs = timeMs;
    rows.push_back(row);
}

const ReportRow* ReportWriter::findReference(const string& record) {
    for (const ReportRow& row : rows) {
        if (row.record == record && row.isReference) {
            return &row;
        }
    }
    return nullptr;
}

//how far a value is from the reference in %
double ReportWriter::percentDifference(double value, double reference) {
    if (reference == 0.0) {
        return 0.0;
    }
    return 100.0 * (value - reference) / reference;
}

void ReportWriter::printRecord(const string& record) {
    const ReportRow* ref = findReference(record);

    printf("\nRecord %s\n", record.c_str());
    printf("%-20s %7s %7s %4s %4s | %7s %6s %6s %6s | %7s %7s %6s | %7s %7s | %8s\n",
           "Detector", "Se%", "PPV%", "FP", "FN", "meanNN", "SDNN", "RMSSD", "pNN50",
           "LF", "HF", "LF/HF", "dRMSSD%", "dLF%", "Time ms");
    printf("%s\n", string(137, '-').c_str());

    for (const ReportRow& row : rows) {
        if (row.record != record) {
            continue;
        }

        //detection scores only exist for detectors
        if (row.isReference) {
            printf("%-20s %7s %7s %4s %4s", row.detector.c_str(), "-", "-", "-", "-");
        } else {
            printf("%-20s %7.2f %7.2f %4d %4d", row.detector.c_str(), row.eval.sensitivity * 100, row.eval.ppv * 100, row.eval.falsePositives, row.eval.falseNegatives);
        }

        printf(" | %7.1f %6.1f %6.1f %6.2f | %7.1f %7.1f %6.3f", row.time.meanNN, row.time.sdnn, row.time.rmssd, row.time.pnn50, row.freq.lf, row.freq.hf, row.freq.lfhf);
        //difference from the reference HRV
        if (row.isReference || ref == nullptr) {
            printf(" | %7s %7s", "-", "-");
        } else {
            printf(" | %+7.1f %+7.1f", percentDifference(row.time.rmssd, ref->time.rmssd), percentDifference(row.freq.lf, ref->freq.lf));
        }

        //detection time
        if (row.isReference) {
            printf(" | %8s\n", "-");
        } else {
            printf(" | %8.1f\n", row.timeMs);
        }
    }
}



//the noise records have an 'e' in their name (for example 118e06), the MIT-BIH records do not
static bool isNoiseRecord(const string& record) {
    return record.find('e') != string::npos;
}

static double median(vector<double> values) {
    if (values.empty()) {
        return 0.0;
    }
    sort(values.begin(), values.end());
    size_t n = values.size();
    if (n % 2 == 1) {
        return values[n / 2];
    }
    return (values[n / 2 - 1] + values[n / 2]) / 2.0;
}

//rank of every value (1 = smallest), equal values get the average of their ranks
static vector<double> ranks(const vector<double>& values) {
    size_t n = values.size();
    vector<size_t> order(n);
    for (size_t i = 0; i < n; i++) {
        order[i] = i;
    }
    sort(order.begin(), order.end(), [&](size_t a, size_t b) { return values[a] < values[b]; });

    vector<double> result(n);
    size_t i = 0;
    while (i < n) {
        size_t j = i;
        while (j + 1 < n && values[order[j + 1]] == values[order[i]]) {
            j++;
        }
        double averageRank = (i + j) / 2.0 + 1.0;
        for (size_t k = i; k <= j; k++) {
            result[order[k]] = averageRank;
        }
        i = j + 1;
    }
    return result;
}

//Spearman correlation = Pearson correlation of the ranks
static double spearman(const vector<double>& x, const vector<double>& y) {
    vector<double> rx = ranks(x);
    vector<double> ry = ranks(y);
    double n = rx.size();
    double mx = 0, my = 0;
    for (size_t i = 0; i < rx.size(); i++) {
        mx += rx[i];
        my += ry[i];
    }
    mx /= n;
    my /= n;
    double sxy = 0, sxx = 0, syy = 0;
    for (size_t i = 0; i < rx.size(); i++) {
        sxy += (rx[i] - mx) * (ry[i] - my);
        sxx += (rx[i] - mx) * (rx[i] - mx);
        syy += (ry[i] - my) * (ry[i] - my);
    }
    if (sxx == 0 || syy == 0) {
        return 0.0;
    }
    return sxy / sqrt(sxx * syy);
}

void ReportWriter::printSummary() {
    //detector names in the order they first appear
    vector<string> detectors;
    for (const ReportRow& row : rows) {
        if (row.isReference) {
            continue;
        }
        if (find(detectors.begin(), detectors.end(), row.detector) == detectors.end()) {
            detectors.push_back(row.detector);
        }
    }
    vector<string> mainDetectors = {"Pan-Tompkins", "Hamilton", "Hilbert"};

    //1. totals over the clean MIT-BIH records (Se and PPV from the summed TP, FP and FN, as in EC57)
    printf("\nClean MIT-BIH records, totals\n");
    printf("%-20s %8s %6s %6s %7s %7s %9s\n", "Detector", "TP", "FP", "FN", "Se%", "PPV%", "Time ms");
    printf("%s\n", string(69, '-').c_str());
    for (const string& d : detectors) {
        int tp = 0, fp = 0, fn = 0, count = 0;
        double time = 0;
        for (const ReportRow& row : rows) {
            if (row.isReference || row.detector != d || isNoiseRecord(row.record)) {
                continue;
            }
            tp += row.eval.truePositives;
            fp += row.eval.falsePositives;
            fn += row.eval.falseNegatives;
            time += row.timeMs;
            count++;
        }
        if (count == 0) {
            continue;
        }
        printf("%-20s %8d %6d %6d %7.2f %7.2f %9.2f\n", d.c_str(), tp, fp, fn, 100.0 * tp / (tp + fn), 100.0 * tp / (tp + fp), time / count);
    }

    //2. records with the most false and missed beats
    printf("\nRecords with the most errors\n");
    for (const string& d : mainDetectors) {
        vector<const ReportRow*> list;
        for (const ReportRow& row : rows) {
            if (!row.isReference && row.detector == d && !isNoiseRecord(row.record)) {
                list.push_back(&row);
            }
        }
        sort(list.begin(), list.end(), [](const ReportRow* a, const ReportRow* b) { return a->eval.falsePositives > b->eval.falsePositives; });
        printf("%-13s most FP:", d.c_str());
        for (size_t i = 0; i < 4 && i < list.size(); i++) {
            printf(" %s (%d)", list[i]->record.c_str(), list[i]->eval.falsePositives);
        }
        sort(list.begin(), list.end(), [](const ReportRow* a, const ReportRow* b) { return a->eval.falseNegatives > b->eval.falseNegatives; });
        printf("   most FN:");
        for (size_t i = 0; i < 3 && i < list.size(); i++) {
            printf(" %s (%d)", list[i]->record.c_str(), list[i]->eval.falseNegatives);
        }
        printf("\n");
    }

    //3. how the HRV error grows with the number of detection errors (main detectors, clean records)
    vector<double> errors, dRmssd, dLf;
    vector<vector<double>> groups[4]; //per group: RMSSD, LF, HF, LF/HF
    for (int g = 0; g < 4; g++) {
        groups[g] = vector<vector<double>>(4);
    }
    printf("\nRecords with |dLF| above 10%%:");
    for (size_t m = 0; m < mainDetectors.size(); m++) {
        const string& d = mainDetectors[m];
        int above = 0;
        for (const ReportRow& row : rows) {
            if (row.isReference || row.detector != d || isNoiseRecord(row.record)) {
                continue;
            }
            const ReportRow* ref = findReference(row.record);
            if (ref == nullptr) {
                continue;
            }
            int e = row.eval.falsePositives + row.eval.falseNegatives;
            double values[4] = {fabs(percentDifference(row.time.rmssd, ref->time.rmssd)), fabs(percentDifference(row.freq.lf, ref->freq.lf)),
                                fabs(percentDifference(row.freq.hf, ref->freq.hf)), fabs(percentDifference(row.freq.lfhf, ref->freq.lfhf))};
            int g = (e == 0) ? 0 : (e <= 10) ? 1 : (e <= 100) ? 2 : 3;
            for (int k = 0; k < 4; k++) {
                groups[g][k].push_back(values[k]);
            }
            errors.push_back(e);
            dRmssd.push_back(values[0]);
            dLf.push_back(values[1]);
            if (values[1] > 10.0) {
                above++;
            }
        }
        printf("%s %s %d", m == 0 ? "" : ",", d.c_str(), above);
    }
    printf("\n");

    const char* groupNames[4] = {"0", "1-10", "11-100", ">100"};
    printf("\nMedian |HRV difference| by number of detection errors (FP + FN)\n");
    printf("%-10s %6s %9s %9s %9s %9s\n", "Errors", "Cases", "RMSSD%", "LF%", "HF%", "LF/HF%");
    printf("%s\n", string(57, '-').c_str());
    for (int g = 0; g < 4; g++) {
        printf("%-10s %6zu %9.1f %9.1f %9.1f %9.1f\n", groupNames[g], groups[g][0].size(), median(groups[g][0]), median(groups[g][1]), median(groups[g][2]), median(groups[g][3]));
    }
    printf("Spearman correlation with the number of errors: RMSSD %.2f, LF %.2f\n", spearman(errors, dRmssd), spearman(errors, dLf));

    //4. noise experiment: records 118 and 119 together, at each noise level
    vector<pair<string, string>> levels = {{"clean", ""}, {"24 dB", "e24"}, {"18 dB", "e18"}, {"12 dB", "e12"}, {"6 dB", "e06"}, {"0 dB", "e00"}, {"-6 dB", "e_6"}};
    printf("\nNoise, records 118 and 119 together (Se%% / PPV%% / median |dRMSSD|%%)\n");
    printf("%-7s", "SNR");
    for (const string& d : mainDetectors) {
        printf(" | %-24s", d.c_str());
    }
    printf("\n%s\n", string(88, '-').c_str());
    for (const auto& level : levels) {
        printf("%-7s", level.first.c_str());
        for (const string& d : mainDetectors) {
            int tp = 0, fp = 0, fn = 0;
            vector<double> dr;
            for (const ReportRow& row : rows) {
                if (row.isReference || row.detector != d) {
                    continue;
                }
                if (row.record != "118" + level.second && row.record != "119" + level.second) {
                    continue;
                }
                tp += row.eval.truePositives;
                fp += row.eval.falsePositives;
                fn += row.eval.falseNegatives;
                const ReportRow* ref = findReference(row.record);
                if (ref != nullptr) {
                    dr.push_back(fabs(percentDifference(row.time.rmssd, ref->time.rmssd)));
                }
            }
            if (tp + fn == 0 || tp + fp == 0) {
                printf(" | %-24s", "-");
                continue;
            }
            printf(" | %6.1f / %5.1f / %6.0f  ", 100.0 * tp / (tp + fn), 100.0 * tp / (tp + fp), median(dr));
        }
        printf("\n");
    }

    //totals over all noise records
    printf("\nAll noise records, totals\n");
    printf("%-20s %7s %7s\n", "Detector", "Se%", "PPV%");
    printf("%s\n", string(36, '-').c_str());
    for (const string& d : detectors) {
        int tp = 0, fp = 0, fn = 0;
        for (const ReportRow& row : rows) {
            if (row.isReference || row.detector != d || !isNoiseRecord(row.record)) {
                continue;
            }
            tp += row.eval.truePositives;
            fp += row.eval.falsePositives;
            fn += row.eval.falseNegatives;
        }
        if (tp + fn == 0 || tp + fp == 0) {
            continue;
        }
        printf("%-20s %7.2f %7.2f\n", d.c_str(), 100.0 * tp / (tp + fn), 100.0 * tp / (tp + fp));
    }
}




/* 
void ReportWriter::printSummary() {
    //detector names in the order they first appear
    vector<string> detectors;
    for (const ReportRow& row : rows) {
        if (row.isReference) {
            continue;
        }
        bool seen = false;
        for (const string& d : detectors) {
            if (d == row.detector) {
                seen = true;
            }
        }
        if (!seen) {
            detectors.push_back(row.detector);
        }
    }

    printf("\nSummary over all records (average; HRV errors are absolute %% differences from the reference)\n");
    printf("%-20s %7s %7s %6s %6s | %9s %9s %9s | %8s\n", "Detector", "Se%", "PPV%", "FP", "FN", "|dRMSSD|%", "|dLF|%", "|dHF|%", "Time ms");
    printf("%s\n", string(97, '-').c_str());

    for (const string& d : detectors) {
        double se = 0, ppv = 0, rmssdError = 0, lfError = 0, hfError = 0, time = 0;
        int fp = 0, fn = 0, count = 0;
        for (const ReportRow& row : rows) {
            if (row.detector != d) {
                continue;
            }
            const ReportRow* ref = findReference(row.record);
            se += row.eval.sensitivity * 100;
            ppv += row.eval.ppv * 100;
            fp += row.eval.falsePositives;
            fn += row.eval.falseNegatives;
            if (ref != nullptr) {
                rmssdError += fabs(percentDifference(row.time.rmssd, ref->time.rmssd));
                lfError += fabs(percentDifference(row.freq.lf, ref->freq.lf));
                hfError += fabs(percentDifference(row.freq.hf, ref->freq.hf));
            }
            time += row.timeMs;
            count++;
        }

        printf("%-20s %7.2f %7.2f %6d %6d | %9.1f %9.1f %9.1f | %8.1f\n", d.c_str(), se / count, ppv / count, fp, fn, rmssdError / count, lfError / count, hfError / count, time / count);
    }
}
*/






bool ReportWriter::writeCSV(const string& fileName) {
    //make the folder if it does not exist yet
    filesystem::path path(fileName);
    if (path.has_parent_path()) {
        filesystem::create_directories(path.parent_path());
    }

    ofstream file(fileName);
    if (!file.is_open()) {
        printf("Can't write %s\n", fileName.c_str());
        return false;
    }

    file << "record,detector,TP,FP,FN,Se,PPV,meanNN,SDNN,RMSSD,pNN50,VLF,LF,HF,LF_HF,segments,time_ms\n";
    for (const ReportRow& row : rows) {
        file << row.record << "," << row.detector << ",";
        if (row.isReference) {
            file << ",,,,,";
        } else {
            file << row.eval.truePositives << "," << row.eval.falsePositives << "," << row.eval.falseNegatives << "," << row.eval.sensitivity * 100 << "," << row.eval.ppv * 100 << ",";
        }
        file << row.time.meanNN << "," << row.time.sdnn << "," << row.time.rmssd << "," << row.time.pnn50 << "," << row.freq.vlf << "," << row.freq.lf << "," << row.freq.hf << "," << row.freq.lfhf << "," << row.freq.segments << ",";
        if (!row.isReference) {
            file << row.timeMs;
        }
        file << "\n";
    }
    printf("\nResults saved to %s\n", fileName.c_str());
    return true;
}

//whole ECG as raw float32, small and fast to load in the plot script
void ReportWriter::writeECG(const string& folder, const string& record, const vector<double>& ecg, int samplingRate) {
    filesystem::create_directories(folder);
    ofstream file(folder + "/ecg_" + record + ".bin", ios::binary);
    for (double x : ecg) {
        float value = static_cast<float>(x);
        file.write(reinterpret_cast<const char*>(&value), sizeof(float));
    }
    ecgRecords.push_back(record);
    ecgRates.push_back(samplingRate);
}

void ReportWriter::addPlotSeries(const PlotSeries& s) {
    series.push_back(s);
}

//one CSV per kind of data each with a record and detector column
bool ReportWriter::writePlotData(const string& folder) {
    filesystem::create_directories(folder);

    ofstream infoFile(folder + "/records.csv");
    ofstream peakFile(folder + "/peaks.csv");
    ofstream nnFile(folder + "/nn.csv");
    if (!infoFile.is_open() || !peakFile.is_open() || !nnFile.is_open()) {
        printf("Can't write the plot data to %s\n", folder.c_str());
        return false;
    }

    infoFile << "record,fs\n";
    for (int r = 0; r < ecgRecords.size(); r++) {
        infoFile << ecgRecords[r] << "," << ecgRates[r] << "\n";
    }

    peakFile << "record,detector,time\n";
    nnFile << "record,detector,time,nn_ms\n";
    for (const PlotSeries& s : series) {
        for (double t : s.peakTimes) {
            peakFile << s.record << "," << s.detector << "," << t << "\n";
        }
        for (int i = 0; i < s.nn.size(); i++) {
            nnFile << s.record << "," << s.detector << "," << s.nnTimes[i] << "," << s.nn[i] * 1000.0 << "\n";
        }
    }
    printf("Plot data saved to %s\n", folder.c_str());
    return true;
}