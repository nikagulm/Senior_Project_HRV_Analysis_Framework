//headerParser.cpp
//reads the .hea header file of a PhysioNet record
//gets the sampling rate, number of samples and the format, gain and baseline of each channel
#include "headerParser.h"
#include <fstream>
#include <iostream>
#include <sstream>
#include <cctype>
using namespace std;

void HeaderParser::parse(const string& fileName) {
    ifstream file(fileName);
    if (!file.is_open()) {
        cout << "Can't open the file" << endl;
        return;
    }

    string firstLine;
    getline(file, firstLine);

    istringstream lineStream(firstLine);
    lineStream >> recordName >> numberOfSignals >> samplingRate >> numberOfSamples;
    
    string signalLine;
    for (int i = 0; i < numberOfSignals; i++) {
        getline(file, signalLine);
        istringstream signalStream(signalLine);

        string dataFileName;
        string gainText; 
        int format = 0, 
        adcResolution = 0, 
        adcZero = 0, 
        initialValue = 0, 
        checksum = 0, 
        blockSize = 0;
        string signalName;

        //extract value from each signal line
        signalStream >> dataFileName
        >> format
        >> gainText
        >> adcResolution
        >> adcZero
        >> initialValue
        >> checksum
        >> blockSize
        >> signalName;
        if (gainText.empty() || !isdigit(gainText[0])) {
            continue;
        }
        int gain = stoi(gainText);
        int baseline = adcZero; //without brackets the baseline is the ADC zero
        size_t open = gainText.find('(');
        if (open != string::npos) {
        baseline = stoi(gainText.substr(open + 1));
        }

        SignalInfo info;
        info.dataFileName = dataFileName;
        info.format = format;
        info.gain = gain;
        info.baseline = baseline; 
        info.adcResolution = adcResolution;
        info.adcZero = adcZero;
        info.initialValue = initialValue;
        info.checksum = checksum;
        info.blockSize = blockSize;
        info.signalName = signalName;

        signals.push_back(info);
    }
}

string HeaderParser::getRecordName() const {
    return recordName;
}

int HeaderParser::getNumberOfSignals() const {
    return numberOfSignals;
}

int HeaderParser::getSamplingRate() const {
    return samplingRate;
}

int HeaderParser::getNumberOfSamples() const {
    return numberOfSamples;
}

const vector<SignalInfo>& HeaderParser::getSignals() const {
    return signals;
}