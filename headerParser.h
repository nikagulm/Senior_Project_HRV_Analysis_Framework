//headerParser.h 
//reads the .hea header file of a PhysioNet record
//stores the sampling rate, number of samples and the format, gain and baseline of each channel
#ifndef HEADERPARSER_H
#define HEADERPARSER_H
#include <string>
#include <vector>

struct SignalInfo {
    std::string dataFileName;
    int format;
    int gain;
    int baseline; 
    int adcResolution;
    int adcZero;
    int initialValue;
    int checksum;
    int blockSize;
    std::string signalName;
};

class HeaderParser {
public:
    void parse(const std::string& fileName);
    std::string getRecordName() const;
    int getNumberOfSignals() const;
    int getSamplingRate() const;
    int getNumberOfSamples() const;
    const std::vector<SignalInfo>& getSignals() const;

private:
    std::string recordName;
    int numberOfSignals = 0;
    int samplingRate = 0;
    int numberOfSamples = 0;

    std::vector<SignalInfo> signals;
};


#endif