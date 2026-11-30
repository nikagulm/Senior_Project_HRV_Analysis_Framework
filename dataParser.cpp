//dataParser.cpp
//reads the .dat signal file of a PhysioNet record in format 212 or format 16
//unpacks the samples and splits them into channel 1 and channel 2
#include "dataParser.h"
#include <fstream>
#include <iostream>
#include <cstdint>
using namespace std;

//format 212 parsing
vector<int> DataParser::parseFormat212(const string& fileName) {
    ifstream file(fileName, ios::binary);
    if (!file.is_open()) {
        cout << "Can't open the data file" << endl;
        return {};
    }

    vector<int> samples;

    channel1.clear();
    channel2.clear();
    unsigned char bytes[3];
    while (file.read(reinterpret_cast<char*>(bytes), 3)) {
        //decode two 12-bit samples from these 3 bytes here
        int sample1 = bytes[0] | ((bytes[1] & 0x0F) << 8);
        int sample2 = bytes[2] | ((bytes[1] & 0xF0) << 4);
        if (sample1 >= 2048) {
            sample1 -= 4096;
            }

        if (sample2 >= 2048) {
            sample2 -= 4096;    
            }
        
        samples.push_back(sample1);
        samples.push_back(sample2);

        channel1.push_back(sample1);
        channel2.push_back(sample2);
    }
    return samples;
}


//format 16 parsing
vector<int> DataParser::parseFormat16(const string& fileName) {
    ifstream file(fileName, ios::binary);
    if (!file.is_open()) {
        cout << "Can't open the data file" << endl;
        return {};
    }

    vector<int> samples;
    channel1.clear();
    channel2.clear();   
    unsigned char bytes[4];
    while (file.read(reinterpret_cast<char*>(bytes), 4)) {
        int sample1 = static_cast<int16_t>(bytes[0] | (bytes[1] << 8));
        int sample2 = static_cast<int16_t>(bytes[2] | (bytes[3] << 8));
        samples.push_back(sample1);
        samples.push_back(sample2);

        channel1.push_back(sample1);
        channel2.push_back(sample2);
    }
    return samples;
}

vector<int> DataParser::getChannel1() const {
    return channel1;
}

vector<int> DataParser::getChannel2() const {
    return channel2;
}